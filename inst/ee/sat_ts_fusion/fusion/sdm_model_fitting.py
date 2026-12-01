# ════════════════════════════════════════════════════════════════════════════
# SDM RF MODEL FITTING PIPELINE
# All outputs named after MODEL_ID — multiple runs never overwrite each other.
#
# Usage:
#   python sdm_model_fitting.py --species puma --model_id puma_modis_m2 \
#       --working_dir C:/Users/pj276/Projects/glad_ard \
#       [--ee_project geersprocessing] [--mode binary] ...
# ════════════════════════════════════════════════════════════════════════════

import numpy as np
import pandas as pd
import pickle
import sys
import os
import ee
import argparse
import json
import time
from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor
from sklearn.metrics import (roc_auc_score, r2_score,
                             mean_absolute_error, balanced_accuracy_score)
from sklearn.inspection import permutation_importance
from sklearn.preprocessing import LabelEncoder
from mrmr import mrmr_classif, mrmr_regression
import warnings
warnings.filterwarnings('ignore')
import predictors as P
import spatial_cv as SCV
import selection as SEL
import interpret as INT

# =============================================================================
# 0. ARGUMENT PARSING
# =============================================================================

def parse_args():
    p = argparse.ArgumentParser(description='SDM RF Model Fitting Pipeline')

    # ── Core identifiers (shared across scripts) ──────────────────────────────
    p.add_argument('--ee_project',   type=str, default='geersprocessing')
    p.add_argument('--species',      type=str, required=True)
    p.add_argument('--model_id',     type=str, required=True,
                   help='Unique model run ID, e.g. puma_modis_m2. '
                        'All local and GEE outputs are named after this.')
    p.add_argument('--predictor_source', type=str, default='modis',
                   choices=sorted(P.SOURCES),
                   help='Must match extraction (locates the training folder)')
    p.add_argument('--scale',        type=int, default=None,
                   help='Must match extraction (default: source native)')

    # ── Mode ──────────────────────────────────────────────────────────────────
    p.add_argument('--mode',         type=str, default='binary',
                   choices=['binary', 'regression', 'multiclass'])
    p.add_argument('--target_col',   type=str, default='presence')

    # ── Paths ─────────────────────────────────────────────────────────────────
    p.add_argument('--gee_assets',   type=str,
                   default='projects/geersprocessing/assets',
                   help='Root GEE assets folder (no trailing slash)')
    p.add_argument('--working_dir',  type=str, required=True,
                   help='Local working directory for model outputs')
    p.add_argument('--local_csv',    type=str, default=None,
                   help='Path to local training CSV to skip EE asset loading. '
                        'Default: {working_dir}/{model_id}_training.csv')
    p.add_argument('--overwrite',    action='store_true',
                   help="Replace this model's existing outputs: the GEE "
                        'classifier, strings and features assets (deleted just '
                        'before export) and the local .pkl/.csv files. Without '
                        'it, fitting stops at the start if any exist.')

    # ── Variable selection ────────────────────────────────────────────────────
    p.add_argument('--imp_thresh',          type=float, default=0.10,
                   help='Relative importance threshold for feature pruning')
    p.add_argument('--categorical_threshold', type=int, default=20,
                   help='Max unique values to treat a variable as categorical')

    # ── Spatially blocked CV (reporting only) ─────────────────────────────────
    # Scores the final model's configuration on held-out spatial blocks. It
    # does not change feature selection or sizing (both still use OOB).
    p.add_argument('--cv_folds',    type=int, default=5,
                   help='Folds for spatially blocked CV of the final model '
                        '(0 = skip). 5 is the common default (Roberts et al. '
                        '2017); not tuned here.')
    p.add_argument('--cv_block_km', type=float, default=100,
                   help='Block size (km) for the near-data blocked CV. '
                        '100 km is 10x the largest predictor kernel radius '
                        '(10 km). Fitting checks it against the range of '
                        'residual spatial autocorrelation (Moran\'s I '
                        'correlogram of the CV residuals) and warns if the '
                        'residuals stay correlated beyond it (puma m2: '
                        '100 km, no warning). See --range_asset for the '
                        'map-representative CV.')
    p.add_argument('--range_asset', type=str, default=None,
                   help='Polygon asset of the area the model will map (the '
                        'same one wall-to-wall predicts over). Used for a '
                        'second, map-representative blocked CV whose block '
                        'size is chosen so CV test points are as far from '
                        'training points as map locations are (CAST-style '
                        'distance matching). Default: '
                        '{gee_assets}/{species}_iucn_range; skipped with a '
                        'note if it does not exist.')
    p.add_argument('--nested_cv',   action='store_true',
                   help='Also run nested blocked CV: re-run variable '
                        'selection inside each fold, so held-out blocks play '
                        'no part in choosing features. The honest accuracy '
                        'estimate, but it repeats selection --cv_folds times '
                        '(fitting takes roughly that many times longer). '
                        'Reporting only; the exported model is unchanged.')
    p.add_argument('--no_cost_tiebreak', action='store_true',
                   help='Turn off the prediction-cost tie-break in the '
                        'redundancy filter. By default, among a candidate and '
                        'lower-ranked candidates correlated above the filter '
                        'threshold with it, the one cheapest to predict in GEE '
                        'is kept (see selection.py). Off reproduces models '
                        'fitted before 2026-11-30.')

    return p.parse_args()

args = parse_args()
ee.Initialize(project=args.ee_project)

# =============================================================================
# 1. DERIVED PARAMETERS
# All output paths derived from MODEL_ID.
# =============================================================================

SPECIES      = args.species
MODEL_ID     = args.model_id
MODE         = args.mode
TARGET_COL   = args.target_col
GEE_ASSETS   = args.gee_assets
# Absolute: main() chdirs into it, after which relative output paths built
# from it would point one level too deep.
WORKING_DIR  = os.path.abspath(args.working_dir)
IMP_THRESH   = args.imp_thresh
SOURCE       = args.predictor_source
SCALE        = P.resolve_scale(SOURCE, args.scale)
COST_TIEBREAK = not args.no_cost_tiebreak
RANGE_ASSET   = args.range_asset or f'{GEE_ASSETS}/{SPECIES}_iucn_range'

# Training data asset folder — matches EXPORT_FOLDER from extraction script
TRAINING_ASSET_FOLDER = (f'{GEE_ASSETS}/{SPECIES}_SDM_{P.source_tag(SOURCE, SCALE)}'
                         f'_exports_{MODEL_ID}')

# Local outputs — all named after MODEL_ID
LOCAL_CSV       = os.path.abspath(args.local_csv) if args.local_csv else os.path.join(WORKING_DIR,
                                                   f'{MODEL_ID}_training.csv')
OUTPUT_MODEL    = os.path.join(WORKING_DIR, f'{MODEL_ID}_rf_final.pkl')
OUTPUT_FEATURES = os.path.join(WORKING_DIR, f'{MODEL_ID}_selected_features.csv')
OUTPUT_SIZING   = os.path.join(WORKING_DIR, f'{MODEL_ID}_rf_sizing.csv')
OUTPUT_SUMMARY  = os.path.join(WORKING_DIR, f'{MODEL_ID}_rf_summary.csv')
OUTPUT_IMPORTANCE = os.path.join(WORKING_DIR, f'{MODEL_ID}_rf_importance.csv')
OUTPUT_CV       = os.path.join(WORKING_DIR, f'{MODEL_ID}_cv_predictions.csv')
OUTPUT_NESTED_FEATURES = os.path.join(WORKING_DIR,
                                      f'{MODEL_ID}_nested_cv_features.csv')
OUTPUT_IMP_GROUPS = os.path.join(WORKING_DIR, f'{MODEL_ID}_importance_groups.csv')
OUTPUT_ALE      = os.path.join(WORKING_DIR, f'{MODEL_ID}_ale.csv')
OUTPUT_ALE_PNG  = os.path.join(WORKING_DIR, f'{MODEL_ID}_ale.png')

# GEE outputs — all named after MODEL_ID
GEE_CLASSIFIER_ID = f'{GEE_ASSETS}/{MODEL_ID}_RF_classifier'
GEE_STRINGS_ID    = f'{GEE_ASSETS}/{MODEL_ID}_RF_classifier_strings'
GEE_FEATURES_ID   = f'{GEE_ASSETS}/{MODEL_ID}_selected_features'
GEE_OUTPUTS       = [GEE_CLASSIFIER_ID, GEE_STRINGS_ID, GEE_FEATURES_ID]

# =============================================================================
# 2. FIXED PARAMETERS (not user-facing)
# =============================================================================

SAVE_LOCAL_CSV       = True
CATEGORICAL_VARS     = []
CATEGORICAL_THRESHOLD = args.categorical_threshold
FORCE_CONTINUOUS = [
    'lcluc_short_veg', 'lcluc_trees', 'lcluc_wet_short', 'lcluc_wet_trees',
    'lcluc_water', 'lcluc_cropland', 'lcluc_builtup',
    'lcluc_terra_short_pct', 'lcluc_wet_short_pct',
    'lcluc_terra_ht', 'lcluc_wet_ht',
]

INITIAL_N_VARS       = 20
INCREMENT            = 10
ACCURACY_THRESH      = 0.95
CAT_IMP_THRESHOLD    = 0.001
SCALE_CORR_THRESHOLD = 0.80
SIZE_TREES           = [50, 100, 150, 200, 300]
SIZE_NODE_SIZES      = [5, 10, 20, 50]
MAX_MODEL_MB         = 100
USE_SAMPLE_WEIGHTS   = False
MAP_CV_POINTS        = 5000  # random points in the range for distance matching
HELDOUT_REPEATS      = 10    # permutations per predictor/group (held-out importance)
ALE_BINS             = 20    # quantile bins per ALE curve

META_COLS = [
    'id', 'FID', 'year', 'batch', 'presence', 'NObs',
    'presCount', 'longitude', 'latitude', 'date',
    'system:index', 'system.index', '.geo', 'weight',
    'nObs_clear', 'nObs_priorFill', 'nObs_interp',
    'nObs_clear_250m', 'nObs_clear_1km', 'nObs_clear_5km', 'nObs_clear_10km',
    'nObs_priorFill_250m', 'nObs_priorFill_1km',
    'nObs_priorFill_5km', 'nObs_priorFill_10km',
    'nObs_interp_250m', 'nObs_interp_1km',
    'nObs_interp_5km', 'nObs_interp_10km',
    'lcluc_class', 'predictor_source', 'scale', 'gap_years',
]

# =============================================================================
# 3. MODE CONFIGURATION
# =============================================================================

MODE_CONFIG = {
    'binary': {
        'metric_name'  : 'ORSS',
        'scoring'      : 'roc_auc',
        'rf_class'     : RandomForestClassifier,
        'rf_extra'     : {},
        'is_classifier': True
    },
    'regression': {
        'metric_name'  : 'R²',
        'scoring'      : 'r2',
        'rf_class'     : RandomForestRegressor,
        'rf_extra'     : {},
        'is_classifier': False
    },
    'multiclass': {
        'metric_name'  : 'Balanced Accuracy',
        'scoring'      : 'balanced_accuracy',
        'rf_class'     : RandomForestClassifier,
        'rf_extra'     : {'class_weight': 'balanced'},
        'is_classifier': True
    }
}
cfg = MODE_CONFIG[MODE]

# =============================================================================
# 4. DATA LOADING
# =============================================================================

def list_batch_assets(asset_folder):
    try:
        assets = ee.data.listAssets({'parent': asset_folder})
        ids    = [a['name'] for a in assets.get('assets', [])]
        print(f'Found {len(ids)} batch assets in {asset_folder}')
        return ids
    except Exception as e:
        print(f'Error listing assets: {e}')
        return []


def fc_to_dataframe(asset_id, max_retries=3):
    for attempt in range(max_retries):
        try:
            fc   = ee.FeatureCollection(asset_id)
            info = fc.getInfo()
            if not info or 'features' not in info:
                return None
            # Point coordinates are kept for blocked CV (from 2026-11-29;
            # earlier training CSVs have none - delete the CSV to reload).
            # longitude/latitude are in META_COLS, so never predictors.
            rows = []
            for f in info['features']:
                row  = dict(f['properties'])
                geom = f.get('geometry') or {}
                if geom.get('type') == 'Point':
                    row['longitude'], row['latitude'] = geom['coordinates'][:2]
                rows.append(row)
            return pd.DataFrame(rows)
        except Exception as e:
            if attempt < max_retries - 1:
                import time
                print(f'  Retry {attempt+1}/{max_retries}: {e}')
                time.sleep(5)
            else:
                print(f'  Failed: {asset_id}: {e}')
                return None


def load_training_data():
    if os.path.exists(LOCAL_CSV):
        print(f'Loading from local CSV: {LOCAL_CSV}')
        df = pd.read_csv(LOCAL_CSV)
        print(f'Loaded {len(df)} rows x {df.shape[1]} columns')
        return df

    print(f'Loading from EE assets: {TRAINING_ASSET_FOLDER}')
    asset_ids = list_batch_assets(TRAINING_ASSET_FOLDER)
    if not asset_ids:
        raise ValueError(f'No assets found in {TRAINING_ASSET_FOLDER}')

    dfs, failed = [], []
    for i, asset_id in enumerate(asset_ids):
        short = asset_id.split('/')[-1]
        print(f'  [{i+1}/{len(asset_ids)}] {short}', end='... ')
        df_batch = fc_to_dataframe(asset_id)
        if df_batch is not None and len(df_batch) > 0:
            dfs.append(df_batch)
            print(f'{len(df_batch)} rows')
        else:
            failed.append(short)
            print('FAILED or empty')

    if not dfs:
        raise ValueError('No data loaded.')

    df = pd.concat(dfs, ignore_index=True)
    print(f'\nMerged: {len(df)} rows x {df.shape[1]} columns')

    if failed:
        print(f'\nWARNING: {len(failed)} assets failed: {failed}')

    if SAVE_LOCAL_CSV:
        df.to_csv(LOCAL_CSV, index=False)
        print(f'Saved: {LOCAL_CSV}')

    return df

# =============================================================================
# 5. HELPER FUNCTIONS
# =============================================================================

def identify_variable_types(X):
    categorical, continuous = [], []
    for col in X.columns:
        base = get_base_name(col)
        if base in FORCE_CONTINUOUS or col in FORCE_CONTINUOUS:
            continuous.append(col)
        elif base in CATEGORICAL_VARS or col in CATEGORICAL_VARS:
            categorical.append(col)
        elif X[col].nunique() <= CATEGORICAL_THRESHOLD:
            categorical.append(col)
        else:
            continuous.append(col)
    return categorical, continuous


def get_rf_model(n_trees, node_size):
    return cfg['rf_class'](
        n_estimators=n_trees, min_samples_leaf=node_size,
        n_jobs=-1, random_state=42, oob_score=True, **cfg['rf_extra'])


def _youden_threshold(y_true, y_prob):
    from sklearn.metrics import roc_curve
    fpr, tpr, thresholds = roc_curve(y_true, y_prob)
    idx = np.argmax(tpr - fpr)
    return thresholds[idx], tpr[idx], 1.0 - fpr[idx]


def compute_orss(y_true, y_prob):
    from sklearn.metrics import confusion_matrix
    thresh, _, _ = _youden_threshold(y_true, y_prob)
    tn, fp, fn, tp = confusion_matrix(
        y_true, (y_prob >= thresh).astype(int)).ravel()
    denom = tp * tn + fp * fn
    return (tp * tn - fp * fn) / denom if denom > 0 else 0.0


def compute_sedi(y_true, y_prob):
    _, H, spec = _youden_threshold(y_true, y_prob)
    F   = 1.0 - spec
    eps = 1e-10
    H, F = np.clip(H, eps, 1-eps), np.clip(F, eps, 1-eps)
    num   = np.log(F) - np.log(H) + np.log(1-H) - np.log(1-F)
    denom = np.log(F) + np.log(H) + np.log(1-H) + np.log(1-F)
    # Ferro & Stephenson (2011). Before 2026-10-07 this returned -num/denom,
    # so earlier summaries report SEDI with the wrong sign (reporting only;
    # ORSS drives selection and sizing).
    return num / denom if denom != 0 else 0.0


def compute_oob_metric(rf, X, y):
    if MODE == 'binary':
        return compute_orss(y, rf.oob_decision_function_[:, 1])
    elif MODE == 'regression':
        return r2_score(y, rf.oob_prediction_)
    elif MODE == 'multiclass':
        return balanced_accuracy_score(
            y, np.argmax(rf.oob_decision_function_, axis=1))


def fit_rf(X, y, n_trees=300, node_size=5, sample_weight=None):
    rf = get_rf_model(n_trees, node_size)
    rf.fit(X, y, sample_weight=sample_weight)
    return rf, compute_oob_metric(rf, X, y)


def get_permutation_importance(rf, X, y, n_repeats=5):
    if MODE == 'binary':
        def scorer(estimator, X, y):
            return compute_orss(y, estimator.predict_proba(X)[:, 1])
    else:
        scorer = cfg['scoring']
    result = permutation_importance(rf, X, y, n_repeats=n_repeats,
                                    random_state=42, n_jobs=1, scoring=scorer)
    imp = pd.DataFrame({'feature': X.columns,
                        'importance': result.importances_mean,
                        'importance_std': result.importances_std}
                       ).sort_values('importance', ascending=False)
    total = imp['importance'].clip(lower=0).sum()
    imp['importance_pct'] = imp['importance'].clip(lower=0) / total if total > 0 else 0.0
    return imp


def remove_low_importance(features, imp_df):
    mean_imp      = imp_df[imp_df['importance_pct'] > 0]['importance_pct'].mean()
    abs_threshold = IMP_THRESH * mean_imp
    low_imp   = imp_df[imp_df['importance_pct'] < abs_threshold]['feature'].tolist()
    remaining = [f for f in features if f not in low_imp]
    removed   = [f for f in features if f in low_imp]
    print(f'  Importance threshold: {IMP_THRESH:.0%} of mean '
          f'({mean_imp:.3%}) = {abs_threshold:.3%}')
    return remaining, removed


def get_model_size_mb(rf):
    return sys.getsizeof(pickle.dumps(rf)) / 1e6


def get_sample_weights(y):
    if not USE_SAMPLE_WEIGHTS:
        return None
    classes, counts = np.unique(y, return_counts=True)
    class_weights   = dict(zip(classes, 1.0 / counts))
    weights = np.array([class_weights[c] for c in y])
    return weights / weights.mean()


def oob_predictions(rf):
    """Per-row OOB prediction in the form metrics_from_predictions takes."""
    if MODE == 'binary':
        return rf.oob_decision_function_[:, 1]
    if MODE == 'regression':
        return rf.oob_prediction_
    return rf.oob_decision_function_


def metrics_from_predictions(y, pred):
    """pred: presence probability (binary), prediction (regression) or class
    probabilities (multiclass), from OOB or held-out folds. The binary
    threshold is the Youden optimum on these same predictions, as before."""
    if MODE == 'binary':
        from sklearn.metrics import confusion_matrix
        opt_thresh, sensitivity, specificity = _youden_threshold(y, pred)
        predicted  = (pred >= opt_thresh).astype(int)
        tn, fp, fn, tp = confusion_matrix(y, predicted).ravel()
        return {
            'threshold'  : opt_thresh,
            'sensitivity': sensitivity,
            'specificity': specificity,
            'accuracy'   : (tp + tn) / len(y),
            'orss'       : compute_orss(y, pred),
            'tss'        : sensitivity + specificity - 1,
            'auc'        : roc_auc_score(y, pred),
            'sedi'       : compute_sedi(y, pred),
        }
    elif MODE == 'regression':
        return {
            'rmse': float(np.sqrt(np.mean((y - pred)**2))),
            'mae' : float(mean_absolute_error(y, pred)),
            'bias': float(np.mean(pred - y)),
            'r2'  : float(r2_score(y, pred)),
        }
    elif MODE == 'multiclass':
        from sklearn.metrics import classification_report, confusion_matrix
        labels = np.argmax(pred, axis=1)
        return {
            'balanced_accuracy'    : balanced_accuracy_score(y, labels),
            'classification_report': classification_report(y, labels),
            'confusion_matrix'     : confusion_matrix(y, labels),
        }


def primary_metric(metrics):
    return metrics[{'binary': 'orss', 'regression': 'r2',
                    'multiclass': 'balanced_accuracy'}[MODE]]


def compute_additional_metrics(rf, X, y):
    return metrics_from_predictions(y, oob_predictions(rf))


def make_cv_folds(df, y):
    """(blocks, folds) for blocked CV, or None (with the reason printed)."""
    if args.cv_folds <= 0:
        print('Skipped (--cv_folds 0)')
        return None
    if not {'longitude', 'latitude'} <= set(df.columns) or \
            df[['longitude', 'latitude']].isna().any().any():
        print(f'Skipped: training data has no point coordinates (loaded '
              f'before 2026-11-29). Delete {LOCAL_CSV} to reload it from GEE '
              f'with coordinates.')
        return None
    blocks = SCV.block_ids(df['longitude'], df['latitude'], args.cv_block_km)
    try:
        folds = SCV.assign_folds(blocks, y, args.cv_folds,
                                 stratify=cfg['is_classifier'])
    except ValueError as e:
        print(f'Skipped: {e}')
        return None
    print(f'{len(np.unique(blocks))} blocks of {args.cv_block_km:g} km, '
          f'{args.cv_folds} folds; rows per fold: '
          f'{np.bincount(folds).tolist()}')
    return blocks, folds


def score_cv(y, pred, folds):
    """(pooled metrics, per-fold primary metric) for held-out predictions."""
    if MODE == 'binary':
        pred = pred[:, 1]
    fold_scores = []
    for k in range(args.cv_folds):
        m = folds == k
        try:
            fold_scores.append(primary_metric(metrics_from_predictions(
                y[m], pred[m])))
        except ValueError:       # e.g. a fold with only one class
            fold_scores.append(np.nan)
    return metrics_from_predictions(y, pred), fold_scores


def add_pred_columns(rows, pred, prefix):
    if MODE == 'binary':
        rows[f'{prefix}_pred'] = pred[:, 1]
    elif MODE == 'regression':
        rows[f'{prefix}_pred'] = pred
    else:
        for j, c in enumerate(le.classes_):
            rows[f'{prefix}_prob_{c}'] = pred[:, j]


def run_blocked_cv(df, X_sel, y, blocks, folds, n_trees, node_size,
                   sample_weights):
    """Spatially blocked CV of the final configuration (reporting only).

    Features and sizing were chosen on all rows with OOB, so this is still
    optimistic: the held-out blocks helped choose the features. It removes
    the spatial leak, not the selection leak (see run_nested_cv). Returns
    (metrics, per-fold primary metrics, per-row DataFrame, {fold: model}).
    """
    classes = np.unique(y) if cfg['is_classifier'] else None
    models = {}
    pred = SCV.out_of_fold_predictions(
        lambda: get_rf_model(n_trees, node_size), X_sel, y, folds,
        sample_weight=sample_weights, classes=classes, models=models)
    metrics, fold_scores = score_cv(y, pred, folds)

    rows = pd.DataFrame({
        'row'      : np.arange(len(y)),   # row of the training CSV
        'longitude': df['longitude'].values,
        'latitude' : df['latitude'].values,
        'block'    : blocks,
        'fold'     : folds,
        TARGET_COL : df[TARGET_COL].values,
    })
    add_pred_columns(rows, pred, 'cv')
    return metrics, fold_scores, rows, models


def sample_range_points(asset_id, n=MAP_CV_POINTS, seed=42):
    """(lon, lat) of n random points in the range polygon, or None (with
    the reason printed) if the asset can't be read. One small GEE request."""
    try:
        ee.data.getAsset(asset_id)
    except Exception:
        print(f'Skipped: range asset {asset_id} not found (set --range_asset '
              f'to the polygon wall-to-wall will predict over).')
        return None
    try:
        geom = ee.FeatureCollection(asset_id).geometry(maxError=1000)
        pts = ee.FeatureCollection.randomPoints(geom, n, seed, maxError=1000)
        xy = np.array([g['coordinates'] for g in
                       pts.aggregate_array('.geo').getInfo()], dtype=float)
    except Exception as e:
        print(f'Skipped: could not sample {asset_id}: {e}')
        return None
    return xy[:, 0], xy[:, 1]


def run_map_cv(df, X_sel, y, n_trees, node_size, sample_weights):
    """Map-representative blocked CV: block size matched to the distances
    from map locations (the range) to the training points. Returns None if
    skipped, else a dict with block_km, the size table, range distance
    summary, metrics, per-fold scores and the per-row folds/predictions."""
    pts = sample_range_points(RANGE_ASSET)
    if pts is None:
        return None
    lon, lat = df['longitude'].values, df['latitude'].values
    try:
        best, table = SCV.match_block_size(
            lon, lat, y, pts[0], pts[1], args.cv_folds,
            stratify=cfg['is_classifier'])
    except ValueError as e:
        print(f'Skipped: {e}')
        return None
    d_pred = SCV.nn_distance_km(pts[0], pts[1], lon, lat)
    blocks = SCV.block_ids(lon, lat, best)
    folds = SCV.assign_folds(blocks, y, args.cv_folds,
                             stratify=cfg['is_classifier'])
    metrics, fold_scores, rows, _ = run_blocked_cv(
        df, X_sel, y, blocks, folds, n_trees, node_size, sample_weights)
    return {'block_km': best, 'table': table, 'd_pred': d_pred,
            'metrics': metrics, 'fold_scores': fold_scores, 'rows': rows}


# ── interpretation (held-out importance, ALE) ────────────────────────────────
# Held-out importance is scored with AUC for binary models, not ORSS: ORSS
# re-picks its Youden threshold on every shuffle, so its drops jump about.

HELDOUT_SCORE_NAME = {'binary': 'AUC', 'regression': 'R²',
                      'multiclass': 'Balanced Accuracy'}[MODE]


def output_names(classes=None):
    """Names of predict_outputs' columns."""
    if MODE == 'binary':
        return ['presence_probability']
    if MODE == 'regression':
        return ['prediction']
    return [f'prob_{c}' for c in classes]


def predict_outputs(model, X, n_classes=None):
    """(n, m): presence probability (binary), prediction (regression) or
    probabilities of every class, aligned to class codes (multiclass)."""
    if MODE == 'regression':
        return model.predict(X)[:, None]
    proba = model.predict_proba(X)
    if MODE == 'binary':
        return proba[:, list(model.classes_).index(1)][:, None]
    full = np.zeros((len(X), n_classes))
    full[:, model.classes_.astype(int)] = proba
    return full


def heldout_score(y, pred):
    if MODE == 'binary':
        return roc_auc_score(y, pred[:, 0])
    if MODE == 'regression':
        return r2_score(y, pred[:, 0])
    return balanced_accuracy_score(y, np.argmax(pred, axis=1))


def scale_of(col):
    m = P.SCALE_SUFFIX_RE.search(col)
    return m.group(1) if m else ''


def importance_groups(features):
    """{(group_type, name): [features]} for grouped importance: every
    feature alone, each variable across its scales (when it has 2+),
    each theme and each scale."""
    groups = {('feature', f): [f] for f in features}
    for gtype, key in [('variable', get_base_name), ('theme', P.predictor_theme),
                       ('scale', scale_of)]:
        members = {}
        for f in features:
            members.setdefault(key(f), []).append(f)
        for name, cols in members.items():
            if gtype == 'variable' and len(cols) < 2:
                continue
            groups[(gtype, name)] = cols
    return groups


def run_nested_cv(X, y, folds, n_trees, node_size, cat_cols, cont_cols):
    """Nested blocked CV (optional, --nested_cv): in each fold the whole
    variable selection (full-model baseline, mRMR, growth to the target,
    pruning, categoricals) is re-run on that fold's training rows only, then
    scored on the held-out blocks. This removes the selection leak as well
    as the spatial one.

    Not repeated per fold: model sizing (the final n_trees/node_size are
    used; RF scores barely depend on them, and sizing mainly enforces the
    size limit), predictor cleaning and the per-column fill values (they
    use predictor values only, never the response). Returns (metrics,
    per-fold primary metrics, predictions, {fold: features}).
    """
    import contextlib, io

    def select(train_idx):
        X_tr = X.iloc[train_idx].reset_index(drop=True)
        y_tr = y[train_idx]
        w_tr = get_sample_weights(y_tr)
        k = len(select.done) + 1
        t0 = time.time()
        # Selection is chatty (and mRMR draws a progress bar on stderr).
        with contextlib.redirect_stdout(io.StringIO()), \
                contextlib.redirect_stderr(io.StringIO()):
            _, m_full = fit_rf(X_tr, y_tr, sample_weight=w_tr)
            feats, _, m_sel = run_variable_selection(
                X_tr, y_tr, m_full, m_full * ACCURACY_THRESH, w_tr,
                cat_cols, cont_cols)
        print(f'  Fold {k}/{args.cv_folds}: {len(feats)} features, '
              f'OOB {cfg["metric_name"]} {m_sel:.3f} on its training rows '
              f'({time.time() - t0:.0f} s)', flush=True)
        select.done.append(k)
        return feats
    select.done = []

    classes = np.unique(y) if cfg['is_classifier'] else None
    pred, selected = SCV.nested_out_of_fold_predictions(
        lambda: get_rf_model(n_trees, node_size), select, X, y, folds,
        sample_weight=get_sample_weights(y), classes=classes)
    metrics, fold_scores = score_cv(y, pred, folds)
    return metrics, fold_scores, pred, selected


def print_metrics(metrics):
    if MODE == 'binary':
        print(f'  Threshold:   {metrics["threshold"]:.3f}')
        print(f'  Sensitivity: {metrics["sensitivity"]:.3f}')
        print(f'  Specificity: {metrics["specificity"]:.3f}')
        print(f'  Accuracy:    {metrics["accuracy"]:.3f}')
        print(f'  ORSS:        {metrics["orss"]:.3f}  <- primary')
        print(f'  TSS:         {metrics["tss"]:.3f}')
        print(f'  AUC:         {metrics["auc"]:.3f}')
        print(f'  SEDI:        {metrics["sedi"]:.3f}')
    elif MODE == 'regression':
        print(f'  RMSE: {metrics["rmse"]:.3f}')
        print(f'  MAE:  {metrics["mae"]:.3f}')
        print(f'  Bias: {metrics["bias"]:.3f}')
    elif MODE == 'multiclass':
        print(f'  Balanced accuracy: {metrics["balanced_accuracy"]:.3f}')
        print(metrics['classification_report'])

# =============================================================================
# 6. MRMR + VARIABLE SELECTION
# =============================================================================

def get_base_name(col):
    """Strip the scale suffix (any base scale: _250m, _30m, _1km, ...)."""
    return P.base_name(col)


IMAGERY_BASE_NAMES = set(P.METRIC_BANDS) | set(P.EMBED_BANDS)
SCALE_RANK = ({sfx: i for i, (sfx, _, _) in enumerate(P.kernel_scales(SCALE))}
              if SOURCE in SEL.SCALE_COST_RISES else {})
SCALE_RANK = {k.lstrip('_'): v for k, v in SCALE_RANK.items()}


def is_imagery(col):
    return get_base_name(col) in IMAGERY_BASE_NAMES


def prediction_cost_key(col, selected):
    return SEL.added_cost_key(col, selected, is_imagery, SCALE_RANK)


def run_mrmr_with_scale_filter(X_cont, y, n_vars):
    k_request = len(X_cont.columns)
    try:
        if MODE == 'regression':
            ranked = mrmr_regression(X=X_cont, y=pd.Series(y),
                                     K=k_request, relevance='f', redundancy='c')
        else:
            ranked = mrmr_classif(X=X_cont, y=pd.Series(y),
                                   K=k_request, relevance='f', redundancy='c')
    except Exception as e:
        print(f'mRMR error: {e}. Falling back to RF importance.')
        rf_imp = get_rf_model(200, 5)
        rf_imp.fit(X_cont, y)
        ranked = X_cont.columns[
            np.argsort(rf_imp.feature_importances_)[::-1][:k_request]].tolist()

    selected, total_excluded, swaps = SEL.redundancy_filter(
        ranked, X_cont, n_vars, SCALE_CORR_THRESHOLD,
        cost_key=prediction_cost_key if COST_TIEBREAK else None)

    if len(selected) < n_vars:
        print(f'  Note: only {len(selected)} features pass correlation filter')
    if swaps:
        print(f'  Cost tie-break kept {len(swaps)} cheaper correlated variables:')
        for kept, instead, r in swaps[:10]:
            print(f'    {kept} instead of {instead} (r={r:.3f})')
        if len(swaps) > 10:
            print(f'    ... and {len(swaps)-10} more')
    if total_excluded:
        print(f'  Scale filter excluded {len(total_excluded)} redundant variables:')
        for var, r, ref in total_excluded[:10]:
            print(f'    {var} (r={r:.3f} with {ref})')
        if len(total_excluded) > 10:
            print(f'    ... and {len(total_excluded)-10} more')
    return selected


def test_categorical_features(selected, X, y, cat_cols, sample_weights=None):
    if not cat_cols:
        print('  No categorical features to test')
        rf, metric = fit_rf(X[selected], y, sample_weight=sample_weights)
        return selected, rf, metric

    print(f'\nTesting {len(cat_cols)} categorical features:')
    rf_base, metric_base = fit_rf(X[selected], y, sample_weight=sample_weights)
    print(f'  Baseline {cfg["metric_name"]}: {metric_base:.4f}')
    current_features, current_metric, current_rf = list(selected), metric_base, rf_base
    added_cats = []

    for cat in cat_cols:
        test_features    = current_features + [cat]
        rf_test, metric_test = fit_rf(X[test_features], y,
                                       sample_weight=sample_weights)
        improvement = metric_test - current_metric
        added = improvement > CAT_IMP_THRESHOLD
        print(f'  {cat}: {cfg["metric_name"]} = {metric_test:.4f} '
              f'({improvement:+.4f}) {"OK added" if added else "FAIL skipped"}')
        if added:
            current_features, current_metric, current_rf = (
                test_features, metric_test, rf_test)
            added_cats.append(cat)

    if added_cats:
        print(f'\n  Added {len(added_cats)} categorical features: {added_cats}')
    else:
        print('\n  No categorical features improved the model')
    return current_features, current_rf, current_metric


def run_variable_selection(X, y, metric_full, metric_target,
                            sample_weights, cat_cols, cont_cols):
    X_cont    = X[cont_cols]
    n_vars    = min(INITIAL_N_VARS, len(cont_cols))
    iteration = 0

    while n_vars <= len(cont_cols):
        iteration += 1
        print(f'\n--- Iteration {iteration}: trying {n_vars} MRMR features ---')
        selected_cont = run_mrmr_with_scale_filter(X_cont, y, n_vars)
        print(f'Selected: {selected_cont}')
        rf, metric_sel = fit_rf(X[selected_cont], y, sample_weight=sample_weights)
        print(f'{cfg["metric_name"]}: {metric_sel:.4f} (target: {metric_target:.4f})')

        if metric_sel >= metric_target:
            print('OK: Meets target')
            imp = get_permutation_importance(rf, X[selected_cont], y)
            print(f'\nPermutation importance (top {min(20, len(imp))}):')
            print(imp.head(20).to_string(index=False))

            remaining, removed = remove_low_importance(selected_cont, imp)
            if removed:
                print(f'\nRemoving {len(removed)} low importance features:')
                for r in removed:
                    pct = imp[imp['feature'] == r]['importance_pct'].values
                    print(f'  {r}: {pct[0]:.3%}' if len(pct) > 0 else f'  {r}')
                rf2, metric_rem = fit_rf(X[remaining], y, sample_weight=sample_weights)
                print(f'{cfg["metric_name"]} after removal: {metric_rem:.4f}')
                if metric_rem >= metric_target:
                    print('OK: Still meets target')
                    selected_cont, rf, metric_sel = remaining, rf2, metric_rem
                else:
                    print('WARNING: Dropped below target - keeping original selection')
            else:
                print('No low importance features to remove')

            return test_categorical_features(selected_cont, X, y,
                                             cat_cols, sample_weights)
        else:
            print('FAIL: Below target')
            if n_vars >= len(cont_cols):
                print('Cannot add more features. Testing categoricals anyway...')
                return test_categorical_features(selected_cont, X, y,
                                                 cat_cols, sample_weights)
            else:
                n_vars = min(n_vars + INCREMENT, len(cont_cols))
                print(f'Adding {INCREMENT} -> trying {n_vars}')

    return selected_cont, rf, metric_sel

# =============================================================================
# 6b. GEE OUTPUT ASSETS
# Export tasks cannot overwrite an asset: the task fails and the old asset
# stays (checked 2026-10-21). Before this check, refitting under an existing
# MODEL_ID left the previous fit's classifier and features in GEE, and
# wall-to-wall predicted with them.
# =============================================================================

def existing_assets(asset_ids):
    found = []
    for asset_id in asset_ids:
        try:
            ee.data.getAsset(asset_id)
            found.append(asset_id)
        except ee.EEException:
            pass
    return found


def wait_for_exports(tasks, check_interval=15):
    """Wait for export tasks; returns the descriptions of those that did not
    complete."""
    failed, pending = [], list(tasks)
    while pending:
        still = []
        for task in pending:
            s = task.status()
            if s['state'] == 'COMPLETED':
                print(f"  OK   {s['description']}")
            elif s['state'] in ('FAILED', 'CANCELLED'):
                print(f"  FAIL {s['description']}: {s.get('error_message', s['state'])}")
                failed.append(s['description'])
            else:
                still.append(task)
        pending = still
        if pending:
            time.sleep(check_interval)
    return failed

# =============================================================================
# 7. MAIN
# =============================================================================

if __name__ == '__main__':
    print('=' * 60)
    print(f'SDM RF MODEL FITTING PIPELINE')
    print(f'Species: {SPECIES.upper()} | Model ID: {MODEL_ID} | Mode: {MODE.upper()}')
    print(f'Training assets: {TRAINING_ASSET_FOLDER}')
    print(f'Working dir:     {WORKING_DIR}')
    print(f'GEE classifier:  {GEE_CLASSIFIER_ID}')
    print('=' * 60)

    # Checked before fitting, which can take a long time, so a clash is
    # reported before any work rather than as failed exports at the end.
    # The training CSV is a cache that fitting reuses, so it does not count.
    existing = existing_assets(GEE_OUTPUTS) + [
        f for f in (OUTPUT_MODEL, OUTPUT_FEATURES, OUTPUT_SIZING, OUTPUT_SUMMARY,
                    OUTPUT_IMPORTANCE, OUTPUT_CV, OUTPUT_NESTED_FEATURES,
                    OUTPUT_IMP_GROUPS, OUTPUT_ALE, OUTPUT_ALE_PNG)
        if os.path.exists(f)]
    if existing and not args.overwrite:
        sys.exit('This model has already been fit; these outputs exist:\n  '
                 + '\n  '.join(existing)
                 + '\nUse a new --model_id, delete them, or pass --overwrite '
                   'to replace them.')
    elif existing:
        print(f'--overwrite: will replace {len(existing)} existing output(s)')

    os.makedirs(WORKING_DIR, exist_ok=True)
    os.chdir(WORKING_DIR)

    # ── STEP 1: LOAD DATA ─────────────────────────────────────────────────────
    print('\nSTEP 1: Loading data')
    print('-' * 40)
    df = load_training_data()

    # Training data stamped by extraction (from 2026-10-07) must match the
    # source/scale this model is registered under; wall-to-wall reads them
    # back from the features asset.
    for col, expected in [('predictor_source', SOURCE), ('scale', SCALE)]:
        if col in df.columns:
            found = set(df[col].dropna().unique())
            if found != {expected}:
                sys.exit(f'Training data {col}={sorted(found)} does not match '
                         f'--{col} {expected}')
        else:
            print(f'Note: training data has no {col} column (extracted before '
                  f'2026-10-07); assuming {expected}.')

    # Prior years extraction gap-filled with; wall-to-wall must use the same.
    GAP_YEARS, stamped = P.recorded_gap_years(
        df['gap_years'] if 'gap_years' in df.columns else [])
    if not stamped:
        print(f'Note: training data has no gap_years column (extracted before '
              f'2026-10-09); assuming the default {GAP_YEARS}.')

    feature_cols = [c for c in df.columns if c not in META_COLS and c != TARGET_COL]
    X_full       = df[feature_cols].copy()
    y_raw        = df[TARGET_COL].values

    if MODE == 'multiclass':
        le = LabelEncoder()
        y  = le.fit_transform(y_raw)
        print(f'Classes: {le.classes_}')
    else:
        y, le = y_raw.astype(float), None

    print(f'Features before cleaning: {len(feature_cols)}')
    if MODE == 'binary':
        print(f'Presences: {int(y.sum())} ({y.mean():.1%}) | '
              f'Absences: {int((1-y).sum())}')

    # Drop non-numeric
    string_cols = X_full.select_dtypes(exclude=[np.number]).columns.tolist()
    if string_cols:
        print(f'Dropping non-numeric: {string_cols}')
        X_full = X_full.drop(columns=string_cols)

    X_full = X_full.astype(np.float64)

    # Drop all-sentinel columns
    sentinel_cols = [c for c in X_full.columns if (X_full[c] == -9999).all()]
    if sentinel_cols:
        print(f'Dropping {len(sentinel_cols)} all-sentinel columns')
        X_full = X_full.drop(columns=sentinel_cols)

    # Fill sentinels and NAs. The same per-column fill values are exported
    # with the selected features so wall-to-wall fills masked predictors
    # identically (before 2026-10-06 prediction passed -9999 instead).
    FILL_ZERO_COLS = ['lcluc_terra_ht', 'lcluc_wet_ht',
                      'lcluc_terra_short_pct', 'lcluc_wet_short_pct']
    fill_values = {}
    for col in X_full.columns:
        base = get_base_name(col)
        if base in FILL_ZERO_COLS or col in FILL_ZERO_COLS:
            fill_values[col] = 0.0      # class absent -> ecological zero
        else:
            fill_values[col] = float(X_full.loc[X_full[col] != -9999, col].median())
    n_sentinel = int((X_full == -9999).sum().sum())
    na_count   = int(X_full.isna().sum().sum())
    if n_sentinel or na_count:
        print(f'Replacing {n_sentinel} sentinels and {na_count} NAs with fill values')
        X_full = X_full.replace(-9999, np.nan).fillna(fill_values)

    # Remove near-zero variance
    nzv = X_full.var()[X_full.var() < 1e-6].index.tolist()
    if nzv:
        print(f'Removing {len(nzv)} near-zero variance features')
        X_full = X_full.drop(columns=nzv)

    feature_cols = X_full.columns.tolist()
    print(f'Features after cleaning: {len(feature_cols)}')

    cat_cols, cont_cols = identify_variable_types(X_full)
    print(f'Categorical: {len(cat_cols)} | Continuous: {len(cont_cols)}')
    sample_weights = get_sample_weights(y)

    # ── STEP 2: FULL MODEL BASELINE ───────────────────────────────────────────
    print(f'\nSTEP 2: Full model baseline')
    print('-' * 40)
    rf_full, metric_full = fit_rf(X_full, y, n_trees=300, node_size=5,
                                   sample_weight=sample_weights)
    metric_target = metric_full * ACCURACY_THRESH
    print(f'Full {cfg["metric_name"]}: {metric_full:.4f} | '
          f'Target (95%): {metric_target:.4f} | '
          f'Size: {get_model_size_mb(rf_full):.1f} MB')

    # ── STEP 3: VARIABLE SELECTION ────────────────────────────────────────────
    print(f'\nSTEP 3: Variable selection')
    print('-' * 40)
    t_select = time.time()
    selected_features, rf_selected, metric_selected = run_variable_selection(
        X_full, y, metric_full, metric_target,
        sample_weights, cat_cols, cont_cols)
    t_select = time.time() - t_select   # sets the --nested_cv time estimate

    n_cat  = sum(f in cat_cols  for f in selected_features)
    n_cont = sum(f in cont_cols for f in selected_features)

    print('\n' + '=' * 60)
    print('VARIABLE SELECTION COMPLETE')
    print('=' * 60)

    from scipy import stats as _stats
    def _assoc(f, X, y):
        vals = X[f].values
        try:
            if f in cat_cols:
                if MODE == 'binary':
                    return None, '+' if vals[y==1].mean() > vals[y==0].mean() else '-'
                return None, '?'
            r, _ = _stats.pearsonr(vals, y.astype(float))
            return r, '+' if r > 0 else '-'
        except Exception:
            return None, '?'

    print(f'Selected {len(selected_features)} features '
          f'({n_cont} continuous, {n_cat} categorical):')
    print(f'  {"#":>2}  {"Type":4}  {"Dir":3}  {"r":>7}  Feature')
    print(f'  {"--"}  {"----"}  {"---"}  {"-------"}  {"------------------------------"}')
    for i, f in enumerate(selected_features, 1):
        ftype    = 'cat' if f in cat_cols else 'cont'
        r, dirn  = _assoc(f, X_full, y)
        r_str    = f'{r:+.3f}' if r is not None else '  N/A '
        print(f'  {i:2d}. [{ftype}]  {dirn:>3}  {r_str}  {f}')

    print(f'\n{cfg["metric_name"]}: {metric_selected:.4f} | '
          f'Full: {metric_full:.4f} | '
          f'Retention: {metric_selected/metric_full:.1%}')

    # ── STEP 4: MODEL SIZING ──────────────────────────────────────────────────
    print(f'\nSTEP 4: Model sizing')
    print('-' * 40)
    X_sel, sizing_results = X_full[selected_features], []
    for n_trees in SIZE_TREES:
        for node_size in SIZE_NODE_SIZES:
            rf = get_rf_model(n_trees, node_size)
            rf.fit(X_sel, y, sample_weight=sample_weights)
            metric = compute_oob_metric(rf, X_sel, y)
            size   = get_model_size_mb(rf)
            valid  = (metric >= metric_target) and (size <= MAX_MODEL_MB)
            print(f'Trees: {n_trees:3d}, node: {node_size:3d} -> '
                  f'{cfg["metric_name"]}: {metric:.4f}, '
                  f'Size: {size:5.1f}MB {"OK" if valid else "FAIL"}')
            sizing_results.append({
                'n_trees': n_trees, 'node_size': node_size,
                'metric': metric, 'size_mb': size,
                'metric_drop': metric_full - metric,
                'meets_metric': metric >= metric_target,
                'meets_size': size <= MAX_MODEL_MB, 'valid': valid
            })

    results_df = pd.DataFrame(sizing_results)
    SIZING_TOLERANCE = 0.05
    valid_df = results_df[
        (results_df['metric'] >= metric_selected - SIZING_TOLERANCE) &
        (results_df['meets_size'])]
    if len(valid_df) == 0:
        print(f'WARNING: No config within tolerance - using best available')
        valid_df = results_df[results_df['meets_size']]
    optimal = valid_df.sort_values(['metric','n_trees'],
                                   ascending=[False,True]).iloc[0]
    print(f'\nOK: Optimal: {int(optimal.n_trees)} trees, '
          f'node {int(optimal.node_size)}, '
          f'{cfg["metric_name"]} {optimal.metric:.4f}, '
          f'{optimal.size_mb:.1f} MB')

    # ── STEP 5: FINAL MODEL ───────────────────────────────────────────────────
    print(f'\nSTEP 5: Final model')
    print('-' * 40)
    rf_final = get_rf_model(int(optimal.n_trees), int(optimal.node_size))
    rf_final.fit(X_sel, y, sample_weight=sample_weights)
    final_metric  = compute_oob_metric(rf_final, X_sel, y)
    final_size    = get_model_size_mb(rf_final)
    final_metrics = compute_additional_metrics(rf_final, X_sel, y)
    print(f'Final {cfg["metric_name"]}: {final_metric:.4f} | Size: {final_size:.1f} MB')
    print_metrics(final_metrics)

    # Permutation importance of the final model, saved so it outlives the
    # console log (until 2026-10-31 it was only printed during selection, for
    # an intermediate model). Same scorer and training data as selection, so
    # it is in-sample, not OOB. 10 repeats (selection uses 5) for steadier
    # ranks; impurity importance is included for comparison.
    final_imp = get_permutation_importance(rf_final, X_sel, y, n_repeats=10)
    final_imp['impurity_importance'] = final_imp['feature'].map(
        dict(zip(X_sel.columns, rf_final.feature_importances_)))
    final_imp.insert(0, 'rank', range(1, len(final_imp) + 1))
    print('\nPermutation importance (final model):')
    print(final_imp.to_string(index=False))

    # ── STEP 5b: SPATIALLY BLOCKED CV (reporting only) ────────────────────────
    print(f'\nSTEP 5b: Spatially blocked CV (reporting only)')
    print('-' * 40)
    cv_split = make_cv_folds(df, y)
    cv = nested = None
    if cv_split is not None:
        cv_blocks, cv_folds = cv_split
        cv = run_blocked_cv(df, X_sel, y, cv_blocks, cv_folds,
                            int(optimal.n_trees), int(optimal.node_size),
                            sample_weights)
        cv_metrics, cv_fold_scores, cv_rows, cv_models = cv
        oob = oob_predictions(rf_final)
        if MODE == 'multiclass':
            add_pred_columns(cv_rows, oob, 'oob')
        else:                    # oob_predictions is already one column
            cv_rows['oob_pred'] = oob
        print(f'Blocked-CV {cfg["metric_name"]}: '
              f'{primary_metric(cv_metrics):.4f} (OOB {final_metric:.4f}); '
              f'per fold: ' + ', '.join(f'{s:.3f}' for s in cv_fold_scores))
        print('Features were chosen on all rows, including the held-out '
              'blocks, so this is still optimistic (--nested_cv removes that).')
        print_metrics(cv_metrics)

        # Block-size check: how far do the held-out residuals stay
        # spatially correlated? Blocks should be larger (Roberts et al.
        # 2017). Binary/regression: observed - predicted; multiclass: 1 -
        # predicted probability of the observed class.
        if MODE == 'multiclass':
            p_obs = np.array([cv_rows[f'cv_prob_{le.classes_[k]}'].iat[r]
                              for r, k in enumerate(y)])
            resid = 1.0 - p_obs
        else:
            resid = y - cv_rows['cv_pred'].values
        corr = SCV.residual_correlogram(cv_rows['longitude'], cv_rows['latitude'],
                                        resid)
        resid_range = SCV.residual_autocorrelation_range(corr)
        print("\nResidual autocorrelation by distance (Moran's I; * = "
              'correlated: above chance and >= '
              f'{SCV.MIN_I_FRACTION:.0%} of the shortest class):')
        print('  ' + '  '.join(f'{r["lo_km"]:g}-{r["hi_km"]:g} km: {r["I"]:+.3f}'
                               f'{"*" if s else ""}'
                               for r, s in zip(corr, SCV.correlated_classes(corr))
                               if r['pairs']))
        never_ends = resid_range == corr[-1]['hi_km']
        print(f'Held-out residuals stay correlated to about '
              f'{"at least " if never_ends else ""}{resid_range:g} km '
              f'(blocks: {args.cv_block_km:g} km).')
        if resid_range > args.cv_block_km:
            print(f'WARNING: that is larger than the blocks, so held-out points '
                  f'still have correlated training points nearby and the '
                  f'blocked-CV score is somewhat optimistic. Consider '
                  f'--cv_block_km {resid_range:g}.')

    # ── STEP 5b2: MAP-REPRESENTATIVE BLOCKED CV ───────────────────────────────
    # The CV above scores the model near the training data. Map locations
    # are often much farther from any training point (puma: median 245 km
    # vs 44 km in 100 km blocks), so this second CV picks the block size
    # that makes held-out points as far from training points as the map
    # is, and reports what accuracy to expect across the mapped area.
    map_cv = None
    if cv_split is not None:
        print(f'\nSTEP 5b2: Map-representative blocked CV ({RANGE_ASSET})')
        print('-' * 40)
        map_cv = run_map_cv(df, X_sel, y, int(optimal.n_trees),
                            int(optimal.node_size), sample_weights)
    if map_cv is not None:
        d = map_cv['d_pred']
        print(f'Map locations ({len(d)} random points in the range) to the '
              f'nearest training point: median {np.median(d):.0f} km; '
              f'{np.mean(d > 100):.0%} over 100 km, {np.mean(d > 500):.0%} '
              f'over 500 km.')
        print('Block size vs match to the map (W, km; lower = closer):')
        print('  ' + '  '.join(f'{r["block_km"]:g} km: {r["W"]:.0f}'
                               for r in map_cv['table']))
        print(f'Best match: {map_cv["block_km"]:g} km blocks. '
              f'Map-representative {cfg["metric_name"]}: '
              f'{primary_metric(map_cv["metrics"]):.4f} (near-data blocked '
              f'CV {primary_metric(cv_metrics):.4f}, OOB {final_metric:.4f})')
        print_metrics(map_cv['metrics'])
        cv_rows['map_block'] = map_cv['rows']['block'].values
        cv_rows['map_fold'] = map_cv['rows']['fold'].values
        for c in [c for c in map_cv['rows'].columns if c.startswith('cv_')]:
            cv_rows['map_' + c] = map_cv['rows'][c].values

    # ── STEP 5c: NESTED BLOCKED CV (optional) ─────────────────────────────────
    if args.nested_cv:
        print(f'\nSTEP 5c: Nested blocked CV (selection re-run in each fold)')
        print('-' * 40)
        if cv_split is None:
            print('Skipped: blocked CV could not run (see STEP 5b)')
        else:
            print(f'Expected time: about {args.cv_folds} x STEP 3 '
                  f'(~{args.cv_folds * t_select / 60:.0f} min)', flush=True)
            nested = run_nested_cv(X_full, y, cv_folds, int(optimal.n_trees),
                                   int(optimal.node_size), cat_cols, cont_cols)
            nested_metrics, nested_fold_scores, nested_pred, nested_sel = nested
            add_pred_columns(cv_rows, nested_pred, 'nested_cv')
            final_set = set(selected_features)
            overlap = [len(set(f) & final_set) / len(set(f) | final_set)
                       for f in nested_sel.values()]
            print(f'Nested blocked-CV {cfg["metric_name"]}: '
                  f'{primary_metric(nested_metrics):.4f} (blocked '
                  f'{primary_metric(cv_metrics):.4f}, OOB {final_metric:.4f}); '
                  f'per fold: '
                  + ', '.join(f'{s:.3f}' for s in nested_fold_scores))
            print(f'Feature overlap of fold selections with the final model '
                  f'(Jaccard): mean {np.mean(overlap):.2f}, '
                  f'range {min(overlap):.2f}-{max(overlap):.2f}')
            print_metrics(nested_metrics)

    # ── STEP 5d: IMPORTANCE AND EFFECTS ───────────────────────────────────────
    # Held-out permutation importance (needs blocked CV's fold models) and
    # ALE curves of the final model, with the fold models' curves showing
    # how much each effect depends on which blocks the model saw.
    print(f'\nSTEP 5d: Held-out importance and effects (ALE)')
    print('-' * 40)
    t0 = time.time()
    n_cls = len(le.classes_) if le is not None else None
    out_names = output_names(le.classes_ if le is not None else None)
    predict = lambda m, X: predict_outputs(m, X, n_cls)
    imp_groups = None
    if cv is not None:
        groups = importance_groups(selected_features)
        gi = INT.heldout_permutation_importance(
            cv_models, predict, X_sel, y, cv_folds, heldout_score,
            {f'{t}:{n}': c for (t, n), c in groups.items()},
            n_repeats=HELDOUT_REPEATS)
        heldout_baseline = gi.attrs['baseline']
        imp_groups = pd.DataFrame([
            {'group_type': t, 'group': n, 'n_features': len(c),
             'features': ','.join(c),
             **gi.loc[f'{t}:{n}', ['importance', 'importance_sd', 'fold_sd']]}
            for (t, n), c in groups.items()])
        imp_groups['importance_pct'] = imp_groups.groupby(
            'group_type').importance.transform(INT.share)
        imp_groups = imp_groups.sort_values(
            ['group_type', 'importance'], ascending=[True, False])
        print(f'Held-out {HELDOUT_SCORE_NAME} {heldout_baseline:.3f}; importance '
              f'= its drop when shuffled ({HELDOUT_REPEATS} repeats).')
    else:
        print('Held-out importance skipped: blocked CV did not run '
              '(see STEP 5b). The importance CSV keeps training-row values.')

    ale_models = {'final': rf_final, **(cv_models if cv is not None else {})}
    ale_df = INT.ale_table(ale_models, predict, X_sel, selected_features,
                           out_names, n_bins=ALE_BINS)
    # Shapes from a coarser grid: the plotted 20-bin curves wiggle bin to
    # bin, which made most of m2's curves 'mixed' (2026-11-30).
    ale_sum = INT.ale_summary(INT.ale_table(
        ale_models, predict, X_sel, selected_features, out_names,
        n_bins=INT.SHAPE_BINS))

    # One row per feature: the GUI's quick summary. Multiclass keeps the
    # largest effect range over classes; per-class shapes are in the ALE CSV.
    if MODE == 'multiclass':
        per_feat = (ale_sum.sort_values('ale_range').groupby('feature').tail(1)
                    .set_index('feature')[['ale_range']])
        per_feat['shape'] = 'see ALE CSV'
        per_feat['shape_final'] = 'see ALE CSV'
        per_feat['shape_agreement'] = np.nan
    else:
        per_feat = ale_sum.set_index('feature')[['ale_range', 'shape',
                                                 'shape_final', 'shape_agreement']]
    final_imp.insert(2, 'label', final_imp.feature.map(
        lambda f: P.predictor_label(f)[0]))
    final_imp.insert(3, 'unit', final_imp.feature.map(
        lambda f: P.predictor_label(f)[1]))
    final_imp.insert(4, 'theme', final_imp.feature.map(P.predictor_theme))
    final_imp.insert(5, 'scale', final_imp.feature.map(scale_of))
    if imp_groups is not None:
        fi = imp_groups[imp_groups.group_type == 'feature'].set_index('group')
        final_imp['heldout_importance'] = final_imp.feature.map(fi.importance)
        final_imp['heldout_importance_sd'] = final_imp.feature.map(fi.importance_sd)
        final_imp['heldout_fold_sd'] = final_imp.feature.map(fi.fold_sd)
        final_imp['heldout_pct'] = final_imp.feature.map(fi.importance_pct)
        final_imp = final_imp.sort_values('heldout_importance', ascending=False)
        final_imp.insert(0, 'heldout_rank', range(1, len(final_imp) + 1))
    final_imp = final_imp.join(per_feat, on='feature')
    # Selection stability (nested CV only): share of folds whose own
    # selection chose this feature, and this variable at any scale.
    # Low shares mean another sample would likely pick other predictors,
    # so read importance and effects by group rather than per predictor.
    if nested is not None:
        fold_sel = list(nested_sel.values())
        final_imp['nested_select_freq'] = final_imp.feature.map(
            SEL.selection_frequency(selected_features, fold_sel))
        final_imp['nested_variable_freq'] = final_imp.feature.map(
            SEL.selection_frequency(selected_features, fold_sel,
                                    key=get_base_name))
        n_folds = len(fold_sel)
        counts = pd.Series([f for s in fold_sel for f in s]).value_counts()
        missing = [f for f, c in counts.items()
                   if c / n_folds >= INT.MIN_AGREEMENT
                   and f not in set(selected_features)]
        print(f'Nested CV: final predictors chosen by a median '
              f'{final_imp.nested_select_freq.median():.0%} of fold '
              f'selections ({final_imp.nested_variable_freq.median():.0%} '
              f'counting any scale of the same variable).')
        if missing:
            print(f'Chosen by >= {INT.MIN_AGREEMENT:.0%} of folds but not by '
                  f'the final model: ' + ', '.join(missing))

    pct_col = 'heldout_pct' if imp_groups is not None else 'importance_pct'
    sel_col = 'nested_select_freq' in final_imp
    print(f'\n  {"Predictor":46} {"Share":>6}  '
          + ('Folds  ' if sel_col else '') + 'Effect'
          + (f' (fold models agreeing; {INT.MIN_AGREEMENT:.0%} needed)'
             if cv is not None else ''))
    for _, r in final_imp.iterrows():
        agree = ('' if pd.isna(r.shape_agreement)
                 else f' ({r.shape_agreement:.0%})')
        eff = (r['shape'] if r['shape'] != 'uncertain'
               else f'uncertain, final model {r.shape_final}')
        folds_txt = (f'{r.nested_select_freq:5.0%}  ' if sel_col else '')
        print(f'  {r.label[:46]:46} {r[pct_col]:6.1%}  {folds_txt}{eff}{agree}')
    if imp_groups is not None:
        for gtype in ['theme', 'scale']:
            g = imp_groups[imp_groups.group_type == gtype]
            print(f'\n  By {gtype} (shuffled together): ' + ', '.join(
                f'{n} {p:.0%}' for n, p in zip(g.group, g.importance_pct)))
        # A variable's scales shuffled together vs one at a time: the
        # difference is credit they share (each covers for the other).
        single = imp_groups[imp_groups.group_type == 'feature'].set_index(
            'group').importance
        for _, r in imp_groups[imp_groups.group_type == 'variable'].iterrows():
            print(f'\n  {r.group}, all scales shuffled together: '
                  f'{HELDOUT_SCORE_NAME} drop {r.importance:.3f} (one at a '
                  f'time: {single[r.features.split(",")].sum():.3f} summed)')
    print(f'\n({time.time() - t0:.0f} s)')

    # ── STEP 6: SAVE LOCAL OUTPUTS ────────────────────────────────────────────
    print(f'\nSTEP 6: Saving outputs')
    print('-' * 40)

    with open(OUTPUT_MODEL, 'wb') as f:
        pickle.dump(rf_final, f)
    print(f'Model:    {OUTPUT_MODEL}')

    if le is not None:
        enc_path = OUTPUT_MODEL.replace('.pkl', '_encoder.pkl')
        with open(enc_path, 'wb') as f:
            pickle.dump(le, f)
        print(f'Encoder:  {enc_path}')

    pd.DataFrame({
        'rank'   : range(1, len(selected_features) + 1),
        'feature': selected_features,
        'type'   : ['categorical' if f in cat_cols else 'continuous'
                    for f in selected_features],
        'fill_value': [fill_values[f] for f in selected_features],
    }).to_csv(OUTPUT_FEATURES, index=False)
    print(f'Features: {OUTPUT_FEATURES}')

    results_df.to_csv(OUTPUT_SIZING, index=False)
    print(f'Sizing:   {OUTPUT_SIZING}')

    final_imp.to_csv(OUTPUT_IMPORTANCE, index=False)
    print(f'Importance: {OUTPUT_IMPORTANCE}')
    if imp_groups is not None:
        imp_groups.to_csv(OUTPUT_IMP_GROUPS, index=False)
        print(f'Grouped importance: {OUTPUT_IMP_GROUPS}')
    ale_df.to_csv(OUTPUT_ALE, index=False)
    print(f'ALE curves: {OUTPUT_ALE}')
    labels = {r.feature: (f'{r.label}\n'
                          f'{r[pct_col]:.0%} of importance, {r["shape"]}')
              for _, r in final_imp.iterrows()}
    xlabels, factors = {}, {}
    for f in selected_features:
        _, unit, factor = P.predictor_label(f)
        xlabels[f], factors[f] = f'{f} ({unit})' if unit else f, factor
    units = 'class probabilities' if MODE == 'multiclass' else out_names[0]
    if INT.plot_ale(ale_df, final_imp.feature.tolist(), labels, OUTPUT_ALE_PNG,
                    title=f'{MODEL_ID}: accumulated local effects on '
                          f'{units.replace("_", " ")} (black: final model; grey: '
                          f'blocked-CV fold models; x axes show the 2nd-98th '
                          f'percentile of the data)',
                    axes_spec={f: INT.axis_spec(X_sel[f]) for f in selected_features},
                    xlabels=xlabels, factors=factors):
        print(f'ALE figure: {OUTPUT_ALE_PNG}')

    if cv is not None:
        cv_rows.to_csv(OUTPUT_CV, index=False)
        print(f'CV rows:  {OUTPUT_CV}')

    # Blocked-CV entries are NaN when it was skipped. Binary/regression
    # report the scalar metrics; multiclass only its primary one.
    cv_summary = {
        'cv_folds'        : args.cv_folds if cv is not None else np.nan,
        'cv_block_km'     : args.cv_block_km if cv is not None else np.nan,
        'cv_n_blocks'     : (cv_rows['block'].nunique() if cv is not None
                             else np.nan),
        'metric_blockcv'  : (primary_metric(cv_metrics) if cv is not None
                             else np.nan),
        'metric_blockcv_fold_mean': (np.nanmean(cv_fold_scores)
                                     if cv is not None else np.nan),
        'metric_blockcv_fold_sd'  : (np.nanstd(cv_fold_scores, ddof=1)
                                     if cv is not None else np.nan),
        'cv_resid_autocorr_km'    : resid_range if cv is not None else np.nan,
        'map_cv_range_asset'      : RANGE_ASSET if map_cv is not None else np.nan,
        'map_cv_block_km'         : (map_cv['block_km'] if map_cv is not None
                                     else np.nan),
        'map_cv_W_km'             : (min(r['W'] for r in map_cv['table'])
                                     if map_cv is not None else np.nan),
        'map_dist_median_km'      : (float(np.median(map_cv['d_pred']))
                                     if map_cv is not None else np.nan),
        'map_share_over_100km'    : (float(np.mean(map_cv['d_pred'] > 100))
                                     if map_cv is not None else np.nan),
        'metric_mapcv'            : (primary_metric(map_cv['metrics'])
                                     if map_cv is not None else np.nan),
        'metric_mapcv_fold_mean'  : (np.nanmean(map_cv['fold_scores'])
                                     if map_cv is not None else np.nan),
        'metric_mapcv_fold_sd'    : (np.nanstd(map_cv['fold_scores'], ddof=1)
                                     if map_cv is not None else np.nan),
    }
    if map_cv is not None and MODE != 'multiclass':
        cv_summary.update({f'mapcv_{k}': v for k, v in map_cv['metrics'].items()})
    if cv is not None and MODE != 'multiclass':
        cv_summary.update({f'blockcv_{k}': v for k, v in cv_metrics.items()})
        cv_summary.update({f'oob_{k}': v for k, v in final_metrics.items()})
    cv_summary.update({
        'metric_nestedcv'          : (primary_metric(nested_metrics)
                                      if nested is not None else np.nan),
        'metric_nestedcv_fold_mean': (np.nanmean(nested_fold_scores)
                                      if nested is not None else np.nan),
        'metric_nestedcv_fold_sd'  : (np.nanstd(nested_fold_scores, ddof=1)
                                      if nested is not None else np.nan),
    })
    if nested is not None and MODE != 'multiclass':
        cv_summary.update({f'nestedcv_{k}': v
                           for k, v in nested_metrics.items()})
    if nested is not None:
        # One row per fold: the features its own selection chose.
        pd.DataFrame([
            {'fold': k, 'n_features': len(f), 'features': ','.join(f),
             'jaccard_with_final': (len(set(f) & set(selected_features))
                                    / len(set(f) | set(selected_features)))}
            for k, f in nested_sel.items()
        ]).to_csv(OUTPUT_NESTED_FEATURES, index=False)
        print(f'Nested-CV features: {OUTPUT_NESTED_FEATURES}')

    pd.Series({
        'species'            : SPECIES,
        'model_id'           : MODEL_ID,
        'predictor_source'   : SOURCE,
        'scale'              : SCALE,
        'gap_years'          : GAP_YEARS,
        'mode'               : MODE,
        'cost_tiebreak'      : COST_TIEBREAK,
        'n_features_full'    : len(feature_cols),
        'n_features_selected': len(selected_features),
        'n_continuous'       : n_cont,
        'n_categorical'      : n_cat,
        'metric_name'        : cfg['metric_name'],
        'metric_full'        : metric_full,
        'metric_selected'    : metric_selected,
        'metric_final'       : final_metric,
        'metric_retention'   : final_metric / metric_full,
        'n_trees'            : int(optimal.n_trees),
        'node_size'          : int(optimal.node_size),
        'model_size_mb'      : final_size,
        'training_assets'    : TRAINING_ASSET_FOLDER,
        'gee_classifier'     : GEE_CLASSIFIER_ID,
        'gee_strings'        : GEE_STRINGS_ID,
        'gee_features'       : GEE_FEATURES_ID,
        **cv_summary,
        'heldout_importance_metric': (HELDOUT_SCORE_NAME if imp_groups is not None
                                      else np.nan),
        'heldout_importance_baseline': (heldout_baseline if imp_groups is not None
                                        else np.nan),
    }).to_csv(OUTPUT_SUMMARY)
    print(f'Summary:  {OUTPUT_SUMMARY}')

    # ── STEP 7: GEE EXPORT ────────────────────────────────────────────────────
    print(f'\nSTEP 7: GEE export')
    print('-' * 40)
    print(f'  Classifier: {GEE_CLASSIFIER_ID}')
    print(f'  Strings:    {GEE_STRINGS_ID}')
    print(f'  Features:   {GEE_FEATURES_ID}')

    try:
        from geemap import ml
        import types

        output_mode = {'regression': 'REGRESSION',
                       'binary': 'PROBABILITY',
                       'multiclass': 'MULTIPROBABILITY'}[MODE]

        _real_int = int
        def _safe_int(x):
            try: return _real_int(x)
            except (ValueError, TypeError): return _real_int(float(x))

        original_fn     = ml.tree_to_string
        patched_globals = dict(original_fn.__globals__)
        patched_globals['int'] = _safe_int
        ml.tree_to_string = types.FunctionType(
            original_fn.__code__, patched_globals,
            original_fn.__name__, original_fn.__defaults__,
            original_fn.__closure__)

        try:
            ee_strings = ml.rf_to_strings(rf_final, selected_features,
                                          processes=1, output_mode=output_mode)
        finally:
            ml.tree_to_string = original_fn

        if args.overwrite:
            for asset_id in existing_assets(GEE_OUTPUTS):
                ee.data.deleteAsset(asset_id)
                print(f'  Deleted old {asset_id}')

        export_tasks = []

        # Classifier asset
        task = ee.batch.Export.classifier.toAsset(
            classifier=ml.strings_to_classifier(ee_strings),
            description=GEE_CLASSIFIER_ID.split('/')[-1],
            assetId=GEE_CLASSIFIER_ID)
        task.start()
        export_tasks.append(task)
        print(f'  Classifier export started')

        # Tree strings (preserves output mode for wall-to-wall)
        strings_fc = ee.FeatureCollection([
            ee.Feature(ee.Geometry.Point([0, 0]),
                       {'tree_index': i, 'tree_string': s, 'output_mode': output_mode})
            for i, s in enumerate(ee_strings)
        ])
        task = ee.batch.Export.table.toAsset(
            collection=strings_fc,
            description=f'{MODEL_ID}_RF_strings',
            assetId=GEE_STRINGS_ID)
        task.start()
        export_tasks.append(task)
        print(f'  Strings export started')

        # Selected features
        task = ee.batch.Export.table.toAsset(
            collection=ee.FeatureCollection([
                ee.Feature(ee.Geometry.Point([0, 0]), {
                    'selected_features': ','.join(selected_features),
                    'predictor_source'  : SOURCE,
                    'scale'             : SCALE,
                    'gap_years'         : GAP_YEARS,
                    'fill_values'       : json.dumps({f: fill_values[f]
                                                      for f in selected_features}),
                    'n_features'        : len(selected_features),
                    'species'           : SPECIES,
                    'model_id'          : MODEL_ID,
                    'mode'              : MODE,
                    'metric_name'       : cfg['metric_name'],
                    'final_metric'      : final_metric,
                })
            ]),
            description=f'{MODEL_ID}_selected_features',
            assetId=GEE_FEATURES_ID)
        task.start()
        export_tasks.append(task)
        print(f'  Features export started')

        print('  Waiting for the exports to finish...')
        export_failed = wait_for_exports(export_tasks)

    except ImportError:
        export_failed = ['geemap not installed - no GEE export']
        print(export_failed[0])
    except Exception as e:
        export_failed = [f'GEE export error: {e}']
        print(export_failed[0])

    # ── FINAL SUMMARY ─────────────────────────────────────────────────────────
    print('\n' + '=' * 60)
    print('PIPELINE COMPLETE')
    print('=' * 60)
    print(f'Species:       {SPECIES}')
    print(f'Model ID:      {MODEL_ID}')
    print(f'Features:      {len(selected_features)} ({n_cont} cont, {n_cat} cat)')
    print(f'Full {cfg["metric_name"]}:   {metric_full:.4f}')
    print(f'Final {cfg["metric_name"]}:  {final_metric:.4f} '
          f'({final_metric/metric_full:.1%} retention)')
    if cv is not None:
        print(f'Blocked-CV {cfg["metric_name"]}: '
              f'{primary_metric(cv_metrics):.4f} '
              f'({args.cv_block_km:g} km blocks, {args.cv_folds} folds)')
    if map_cv is not None:
        print(f'Map-representative CV {cfg["metric_name"]}: '
              f'{primary_metric(map_cv["metrics"]):.4f} '
              f'({map_cv["block_km"]:g} km blocks, matched to {RANGE_ASSET})')
    if nested is not None:
        print(f'Nested blocked-CV {cfg["metric_name"]}: '
              f'{primary_metric(nested_metrics):.4f}')
    print(f'Trees:       {int(optimal.n_trees)} | '
          f'Node size: {int(optimal.node_size)} | '
          f'Size: {final_size:.1f} MB')
    print(f'\nLocal outputs:')
    print(f'  {OUTPUT_MODEL}')
    print(f'  {OUTPUT_FEATURES}')
    print(f'  {OUTPUT_SUMMARY}')
    print(f'\nGEE outputs:')
    print(f'  {GEE_CLASSIFIER_ID}')
    print(f'  {GEE_STRINGS_ID}')
    print(f'  {GEE_FEATURES_ID}')
    print('\nDetailed metrics:')
    print_metrics(final_metrics)

    # Local outputs are written either way; without the GEE assets the model
    # cannot be used for prediction, so make the caller see it.
    if export_failed:
        sys.exit(f'\nGEE export FAILED ({", ".join(export_failed)}). Local '
                 f'outputs were saved; wall-to-wall cannot use this model '
                 f'until the GEE assets exist.')
