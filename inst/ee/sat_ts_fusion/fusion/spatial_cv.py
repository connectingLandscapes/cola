"""Spatially blocked cross-validation for reporting model accuracy.

Pure Python (no Earth Engine), so it is unit-testable. Used by
sdm_model_fitting.py after the final model is chosen; it does not affect
feature selection or sizing, which still score with OOB.

Why: OOB scores each tree on rows its bootstrap left out, but those rows
sit next to training rows that share most of their predictor values
(kernels up to 10 km, ~1 km climate), so OOB rewards memorising place.
Holding out whole spatial blocks tests prediction away from the training
points (Roberts et al. 2017, Ecography; Valavi et al. 2019, blockCV).
"""
import numpy as np
from sklearn.model_selection import GroupKFold, StratifiedGroupKFold

KM_PER_DEG_LAT = 111.32


def block_ids(lon, lat, block_km):
    """Square blocks of about block_km x block_km, as 'row_col' strings.

    Rows are bands of latitude; within a row, block width in degrees of
    longitude widens with latitude (taken at the row's centre) so blocks keep
    roughly the same ground size from the equator to high latitudes. Blocks
    split at the antimeridian, which only matters for a range crossing it.
    """
    lon = np.asarray(lon, dtype=float)
    lat = np.asarray(lat, dtype=float)
    if block_km <= 0:
        raise ValueError(f'block_km must be positive, got {block_km}')
    row = np.floor(lat * KM_PER_DEG_LAT / block_km).astype(int)
    row_centre_lat = (row + 0.5) * block_km / KM_PER_DEG_LAT
    km_per_deg_lon = KM_PER_DEG_LAT * np.maximum(
        np.cos(np.radians(np.clip(row_centre_lat, -89.9, 89.9))), 1e-3)
    col = np.floor(lon * km_per_deg_lon / block_km).astype(int)
    return np.array([f'{r}_{c}' for r, c in zip(row, col)])


def assign_folds(groups, y, n_folds, stratify, seed=42):
    """Fold number (0..n_folds-1) per row; all rows of a block share a fold.

    Classifiers use StratifiedGroupKFold so each fold keeps roughly the
    overall class mix (a fold with no absences cannot be scored). Raises
    ValueError when there are fewer blocks than folds.
    """
    groups = np.asarray(groups)
    n_blocks = len(np.unique(groups))
    if n_blocks < n_folds:
        raise ValueError(f'{n_blocks} blocks is fewer than {n_folds} folds; '
                         f'use smaller blocks or fewer folds')
    splitter = (StratifiedGroupKFold(n_splits=n_folds, shuffle=True,
                                     random_state=seed) if stratify
                else GroupKFold(n_splits=n_folds, shuffle=True,
                                random_state=seed))
    folds = np.full(len(groups), -1, dtype=int)
    for k, (_, test) in enumerate(splitter.split(np.zeros(len(groups)), y,
                                                 groups)):
        folds[test] = k
    return folds


def out_of_fold_predictions(make_model, X, y, folds, sample_weight=None,
                            classes=None, models=None):
    """Fit one model per fold on the other folds; predict the held-out fold.

    Returns an (n, n_classes) probability array when classes is given (its
    columns follow classes, even if a training fold lacks one), otherwise an
    (n,) prediction array. If `models` is a dict, each fold's fitted model
    is stored in it under the fold number.
    """
    out, _ = _cross_predict(make_model, X, y, folds, sample_weight, classes,
                            select=None, models=models)
    return out


def nested_out_of_fold_predictions(make_model, select, X, y, folds,
                                   sample_weight=None, classes=None):
    """As out_of_fold_predictions, but features are chosen inside each fold.

    select(train_index) -> list of column names, called with the positional
    row indices of that fold's training rows only, so the held-out fold
    plays no part in choosing features. X must be a DataFrame. Returns
    (predictions, {fold: selected columns}).
    """
    return _cross_predict(make_model, X, y, folds, sample_weight, classes,
                          select=select)


def _cross_predict(make_model, X, y, folds, sample_weight, classes, select,
                   models=None):
    y = np.asarray(y)
    n = len(y)
    out = (np.full((n, len(classes)), np.nan) if classes is not None
           else np.full(n, np.nan))
    selected = {}
    for k in np.unique(folds):
        test = folds == k
        train = ~test
        if select is None:
            X_tr, X_te = X[train], X[test]
        else:
            cols = list(select(np.flatnonzero(train)))
            selected[int(k)] = cols
            X_tr, X_te = X.loc[train, cols], X.loc[test, cols]
        model = make_model()
        model.fit(X_tr, y[train],
                  sample_weight=None if sample_weight is None
                  else sample_weight[train])
        if models is not None:
            models[int(k)] = model
        if classes is None:
            out[test] = model.predict(X_te)
        else:
            proba = model.predict_proba(X_te)
            full = np.zeros((test.sum(), len(classes)))
            for j, c in enumerate(model.classes_):
                full[:, list(classes).index(c)] = proba[:, j]
            out[test] = full
    return out, selected
