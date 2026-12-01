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


# ── residual autocorrelation range (checks the block size) ───────────────────
# Roberts et al. (2017) recommend blocks larger than the range over which
# model residuals stay correlated. On the puma MODIS set (2026-11-30) the
# blocked-CV residuals stayed positively correlated to about 100-130 km
# against the 100 km default; the range differs by species and region,
# so fitting reports it for every run.

RESID_EDGES_KM = [0, 10, 25, 50, 75, 100, 125, 150, 200, 300, 500]
# A class counts as correlated only if its I is above the permutation
# null AND at least this fraction of the shortest class's I. The
# permutation null alone is too lenient: nearby points are not
# independent, so with thousands of pairs per class tiny correlations
# beyond the real range pass it (synthetic fields with a 30 km
# correlation length gave 50-200 km; with the floor 50 km in 5 of 5 runs,
# and about 1.5x the correlation length generally). Puma MODIS: 100 km
# with the floor, 125 km without (the 100-125 km class had I = 0.025).
MIN_I_FRACTION = 0.10


def pair_distances_km(lon, lat):
    """Great-circle distance (km) of every pair i < j, with the indices."""
    lon, lat = np.radians(np.asarray(lon, float)), np.radians(np.asarray(lat, float))
    i, j = np.triu_indices(len(lon), 1)
    a = (np.sin((lat[j] - lat[i]) / 2) ** 2
         + np.cos(lat[i]) * np.cos(lat[j]) * np.sin((lon[j] - lon[i]) / 2) ** 2)
    return 2 * 6371.0 * np.arcsin(np.sqrt(np.clip(a, 0, 1))), i, j


def residual_correlogram(lon, lat, resid, edges=RESID_EDGES_KM, n_perm=99,
                         max_points=3000, seed=42):
    """Moran's-I-style correlogram of residuals by distance class.

    For each class, I = mean of z_i * z_j over pairs in the class divided by
    the variance of z (z = centred residuals). `null95` is the 95th
    percentile of I over n_perm random permutations of the residuals among
    the points, so a class with I above it is more correlated than chance.
    Above max_points a random subset of points is used (pairs grow with
    the square of the points). Returns a list of dicts per class:
    lo_km, hi_km, pairs, I, null95."""
    rng = np.random.default_rng(seed)
    lon, lat, z = (np.asarray(v, float) for v in (lon, lat, resid))
    if len(z) > max_points:
        keep = rng.choice(len(z), max_points, replace=False)
        lon, lat, z = lon[keep], lat[keep], z[keep]
    z = z - z.mean()
    var = (z ** 2).mean()
    D, i, j = pair_distances_km(lon, lat)
    edges = np.asarray(edges, float)
    b = np.digitize(D, edges) - 1
    ok = b < len(edges) - 1
    b, i, j = b[ok], i[ok], j[ok]
    K = len(edges) - 1
    pairs = np.bincount(b, minlength=K)

    def moran(v):
        return np.bincount(b, weights=v[i] * v[j], minlength=K) / np.maximum(pairs, 1) / var

    obs = moran(z)
    null = np.array([moran(rng.permutation(z)) for _ in range(n_perm)])
    q95 = np.quantile(null, 0.95, axis=0)
    return [{'lo_km': edges[k], 'hi_km': edges[k + 1], 'pairs': int(pairs[k]),
             'I': float(obs[k]) if pairs[k] else np.nan,
             'null95': float(q95[k]) if pairs[k] else np.nan} for k in range(K)]


def correlated_classes(correlogram, min_fraction=MIN_I_FRACTION):
    """Per class: is I above max(null95, min_fraction x the first
    populated class's I)? Classes with no pairs are False."""
    first = next((r['I'] for r in correlogram if r['pairs'] > 0), 0.0)
    floor = min_fraction * max(first, 0.0)
    return [bool(r['pairs'] > 0 and r['I'] > max(r['null95'], floor))
            for r in correlogram]


def residual_autocorrelation_range(correlogram, min_fraction=MIN_I_FRACTION):
    """Distance (km) to which residuals stay correlated: the upper edge of
    the last class before the first two consecutive classes that are not
    correlated (I not above max(null95, min_fraction x the shortest class's
    I); one uncorrelated class does not end the run; classes with no pairs
    are skipped). 0 if the first two classes are not correlated; the last
    edge, flagged by the caller, if correlation never ends."""
    rows = [r for r in correlogram if r['pairs'] > 0]
    if not rows:
        return np.nan
    sig = correlated_classes(rows, min_fraction)
    for k in range(len(rows)):
        if not sig[k] and (k + 1 == len(rows) or not sig[k + 1]):
            return rows[k - 1]['hi_km'] if k > 0 else 0.0
    return rows[-1]['hi_km'] if rows else np.nan


# ── map-representative CV (CAST-style distance matching) ─────────────────────
# Meyer & Pebesma (CAST: geodist, knndm; Linnenbrink et al. 2024): CV is
# representative of a map when the distances from CV test points to their
# nearest training point resemble the distances from prediction locations
# to their nearest training point. Here the block size is chosen to match
# best (Wasserstein distance W, as in knndm). Puma MODIS m2 (2026-11-30):
# range points median 245 km from the nearest training point; 100 km
# blocks gave CV distances median 44 km (W 335 km), 500 km blocks matched
# best (W 187 km, AUC 0.60 vs 0.70 at 100 km).

MAP_CV_BLOCK_KM = [50, 100, 150, 200, 300, 500, 800, 1200]
EARTH_RADIUS_KM = 6371.0


def nn_distance_km(query_lon, query_lat, ref_lon, ref_lat):
    """Great-circle distance (km) from each query point to its nearest
    reference point."""
    from sklearn.neighbors import BallTree
    ref = np.radians(np.column_stack([ref_lat, ref_lon]).astype(float))
    q = np.radians(np.column_stack([query_lat, query_lon]).astype(float))
    d, _ = BallTree(ref, metric='haversine').query(q, k=1)
    return d[:, 0] * EARTH_RADIUS_KM


def cv_nn_distance_km(lon, lat, folds):
    """Per row: distance (km) to the nearest row in another fold."""
    lon, lat, folds = (np.asarray(v) for v in (lon, lat, folds))
    out = np.empty(len(lon))
    for k in np.unique(folds):
        te = folds == k
        out[te] = nn_distance_km(lon[te], lat[te], lon[~te], lat[~te])
    return out


def match_block_size(lon, lat, y, pred_lon, pred_lat, n_folds, stratify,
                     sizes=MAP_CV_BLOCK_KM, seed=42):
    """Block size whose blocked-CV nearest-neighbour distances best match
    the prediction locations' distances to the training points.

    Returns (best_km, table): table rows have block_km, n_blocks, W (km),
    cv_median_km; sizes with too few blocks for n_folds are left out.
    Raises ValueError if none can be used."""
    from scipy.stats import wasserstein_distance
    d_pred = nn_distance_km(pred_lon, pred_lat, lon, lat)
    rows = []
    for km in sizes:
        blocks = block_ids(lon, lat, km)
        try:
            folds = assign_folds(blocks, y, n_folds, stratify, seed=seed)
        except ValueError:
            continue
        d = cv_nn_distance_km(lon, lat, folds)
        rows.append({'block_km': km, 'n_blocks': len(np.unique(blocks)),
                     'W': float(wasserstein_distance(d, d_pred)),
                     'cv_median_km': float(np.median(d))})
    if not rows:
        raise ValueError(f'no block size in {list(sizes)} leaves {n_folds} '
                         f'folds of blocks')
    best = min(rows, key=lambda r: r['W'])['block_km']
    return best, rows
