"""
Redundancy filter used by variable selection in sdm_model_fitting.py, with
a prediction-cost tie-break. Pure Python (no Earth Engine).

The filter walks the mRMR ranking and keeps a candidate unless it
correlates above the threshold with one already kept. With the tie-break,
the candidate and the lower-ranked candidates that correlate above the
threshold with it (and are not redundant with the selection so far) form a
group, and the member that adds least to wall-to-wall prediction cost is
kept; equal costs go to the better-ranked member. With no cost key, or
equal costs throughout, the result is the plain filter's.

Tested 2026-11-30 on the puma MODIS m2 training set under nested blocked
CV (3 fold seeds x 5 folds): outer AUC within 0.003 of the plain filter on
every seed; 9 of 15 fold selections changed. Four changed pairs exported
on the 2 deg Costa Rica test tile cost 1,470 -> 894 EECU-s (-39%; -9% to
-62% per pair, one measurement each). Every swap replaced a MODIS
predictor at a 1/5/10 km kernel with its 250 m counterpart.
"""
import numpy as np

# Prediction cost of one MODIS predictor on the test tile (EECU-s,
# 2026-11-30): 98 at the base scale (250 m), 113 at 1 km, 137 at 5 km,
# 175 at 10 km. Inside full selections the kernel gap was larger.
# Sources listed here have imagery costs that rise with kernel scale, in
# kernel_scales() order. Not yet measured: HLS (coarse grids are read
# directly at the grid scale, so the gap may be small) and embeddings
# (read from GEE's pyramid; coarse may be no dearer). Unlisted sources
# treat all imagery scales as equal cost.
SCALE_COST_RISES = {'modis'}


def added_cost_key(band, selected, is_imagery, scale_rank):
    """Sort key for how much `band` adds to the prediction cost of
    `selected` (smaller is cheaper). Ordered, not measured in EECU:
      1. the first imagery predictor (time series, gap fill, metrics) is
         the largest single cost (~90 EECU-s per MODIS test tile);
      2. then a kernel scale not yet used by any selected imagery
         predictor, by `scale_rank` (empty: scales cost the same);
      3. then imagery vs static (an extra static layer ~5 EECU-s, an extra
         MODIS predictor at a used scale ~6).
    `is_imagery(band)` says whether a band comes from the imagery source;
    `scale_rank` maps scale suffix ('1km') to its rank (base scale 0)."""
    if not is_imagery(band):
        return (0, 0, 0)
    imagery = [s for s in selected if is_imagery(s)]
    sfx = band.rsplit('_', 1)[-1]
    used = {s.rsplit('_', 1)[-1] for s in imagery}
    new_scale = scale_rank.get(sfx, 0) if sfx not in used else 0
    return (0 if imagery else 1, new_scale, 1)


def redundancy_filter(ranked, X, n_vars, threshold, cost_key=None):
    """Keep up to n_vars of `ranked` (columns of DataFrame X, best first)
    with no kept pair |r| > threshold. `cost_key(band, selected)` enables
    the tie-break. Returns (selected, excluded, swaps): excluded is
    [(candidate, r, kept)], swaps is [(kept, instead_of, r)]."""
    ranked = list(ranked)
    pos = {c: i for i, c in enumerate(ranked)}
    R = np.abs(np.corrcoef(X[ranked].to_numpy(dtype=float), rowvar=False))
    R = np.atleast_2d(R)

    def r(a, b):
        return R[pos[a], pos[b]]

    def blocker(c, selected):
        return next((s for s in selected if r(c, s) > threshold), None)

    selected, excluded, swaps, taken = [], [], [], set()
    for i, c in enumerate(ranked):
        if len(selected) >= n_vars:
            break
        if c in taken:
            continue
        b = blocker(c, selected)
        if b is not None:
            excluded.append((c, r(c, b), b))
            continue
        keep = c
        if cost_key is not None:
            group = [c] + [d for d in ranked[i + 1:] if d not in taken
                           and r(c, d) > threshold and blocker(d, selected) is None]
            keep = min(group, key=lambda d: (cost_key(d, selected), pos[d]))
            if keep != c:
                swaps.append((keep, c, r(c, keep)))
        selected.append(keep)
        taken.add(keep)
    return selected, excluded, swaps


def selection_frequency(features, fold_selections, key=None):
    """Share of fold selections (nested CV) that contain each feature.

    With `key` (e.g. predictors.base_name), a fold counts if it chose any
    feature with the same key, e.g. the same variable at another kernel
    scale. Correlated scales often stand in for each other, so the
    variable-level share shows whether a predictor's information was kept
    even when its exact scale changed. Returns {feature: share in [0, 1]}.
    """
    k = key or (lambda f: f)
    keys = [{k(f) for f in sel} for sel in fold_selections]
    if not keys:
        return {f: np.nan for f in features}
    return {f: sum(k(f) in s for s in keys) / len(keys) for f in features}
