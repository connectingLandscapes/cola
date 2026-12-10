"""
Model interpretation for sdm_model_fitting.py: held-out permutation
importance and accumulated local effects (ALE). Pure Python (no Earth
Engine).

Held-out importance: the blocked-CV fold models predict their own held-out
blocks; a predictor (or a group of predictors, shuffled together with one
row permutation) is shuffled within each held-out fold and the pooled
held-out score drops by its importance. Unlike importance on the training
rows, it does not reward what the forest memorised, and shuffling a group
jointly gives correlated predictors their shared credit.

ALE (Apley & Zhu 2020): the effect of one predictor on the prediction,
built from prediction differences within narrow bins of that predictor,
so it does not average over predictor combinations that never occur (the
weakness of partial dependence with correlated predictors). Curves are
centred so the data-weighted mean effect is zero; for binary models the
units are presence probability.
"""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

# Shape labels (provisional, 2026-11-30): a curve is 'flat' if its range is
# below FLAT_FRACTION of the largest range among the model's predictors;
# 'peaked' / 'U-shaped' if the extreme is interior, both ends lie at
# least END_DROP of the range away from it and the curve runs mostly one
# way on each side of it (Spearman >= MONOTONE_RHO); else 'increasing' /
# 'decreasing' if the Spearman correlation of effect with predictor value
# is at least MONOTONE_RHO in size; else 'mixed'.
FLAT_FRACTION = 0.10
END_DROP = 0.25
MONOTONE_RHO = 0.70
# Shapes are judged on SHAPE_BINS bins (the plotted curves use more), and
# reported only when at least MIN_AGREEMENT of the fold models' curves
# share the final model's shape ('uncertain' otherwise). 3 of 5 folds.
SHAPE_BINS = 10
LOG_DECADES = 3          # symlog x axes show this many decades
MIN_AGREEMENT = 0.6
SHAPES = ['increasing', 'decreasing', 'peaked', 'U-shaped', 'mixed', 'flat',
          'uncertain']


# ── held-out permutation importance ──────────────────────────────────────────

def heldout_permutation_importance(models, predict, X, y, folds, score,
                                   groups, n_repeats=10, seed=42):
    """models: {fold: fitted model}; predict(model, X) -> (n, m) array;
    score(y, pred) -> float (higher is better); groups: {name: [columns]}.
    Returns a DataFrame indexed by group name with: importance (mean drop
    in the pooled held-out score over repeats), importance_sd (over
    repeats), fold_sd (SD across folds of the per-fold drop) and n_features.
    The baseline pooled score is in .attrs['baseline']."""
    y = np.asarray(y)
    ks = sorted(models)
    rows = {k: np.flatnonzero(folds == k) for k in ks}
    parts = {k: X.iloc[rows[k]] for k in ks}

    def pooled(preds):
        out = None
        for k in ks:
            p = preds[k]
            if out is None:
                out = np.full((len(y), p.shape[1]), np.nan)
            out[rows[k]] = p
        return out

    def fold_scores(preds):
        s = []
        for k in ks:
            try:
                s.append(score(y[rows[k]], preds[k]))
            except ValueError:          # e.g. one class in a fold
                s.append(np.nan)
        return np.array(s)

    base = {k: predict(models[k], parts[k]) for k in ks}
    base_score = score(y, pooled(base))
    base_folds = fold_scores(base)

    out = []
    for gi, (name, cols) in enumerate(groups.items()):
        rng = np.random.default_rng([seed, gi])
        drops, fdrops = [], []
        for _ in range(n_repeats):
            preds = {}
            for k in ks:
                Xk = parts[k].copy()
                perm = rng.permutation(len(Xk))
                Xk[cols] = Xk[cols].to_numpy()[perm]
                preds[k] = predict(models[k], Xk)
            drops.append(base_score - score(y, pooled(preds)))
            fdrops.append(base_folds - fold_scores(preds))
        fd = np.nanmean(np.array(fdrops), axis=0)
        out.append({'group': name, 'n_features': len(cols),
                    'importance': float(np.mean(drops)),
                    'importance_sd': float(np.std(drops, ddof=1)) if n_repeats > 1 else np.nan,
                    'fold_sd': float(np.nanstd(fd, ddof=1)) if len(ks) > 1 else np.nan})
    res = pd.DataFrame(out).set_index('group')
    res.attrs['baseline'] = base_score
    return res


def share(importance):
    """Importance as a share of the positive total (negatives count as 0)."""
    pos = np.clip(np.asarray(importance, dtype=float), 0, None)
    tot = pos.sum()
    return pos / tot if tot > 0 else np.zeros_like(pos)


# ── accumulated local effects ────────────────────────────────────────────────

def ale_grid(x, n_bins=20):
    """Bin edges: quantiles of x, or its distinct values if there are few."""
    x = np.asarray(x, dtype=float)
    u = np.unique(x)
    if len(u) <= n_bins + 1:
        return u
    return np.unique(np.quantile(x, np.linspace(0, 1, n_bins + 1)))


def ale_curve(model, predict, X, feature, edges):
    """First-order ALE of `feature` at `edges`. Returns (ale, counts):
    ale is (len(edges), m), centred to data-weighted mean zero; counts[j]
    is the number of rows in the bin ending at edges[j] (counts[0] = 0)."""
    x = X[feature].to_numpy(dtype=float)
    K = len(edges) - 1
    if K < 1:                                  # constant predictor
        m = predict(model, X.iloc[:1]).shape[1]
        return np.zeros((1, m)), np.array([len(x)])
    idx = np.clip(np.searchsorted(edges, x, side='left'), 1, K)
    lo, hi = X.copy(), X.copy()
    lo[feature] = edges[idx - 1]
    hi[feature] = edges[idx]
    d = predict(model, hi) - predict(model, lo)
    counts = np.bincount(idx - 1, minlength=K)
    local = np.vstack([np.bincount(idx - 1, weights=d[:, j], minlength=K)
                       for j in range(d.shape[1])]).T / np.maximum(counts, 1)[:, None]
    acc = np.vstack([np.zeros((1, d.shape[1])), np.cumsum(local, axis=0)])
    mid = (acc[:-1] + acc[1:]) / 2
    acc -= (counts[:, None] * mid).sum(0) / counts.sum()
    return acc, np.concatenate([[0], counts])


def ale_table(models, predict, X, features, outputs, n_bins=20):
    """Long table of ALE curves. models: {name: fitted model} (e.g. 'final'
    and the fold numbers); outputs: names of predict()'s columns. Columns:
    feature, model, output, point, x, ale, n_rows."""
    recs = []
    for f in features:
        edges = ale_grid(X[f], n_bins)
        for mname, model in models.items():
            ale, counts = ale_curve(model, predict, X, f, edges)
            for j, out in enumerate(outputs):
                for p in range(len(edges)):
                    recs.append((f, str(mname), out, p, edges[p], ale[p, j], counts[p]))
    return pd.DataFrame(recs, columns=['feature', 'model', 'output', 'point',
                                       'x', 'ale', 'n_rows'])


def _trend(a):
    """Spearman correlation of a with its position (two points: the sign
    of their difference)."""
    if len(a) == 2:
        return float(np.sign(a[1] - a[0]))
    r = spearmanr(np.arange(len(a)), a)[0]
    return 0.0 if np.isnan(r) else r


def curve_shape(ale, flat_range):
    a = np.asarray(ale, dtype=float)
    R = a.max() - a.min()
    if len(a) < 3 or R < flat_range:
        return 'flat'
    imax, imin = int(np.argmax(a)), int(np.argmin(a))
    if (0 < imax < len(a) - 1 and max(a[0], a[-1]) <= a.max() - END_DROP * R
            and _trend(a[:imax + 1]) >= MONOTONE_RHO
            and _trend(a[imax:]) <= -MONOTONE_RHO):
        return 'peaked'
    if (0 < imin < len(a) - 1 and min(a[0], a[-1]) >= a.min() + END_DROP * R
            and _trend(a[:imin + 1]) <= -MONOTONE_RHO
            and _trend(a[imin:]) >= MONOTONE_RHO):
        return 'U-shaped'
    rho = _trend(a)
    if rho >= MONOTONE_RHO:
        return 'increasing'
    if rho <= -MONOTONE_RHO:
        return 'decreasing'
    return 'mixed'


def ale_summary(ale_df, final='final'):
    """Per (feature, output): ale_range (final model), shape_final (its
    curve's shape), shape_agreement (share of the other models, i.e. the
    folds, whose curve has the same shape; NaN without folds) and shape:
    shape_final when at least MIN_AGREEMENT of the folds agree (or there
    are no folds), else 'uncertain'. The flat threshold is FLAT_FRACTION
    of the largest final-model range for that output. Pass curves on a
    coarse grid (SHAPE_BINS): fine-grid wiggle makes most curves 'mixed'."""
    fin = ale_df[ale_df.model == final]
    rng = fin.groupby(['output', 'feature']).ale.agg(lambda a: a.max() - a.min())
    flat = {o: FLAT_FRACTION * r.max() for o, r in rng.groupby(level=0)}
    recs = []
    for (f, o), g in ale_df.groupby(['feature', 'output'], sort=False):
        shapes = {m: curve_shape(c.sort_values('point').ale, flat[o])
                  for m, c in g.groupby('model')}
        s = shapes[final]
        others = [v for m, v in shapes.items() if m != final]
        agree = np.mean([v == s for v in others]) if others else np.nan
        recs.append({'feature': f, 'output': o, 'ale_range': rng[(o, f)],
                     'shape': s if not others or agree >= MIN_AGREEMENT else 'uncertain',
                     'shape_final': s, 'shape_agreement': agree})
    return pd.DataFrame(recs)


def axis_spec(x, lo_q=0.02, hi_q=0.98):
    """How to draw a predictor's x axis: the lo_q-hi_q quantile range (so
    a sparse tail does not squash the data), on a symlog scale when the
    predictor is non-negative and right-skewed (median below 5% of the
    upper limit, e.g. population, built-up fraction), whose linear part
    spans at most LOG_DECADES decades below the upper limit."""
    x = np.asarray(x, dtype=float)
    lo, hi = np.quantile(x, [lo_q, hi_q])
    if hi <= lo:
        lo, hi = x.min(), x.max()
    pos = x[x > 0]
    log = bool(x.min() >= 0 and hi > 0 and np.median(x) < 0.05 * hi and len(pos))
    return {'lo': lo, 'hi': hi, 'log': log,
            'linthresh': (max(float(np.quantile(pos, 0.05)), hi * 10.0 ** -LOG_DECADES)
                          if log else None)}


def plot_ale(ale_df, order, labels, path, title='', ncols=4, axes_spec=None,
             xlabels=None, factors=None):
    """Grid of ALE curves, one panel per feature in `order`: the final
    model in black (one colour per output for multiclass), fold models
    thin grey, a rug of the bin edges (data quantiles). labels: {feature:
    panel title}; axes_spec: {feature: axis_spec()}; xlabels: {feature:
    x-axis label}; factors: {feature: multiplier from stored to display
    units}. Returns the path, or None if matplotlib is missing."""
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
    except ImportError:
        return None
    axes_spec, xlabels, factors = axes_spec or {}, xlabels or {}, factors or {}
    outputs = list(dict.fromkeys(ale_df.output))
    n = len(order)
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(3.3 * ncols, 2.9 * nrows),
                             squeeze=False)
    colours = plt.rcParams['axes.prop_cycle'].by_key()['color']
    for ax, f in zip(axes.flat, order):
        k = factors.get(f, 1)
        g = ale_df[ale_df.feature == f]
        for j, o in enumerate(outputs):
            for m, c in g[g.output == o].groupby('model'):
                c = c.sort_values('point')
                if m == 'final':
                    ax.plot(c.x * k, c.ale, lw=2, zorder=3,
                            color='black' if len(outputs) == 1 else colours[j % len(colours)],
                            label=o if len(outputs) > 1 else None)
                else:
                    ax.plot(c.x * k, c.ale, lw=0.8, color='0.65', zorder=2)
        xs = g[(g.model == 'final') & (g.output == outputs[0])].x * k
        ax.plot(xs, np.full(len(xs), 0), '|', color='0.4', ms=6,
                transform=ax.get_xaxis_transform())
        ax.axhline(0, color='0.85', lw=0.8, zorder=1)
        spec = axes_spec.get(f)
        if spec:
            if spec['log']:
                ax.set_xscale('symlog', linthresh=spec['linthresh'] * k)
            if spec['log']:            # no padding below 0 on a log axis
                ax.set_xlim(spec['lo'] * k, spec['hi'] * k * 1.1)
            else:
                pad = 0.02 * (spec['hi'] - spec['lo']) * k
                ax.set_xlim(spec['lo'] * k - pad, spec['hi'] * k + pad)
            inside = g[(g.x >= spec['lo']) & (g.x <= spec['hi'])].ale
            if len(inside):
                span = inside.max() - inside.min()
                ax.set_ylim(inside.min() - 0.08 * span - 1e-9,
                            inside.max() + 0.08 * span + 1e-9)
        ax.set_title(labels.get(f, f), fontsize=8)
        ax.set_xlabel(xlabels.get(f, ''), fontsize=7)
        ax.tick_params(labelsize=7)
    for ax in list(axes.flat)[n:]:
        ax.axis('off')
    if len(outputs) > 1:
        axes.flat[0].legend(fontsize=6)
    fig.suptitle(title, fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path
