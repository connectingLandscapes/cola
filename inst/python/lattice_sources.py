# -*- coding: utf-8 -*-
"""
Lattice sources for crk and lcc.

Instead of drawing N random source points weighted by habitat (as
create_source_points.py does), a lattice run puts a source on every s-th
row and column, with weight w = q, the habitat value the point sampler
uses for that cell. Scaled by N / W (kernels) or N (N - 1) / W^2
(corridors), where W is the total weight, a lattice run gives the
expected output of a run with N random points, in one deterministic run
whose cost does not grow with N.

Why the factors hold: the sampler keeps cell i with probability q_i
(about sum(q) cells in all) and then picks N of those, so cell i is chosen
with probability about N q_i / sum(q), and a pair of cells i, j with
probability about N (N - 1) q_i q_j / sum(q)^2. A lattice source stands for
its s x s block of cells, so sum(q) is about s^2 W and the factors of s
cancel.

Corridors converge more slowly than kernels, so lcc averages several
runs, stopping when the running mean stops changing (lcc_lattice()).
Each run pairs the sources of two lattices with independent random
origins, A and B, scaled by N (N - 1) / (2 W_A W_B). Over random origins
every pair offset is equally likely, so the average is unbiased and its
only error is the run-to-run variance that the stopping rule measures.
Pairs within one shifted lattice only ever sit a multiple of s apart,
which biases the average in a way that more shifts do not remove (on the
clouded leopard map, 3.5% low in total and 14% per cell at 0.5 x reach).
Kernels are a plain sum over sources, so one run at the kernel spacing is
enough.

Spacing is set from the "real reach", how far the distance threshold gets
an animal on the ground. It is measured from searches out of a sample of
habitat cells (measured_reach(): the radius of a circle with the area each
search reaches, median over the sample). The habitat-weighted median
resistance R_typ gives a quicker estimate, dThreshold / R_typ, but it
overstates the reach where habitat sits on the lowest resistance while
paths between habitat cross the matrix (on the Sabah clouded leopard map,
R_typ = 1 gave 100 cells against a measured 53, and spacing from it missed
the 5% target by 2-3x).

Kernels: s <= 0.3 x real reach (0.2 x for the gaussian kernel).
Corridors: s <= 0.3 x real reach, averaging runs; 0.1 x for a single
lattice. On the clouded leopard map (300 points, threshold 100,000,
tolerance 2,000) the averaged runs were about 3% from the random-point
mean at 0.3 x and about 7% at 0.5 x. The spacing does not need to be
finer than the corridors are wide: lattice points are only pair ends.

Where the fractions come from: they were first calibrated (tiger_corridors
tests on civet, Sabah and pig landscapes) with the reach taken as
dThreshold / R_typ. Measured reach is shorter wherever R_typ understates
the resistance animals cross, so the same fraction of measured reach is
the same or finer spacing, and costlier: sources per lattice grow as
1 / s^2, and lcc pairs as about 1 / s^4. On the clouded leopard map the
measured-reach fractions were needed to reach the 5% target (crk 5.1%
error at 0.3 x measured reach, 10-17% at 0.3 x dThreshold / R_typ).

@author: pj276
"""
import time

import numpy as np

# Spacing as a fraction of the real reach
CRK_SPACING = 0.3
CRK_SPACING_GAUSSIAN = 0.2
LCC_SPACING = 0.3
LCC_SPACING_SINGLE = 0.1


def rescale_habitat(r, sMin, sMax, isSuitability='Yes'):
    """
    Habitat value q in 0-1, as create_source_points.py computes it: cells
    outside [sMin, sMax] and nodata (-9999) become NaN, the rest are
    rescaled to 0-1, and inverted if the raster is resistance
    (isSuitability 'No'). Modifies r in place, as the sampler does.
    """
    r[r == -9999] = np.nan
    r[r < sMin] = np.nan
    r[r > sMax] = np.nan
    q = (r - sMin) / (sMax - sMin)
    if isSuitability == 'No':
        q = 1 - q
    return q


def habitat_weights(q, res):
    """
    Lattice weight of every cell: the habitat value q, with 0 where q is
    NaN or where the resistance grid res has no data (-9999).
    """
    w = np.where(np.isfinite(q), q, 0.0).astype(np.float64)
    w[res == -9999] = 0.0
    w[w < 0] = 0.0
    return w


def typical_resistance(res, w):
    """
    Habitat-weighted median resistance: sort cells by resistance and take
    the resistance at which the cumulative weight reaches half the total.
    """
    sel = (w > 0) & (res != -9999)
    if not np.any(sel):
        raise ValueError('No cells with habitat value above 0 on the resistance grid.')
    rv = res[sel].astype(np.float64)
    wv = w[sel]
    o = np.argsort(rv, kind='stable')
    cum = np.cumsum(wv[o])
    return float(rv[o][np.searchsorted(cum, 0.5 * cum[-1])])


def measured_reach(r, w, cellSize, dThreshold, nSample=50, seed=0):
    """
    Real reach in map units: for a sample of habitat cells (drawn with
    probability proportional to w, from a fixed seed), the radius of the
    circle with the same area as the cells within dThreshold, median over
    the sample.
    """
    import grid_dijkstra as gd
    p = w.ravel() / w.sum()
    n = min(nSample, int(np.count_nonzero(p)))
    cells = np.random.default_rng(seed).choice(w.size, n, replace=False, p=p)
    rows, cols = np.divmod(cells, w.shape[1])
    radii = []
    for i in range(n):
        k = gd.crk_windowed(r, rows[i:i + 1], cols[i:i + 1], cellSize, dThreshold,
                            'linear', verbose=False)
        radii.append(np.sqrt(np.count_nonzero(k > 0) / np.pi))
    return float(np.median(radii)) * cellSize


def suggest_spacing(reach, cellSize, fraction):
    """Spacing in cells, fraction x real reach (map units), at least 1."""
    return max(1, int(np.floor(fraction * reach / cellSize)))


def parse_spacing(spacing, reach, cellSize, fraction):
    """
    Spacing in cells from a user value: 'auto' (or None) for the
    suggested spacing, otherwise a number of cells.
    """
    suggested = suggest_spacing(reach, cellSize, fraction)
    if spacing is None or str(spacing).lower() == 'auto':
        return suggested, suggested
    s = int(float(spacing))
    if s < 1:
        raise ValueError('Lattice spacing should be at least 1 cell.')
    return s, suggested


def lattice(w, s, r0=None, c0=None):
    """
    Rows, columns and weights of lattice sources at spacing s (cells)
    with origin (r0, c0), keeping cells with weight above 0. The default
    origin is (s // 2, s // 2).
    """
    if r0 is None:
        r0 = s // 2
    if c0 is None:
        c0 = s // 2
    rr = np.arange(r0, w.shape[0], s, dtype=np.int64)
    cc = np.arange(c0, w.shape[1], s, dtype=np.int64)
    rows = np.repeat(rr, len(cc))
    cols = np.tile(cc, len(rr))
    ws = w[rows, cols]
    keep = ws > 0
    return rows[keep], cols[keep], ws[keep]


def report(kind, nPoints, w, rTyp, dThreshold, reach, s, suggested, cellSize, fraction):
    """Pre-run report."""
    nValid = int(np.count_nonzero(w > 0))
    print(f'Lattice sources ({kind}): {nPoints:,} points modelled; {nValid:,} habitat '
          f'cells, habitat total {w.sum():,.1f}', flush=True)
    print(f'Real reach {reach:,.0f} map units ({reach / cellSize:,.1f} cells) measured '
          f'from sample searches (threshold / habitat-weighted median resistance '
          f'{rTyp:g} would give {dThreshold / rTyp / cellSize:,.1f} cells)', flush=True)
    print(f'Suggested spacing {suggested} cells ({fraction} x real reach); using {s} '
          f'cells, about {nValid // (s * s):,} sources per lattice', flush=True)
    if nPoints > w.sum():
        print(f'Warning: {nPoints:,} points is more than the habitat total '
              f'{w.sum():,.1f}; the point sampler could not place that many.', flush=True)
    if s > suggested:
        print('Warning: the spacing is coarser than suggested, so the lattice may '
              'not match the average of random-point runs closely.', flush=True)


def crk_lattice(r, w, cellSize, dThreshold, tForm, nPoints, s, tkv='no', kvol=1,
                memGB=8, nThreads=1, verbose=True):
    """
    Kernel surface of a lattice at spacing s, scaled to the expected
    surface of a crk run with nPoints random points (factor nPoints / W).
    """
    import grid_dijkstra as gd
    rows, cols, ws = lattice(w, s)
    if len(rows) == 0:
        raise Exception('No lattice sources fall on habitat. Use a finer spacing.')
    W = ws.sum()
    if verbose:
        print(f'Lattice of {len(rows):,} sources, total weight {W:,.2f}, '
              f'scale {nPoints / W:.6g}', flush=True)
    ksum = gd.crk_windowed(r, rows, cols, cellSize, dThreshold, tForm, tkv=tkv,
                           kvol=kvol, memGB=memGB, nThreads=nThreads,
                           verbose=verbose, weights=ws)
    return ksum * (nPoints / W)


def _interior(shape, band):
    """Cells at least band cells from the raster edge (all if none are)."""
    m = np.zeros(shape, dtype=bool)
    if 2 * band < shape[0] and 2 * band < shape[1]:
        m[band:shape[0] - band, band:shape[1] - band] = True
    else:
        m[:] = True
    return m


def change(mK, mHalf, interior):
    """
    Median |M_K / M_{K/2} - 1| over interior cells above 1% of the mean,
    after scaling both to equal totals there.
    """
    a = mK[interior]
    b = mHalf[interior]
    ta, tb = a.sum(), b.sum()
    if ta <= 0 or tb <= 0:
        return np.inf
    a = a / ta
    b = b / tb
    sel = (a > 0.01 * a.mean()) & (b > 0)
    if not np.any(sel):
        return np.inf
    return float(np.median(np.abs(a[sel] / b[sel] - 1)))


def _origins(s, rng):
    """
    Two different random lattice origins at spacing s (s >= 2). Requiring
    b != a means pairs whose row and column offsets are both multiples of
    s (about 1 / s^2 of all offsets) are never drawn; the other offsets
    are drawn a little more often, so the total stays unbiased and the
    per-cell effect is negligible.
    """
    a = rng.integers(0, s, 2)
    while True:
        b = rng.integers(0, s, 2)
        if (a != b).any():
            return (int(a[0]), int(a[1])), (int(b[0]), int(b[1]))


def _lcc_run(r, rows, cols, ws, cross, scale, cellSize, dThreshold, corrTolerance,
             memGB, nThreads):
    """
    Weighted corridor counts x scale for sources rows, cols with weights
    ws. With cross (the number of sources in the first lattice), only
    pairs with one source in each lattice count. Returns (counts or None,
    number of corridors).
    """
    import grid_dijkstra as gd
    if len(rows) < 2:
        return None, 0
    pairs = gd.lcc_pairs_window(r, rows, cols, cellSize, dThreshold,
                                memGB=memGB, nThreads=nThreads, verbose=False)
    if cross is not None:
        pairs = pairs[(pairs[:, 0] < cross) != (pairs[:, 1] < cross)]
    if len(pairs) == 0:
        return None, 0
    counts = gd.lcc_grid(r, rows, cols, pairs, cellSize, dThreshold, corrTolerance,
                         memGB=memGB, nThreads=nThreads, verbose=False, weights=ws)
    counts *= scale
    return counts, len(pairs)


def lcc_lattice(r, w, cellSize, dThreshold, corrTolerance, nPoints, s,
                targetError=0.05, maxShifts=32, seed=None, reach=None,
                memGB=8, nThreads=1, verbose=True):
    """
    Corridor surface from lattices at spacing s, scaled to the expected
    surface of an lcc run with nPoints random points.

    With maxShifts 1 (or s 1), one lattice with origin (s // 2, s // 2),
    all its pairs, scaled by nPoints (nPoints - 1) / W^2. Otherwise each
    run takes two lattices with different random origins (from seed),
    A and B, counts only pairs with one source in each, and is scaled by
    nPoints (nPoints - 1) / (2 W_A W_B). At 2, 4, 8, ... runs the mean is
    compared with the mean at half as many runs, and the loop stops when
    the median relative change is below targetError, or at maxShifts
    runs. Because two-origin runs are unbiased, M_K - M_{K/2} has the
    same spread as the error of M_K (variance sigma^2 / K for both), so
    the change estimates the error of the average itself (on the clouded
    leopard map: change 4.1% at 32 runs, error about 4.3%). The
    comparison skips a band of one real reach (reach, map
    units) along the raster edge, where sources beyond the edge are
    missing.

    Returns the mean surface, the number of runs and the last change
    (NaN for a single run).
    """
    tic = time.perf_counter()
    single = maxShifts == 1 or s == 1
    rng = np.random.default_rng(seed)
    band = 0 if reach is None else int(np.ceil(reach / cellSize))
    interior = None if single else _interior(r.shape, band)
    total = np.zeros(r.shape)
    half = None
    delta = np.nan
    k = 0
    nRuns = 1 if single else maxShifts
    while k < nRuns:
        if single:
            rows, cols, ws = lattice(w, s)
            counts, nPairs = _lcc_run(r, rows, cols, ws, None,
                                      nPoints * (nPoints - 1) / max(ws.sum(), 1e-300)**2,
                                      cellSize, dThreshold, corrTolerance, memGB, nThreads)
            where = f'origin ({s // 2}, {s // 2})'
        else:
            a, b = _origins(s, rng)
            ra, ca, wa = lattice(w, s, *a)
            rb, cb, wb = lattice(w, s, *b)
            rows, cols, ws = np.r_[ra, rb], np.r_[ca, cb], np.r_[wa, wb]
            scale = nPoints * (nPoints - 1) / (2 * max(wa.sum(), 1e-300) * max(wb.sum(), 1e-300))
            counts, nPairs = _lcc_run(r, rows, cols, ws, len(ra), scale, cellSize,
                                      dThreshold, corrTolerance, memGB, nThreads)
            where = f'origins {a} and {b}'
        if counts is not None:
            total += counts
            del counts
        k += 1
        if verbose:
            print(f'Lattice run {k}: {where}, {len(rows):,} sources, {nPairs:,} corridors, '
                  f'{time.perf_counter() - tic:.1f} s', flush=True)
        if not single and k >= 2 and (k & (k - 1)) == 0:
            # k is a power of 2: compare with the mean at k / 2
            delta = change(total / k, half / (k // 2), interior)
            if verbose:
                print(f'  change from {k // 2} to {k} runs: {100 * delta:.2f}% '
                      f'(stop below {100 * targetError:.2f}%)', flush=True)
            if delta < targetError:
                break
        if not single and (k & (k - 1)) == 0:
            half = total.copy()
    if verbose and not single:
        if delta < targetError:
            print(f'Converged after {k} lattice runs (change {100 * delta:.2f}%)', flush=True)
        else:
            print(f'Stopped at {k} lattice runs without converging (change '
                  f'{100 * delta:.2f}%, target {100 * targetError:.2f}%); a finer '
                  f'spacing or more runs would reduce the error', flush=True)
    return total / k, k, delta
