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
500 habitat cells (measured_reach(): for each cell, the distance to its
n-th nearest valid cell, n being the cells the search reaches, so that
coasts and nodata do not shorten it; median over the sample). Fewer cells
give an unstable median: reach varies widely between cells, and the median
of 50 varied by 5-19% between samples on the civet, Sabah and pig maps,
against 1-5% for 500. The habitat-weighted median resistance R_typ gives a
second estimate, dThreshold / R_typ, printed for comparison only. It can
overstate the reach about twice (Sabah clouded leopard at 500 m, where
habitat sits on the lowest resistance while paths between habitat cross
the matrix), so the spacing is not set from it.

Kernels: s <= 0.3 x real reach (0.2 x for the gaussian kernel).
Corridors: s <= 0.3 x real reach, averaging runs; 0.1 x for a single
lattice. On the clouded leopard map (300 points, threshold 100,000,
tolerance 2,000) the default spacing is 32 cells (0.3 x a measured reach
of 107.5 cells). With a 5% target it stopped after 32 runs (change 4.5%),
5.5% from the random-point mean; with the default 4% target, after 64
runs (change 2.7%), 3.1% from it. The spacing does not need to be
finer than the corridors are wide: lattice points are only pair ends.

Where the fractions come from: tiger_corridors tests on civet (300 m),
Sabah (1.2 km) and pig (2 km) landscapes, re-expressed in measured-reach
units (2,000 sample cells), and the Sabah clouded leopard map at 500 m.
The defaults hold at about 5% median error. Pig sets the bound for
kernels (6.0% at 0.38 x), gaussian kernels 2.8-4.1% at 0.19-0.25 x, a
single lcc lattice 5.9-7.4% at 0.10-0.12 x. On the leopard map crk had
5.1% error at 0.3 x measured reach but 10-17% at 0.3 x dThreshold / R_typ.
Finer spacing costs time: sources per lattice grow as 1 / s^2, and lcc
pairs as about 1 / s^4.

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
    NaN or where the resistance grid res has no data (-9999). Float32,
    like q, to save memory; sums of weights are taken in float64.
    """
    w = np.where(np.isfinite(q), q, 0.0).astype(np.float32)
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
    cum = np.cumsum(wv[o], dtype=np.float64)
    return float(rv[o][np.searchsorted(cum, 0.5 * cum[-1])])


def strip_rows(shape, cells=2**24):
    """Row strips (r0, r1) of about cells cells each, for scanning a raster."""
    H, W = shape
    step = max(1, cells // max(1, W))
    return [(r0, min(H, r0 + step)) for r0 in range(0, H, step)]


def sample_habitat_cells(getW, shape, n, seed=0):
    """
    Up to n distinct cells drawn with probability proportional to their
    habitat weight, from a fixed seed. getW(r0, r1) gives weight rows
    r0:r1, so the raster is scanned in strips and need not fit in
    memory; the cells do not depend on how the weights are stored.
    Returns rows and columns, in draw order.
    """
    H, W = shape
    strips = strip_rows(shape)
    sums = np.array([getW(a, b).sum(dtype=np.float64) for a, b in strips])
    cum = np.concatenate([[0.0], np.cumsum(sums)])
    if cum[-1] <= 0:
        raise ValueError('No cells with habitat value above 0 on the resistance grid.')
    # Draws with replacement; the first n distinct cells are kept
    u = np.random.default_rng(seed).random(4 * n) * cum[-1]
    k = np.clip(np.searchsorted(cum, u, side='right') - 1, 0, len(strips) - 1)
    cells = np.empty(len(u), dtype=np.int64)
    for t in np.unique(k):
        m = k == t
        a, b = strips[t]
        cw = np.cumsum(getW(a, b).ravel(), dtype=np.float64)
        idx = np.minimum(np.searchsorted(cw, u[m] - cum[t], side='right'), cw.size - 1)
        cells[m] = a * W + idx
    _, first = np.unique(cells, return_index=True)
    cells = cells[np.sort(first)[:n]]
    return cells // W, cells % W


REACH_SAMPLE = 500


def reach_from_cells(rows, cols, readR, shape, cellSize, dThreshold):
    """
    Real reach in map units from searches out of the given cells, median
    over the cells. Each cell's reach is the distance from it to its n-th
    nearest valid cell, where n is the number of cells within dThreshold:
    the radius of the circle with that area, except that nodata, sea and
    the raster edge do not count towards the circle. readR(r0, r1, c0, c1)
    gives that window of the resistance grid (preprocessed); each search
    runs on a window of dThreshold around its cell, which holds every
    cell it can reach.
    """
    import grid_dijkstra as gd
    m = gd._margin(dThreshold, cellSize)
    radii = []
    for r, c in zip(rows, cols):
        r, c = int(r), int(c)
        r0, r1 = max(0, r - m), min(shape[0], r + m + 1)
        c0, c1 = max(0, c - m), min(shape[1], c + m + 1)
        win = readR(r0, r1, c0, c1)
        k = gd.crk_windowed(win, np.array([r - r0]), np.array([c - c0]),
                            cellSize, dThreshold, 'linear', verbose=False)
        n = int(np.count_nonzero(k > 0))
        vr, vc = np.nonzero(win >= 1)
        d2 = (vr - (r - r0)) ** 2 + (vc - (c - c0)) ** 2
        radii.append(float(np.sqrt(np.partition(d2, n - 1)[n - 1])) if n > 0 else 0.0)
    return float(np.median(radii)) * cellSize


def measured_reach(r, w, cellSize, dThreshold, nSample=REACH_SAMPLE, seed=0):
    """
    Real reach in map units (reach_from_cells()) from a sample of nSample
    habitat cells, drawn with probability proportional to w from a fixed
    seed.
    """
    rows, cols = sample_habitat_cells(lambda a, b: w[a:b], w.shape, nSample, seed)
    return reach_from_cells(rows, cols, lambda r0, r1, c0, c1: r[r0:r1, c0:c1], r.shape,
                            cellSize, dThreshold)


def typical_resistance_strips(getR, getW, shape, cells=2**24):
    """
    typical_resistance() computed in row strips: getR(r0, r1) and
    getW(r0, r1) give rows r0:r1 of the resistance (preprocessed) and the
    weights. Equal weights of equal resistance are pooled, so memory
    grows with the number of distinct resistance values.
    """
    vals, wsum = np.zeros(0, dtype=np.float64), np.zeros(0, dtype=np.float64)
    for a, b in strip_rows(shape, cells):
        res, w = getR(a, b), getW(a, b)
        sel = (w > 0) & (res != -9999)
        if not np.any(sel):
            continue
        u, inv = np.unique(np.concatenate([vals, res[sel].astype(np.float64)]),
                           return_inverse=True)
        wsum = np.bincount(inv, weights=np.concatenate([wsum, w[sel]]), minlength=len(u))
        vals = u
    if len(vals) == 0:
        raise ValueError('No cells with habitat value above 0 on the resistance grid.')
    cum = np.cumsum(wsum)
    return float(vals[np.searchsorted(cum, 0.5 * cum[-1])])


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


def lattice_cells(getW, shape, s, origins):
    """
    Lattice sources for several origins, scanning the weights in strips
    (getW(r0, r1) gives weight rows r0:r1). Returns a list of (rows,
    cols, weights), one per origin, each as lattice() gives it, and the
    number of cells with weight above 0 and their total weight.
    """
    out = [([], [], []) for _ in origins]
    nValid, wTotal = 0, 0.0
    for a, b in strip_rows(shape):
        wb = getW(a, b)
        nValid += int(np.count_nonzero(wb > 0))
        wTotal += float(wb.sum(dtype=np.float64))
        for k, (r0, c0) in enumerate(origins):
            first = a + (r0 - a) % s
            if first >= b:
                continue
            rr = np.arange(first, b, s, dtype=np.int64)
            cc = np.arange(c0, shape[1], s, dtype=np.int64)
            rows = np.repeat(rr, len(cc))
            cols = np.tile(cc, len(rr))
            ws = wb[rows - a, cols]
            keep = ws > 0
            out[k][0].append(rows[keep])
            out[k][1].append(cols[keep])
            out[k][2].append(ws[keep])

    def cat(x, dt):
        return np.concatenate(x).astype(dt) if x else np.zeros(0, dtype=dt)
    res = [(cat(r, np.int64), cat(c, np.int64), cat(w, np.float64)) for r, c, w in out]
    return res, nValid, wTotal


def run_origins(s, nRuns, seed):
    """Origins (a, b) of the two lattices of each of nRuns averaged lcc
    runs, as lcc_lattice() draws them from seed."""
    rng = np.random.default_rng(seed)
    return [_origins(s, rng) for _ in range(nRuns)]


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
    ws = w[rows, cols].astype(np.float64)
    keep = ws > 0
    return rows[keep], cols[keep], ws[keep]


def report(kind, nPoints, w, rTyp, dThreshold, reach, s, suggested, cellSize, fraction):
    """Pre-run report."""
    report_stats(kind, nPoints, int(np.count_nonzero(w > 0)), float(w.sum(dtype=np.float64)),
                 rTyp, dThreshold,
                 reach, s, suggested, cellSize, fraction)


def report_stats(kind, nPoints, nValid, wTotal, rTyp, dThreshold, reach, s, suggested,
                 cellSize, fraction):
    """Pre-run report from the number of habitat cells and their total
    weight."""
    print(f'Lattice sources ({kind}): {nPoints:,} points modelled; {nValid:,} habitat '
          f'cells, habitat total {wTotal:,.1f}', flush=True)
    typ = dThreshold / rTyp
    print(f'Real reach {reach:,.0f} map units ({reach / cellSize:,.1f} cells) measured '
          f'from sample searches; threshold / habitat-weighted median resistance {rTyp:g} '
          f'gives {typ:,.0f} ({typ / cellSize:,.1f} cells)', flush=True)
    print(f'Suggested spacing {suggested} cells ({fraction} x measured reach); using {s} '
          f'cells, about {nValid // (s * s):,} sources per lattice', flush=True)
    if nPoints > wTotal:
        print(f'Warning: {nPoints:,} points is more than the habitat total '
              f'{wTotal:,.1f}; the point sampler could not place that many.', flush=True)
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


def change_strips(getK, getHalf, shape, band, maxValues=2**25):
    """
    change() of the means getK and getHalf (functions giving rows r0:r1)
    over the cells at least band cells from the raster edge, computed in
    row strips so that no raster-sized copies are made. With more
    interior cells than maxValues, the median is taken over every n-th
    selected cell.
    """
    H, W = shape
    interior = (band, H - band, band, W - band) if 2 * band < H and 2 * band < W else (0, H, 0, W)
    strips = [(max(r0, interior[0]), min(r1, interior[1])) for r0, r1 in strip_rows(shape)]
    strips = [(r0, r1) for r0, r1 in strips if r1 > r0]
    c0, c1 = interior[2], interior[3]
    ta = tb = 0.0
    n = 0
    for r0, r1 in strips:
        ta += float(getK(r0, r1)[:, c0:c1].sum(dtype=np.float64))
        tb += float(getHalf(r0, r1)[:, c0:c1].sum(dtype=np.float64))
        n += (r1 - r0) * (c1 - c0)
    if ta <= 0 or tb <= 0:
        return np.inf
    stride = max(1, -(-n // maxValues))
    vals = []
    for r0, r1 in strips:
        x = getK(r0, r1)[:, c0:c1].ravel() / ta
        y = getHalf(r0, r1)[:, c0:c1].ravel() / tb
        sel = (x > 0.01 / n) & (y > 0)
        v = np.abs(x[sel] / y[sel] - 1)
        vals.append(v[::stride] if stride > 1 else v)
    vals = np.concatenate(vals)
    return float(np.median(vals)) if len(vals) else np.inf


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
    if cross is None:
        pairs = gd.lcc_pairs_window(r, rows, cols, cellSize, dThreshold,
                                    memGB=memGB, nThreads=nThreads, verbose=False)
    else:
        # Only pairs with one source in each lattice count
        pairs = gd.lcc_cross_pairs_window(r, rows, cols, cross, cellSize, dThreshold,
                                          memGB=memGB, nThreads=nThreads, verbose=False)
    if len(pairs) == 0:
        return None, 0
    counts = gd.lcc_grid(r, rows, cols, pairs, cellSize, dThreshold, corrTolerance,
                         memGB=memGB, nThreads=nThreads, verbose=False, weights=ws)
    counts *= scale
    return counts, len(pairs)


def _ratio(a, b):
    """a / b, or 0 when b is 0 (a lattice with no habitat has no corridors)."""
    return a / b if b > 0 else 0.0


def _duration(sec):
    """A time in seconds as s, min or h."""
    if sec < 120:
        return f'{sec:.0f} s'
    if sec < 7200:
        return f'{sec / 60:.0f} min'
    return f'{sec / 3600:.1f} h'


def lcc_lattice(r, w, cellSize, dThreshold, corrTolerance, nPoints, s,
                targetError=0.04, maxShifts=64, seed=None, reach=None,
                memGB=8, nThreads=1, verbose=True, maxHours=None, checkpoint=None):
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
    the change estimates the error of the average itself, slightly low
    (0.8 to 0.94 times the error in tests; on the clouded leopard map,
    change 4.5% at 32 runs against an error of 5.5%), hence the 4%
    default for about 5%. The
    comparison skips a band of one real reach (reach, map
    units) along the raster edge, where sources beyond the edge are
    missing.

    After the first run the time for maxShifts runs is projected. The
    change shrinks by about 1 / sqrt(2) per doubling of the runs, so a
    check whose change is above sqrt(2) x targetError reports that the
    next doubling is unlikely to converge, with the runs and time the
    target would likely take. With maxHours, a check that has not
    converged stops the loop if the next doubling (about the time so far)
    would end past maxHours from the start. checkpoint(mean, k, change),
    if given, is called with the running mean at each check, so an
    interrupted run keeps its last averaged surface.

    Returns the mean surface, the number of runs and the last change
    (NaN for a single run).
    """
    tic = time.perf_counter()
    single = maxShifts == 1 or s == 1
    rng = np.random.default_rng(seed)
    band = 0 if reach is None else int(np.ceil(reach / cellSize))
    # Memory: the weights, the running total and the total at the last
    # check stay in memory alongside each run; the path searches get the
    # rest of memGB. lcc_grid() counts the resistance, its float32
    # corridor counts and its running count of valid cells (int32) itself.
    held = w.nbytes + (1 if single else 2) * 4 * r.size
    fixed = held + r.nbytes + 8 * (r.size + 1)
    if fixed >= memGB * 2**30:
        raise MemoryError(
            f'Lattice corridors need about {fixed / 2**30:.2f} GB for raster-sized arrays '
            f'({fixed / r.size:.0f} bytes per cell) before any path searches, more than the '
            f'{memGB:g} GB memory budget. Raise the budget if the machine has the memory, '
            f'or use lcc_hpc.py, which works on windows of the raster.')
    if verbose:
        print(f'Memory: about {fixed / 2**30:.2f} GB for raster-sized arrays '
              f'({fixed / r.size:.0f} bytes per cell); path searches use the rest of the '
              f'{memGB:g} GB budget', flush=True)
    memGB = memGB - held / 2**30
    total = np.zeros(r.shape, dtype=np.float32)
    half = None
    delta = np.nan
    k = 0
    nRuns = 1 if single else maxShifts
    while k < nRuns:
        if single:
            rows, cols, ws = lattice(w, s)
            counts, nPairs = _lcc_run(r, rows, cols, ws, None,
                                      _ratio(nPoints * (nPoints - 1), ws.sum()**2),
                                      cellSize, dThreshold, corrTolerance, memGB, nThreads)
            where = f'origin ({s // 2}, {s // 2})'
        else:
            a, b = _origins(s, rng)
            ra, ca, wa = lattice(w, s, *a)
            rb, cb, wb = lattice(w, s, *b)
            rows, cols, ws = np.r_[ra, rb], np.r_[ca, cb], np.r_[wa, wb]
            scale = _ratio(nPoints * (nPoints - 1), 2 * wa.sum() * wb.sum())
            counts, nPairs = _lcc_run(r, rows, cols, ws, len(ra), scale, cellSize,
                                      dThreshold, corrTolerance, memGB, nThreads)
            where = f'origins {a} and {b}'
        if counts is not None:
            total += counts
            del counts
        k += 1
        elapsed = time.perf_counter() - tic
        if verbose:
            print(f'Lattice run {k}: {where}, {len(rows):,} sources, {nPairs:,} corridors, '
                  f'{elapsed:.1f} s', flush=True)
            if k == 1 and nRuns > 1:
                print(f'  {nRuns} runs, the most allowed, would take about '
                      f'{_duration(elapsed * nRuns)}', flush=True)
        timedOut = False
        if not single and k >= 2 and (k & (k - 1)) == 0:
            # k is a power of 2: compare with the mean at k / 2
            h = k // 2
            delta = change_strips(lambda a, b: total[a:b] / k, lambda a, b: half[a:b] / h,
                                  r.shape, band)
            if verbose:
                print(f'  change from {k // 2} to {k} runs: {100 * delta:.2f}% '
                      f'(stop below {100 * targetError:.2f}%)', flush=True)
            if checkpoint is not None:
                mean = total / k
                checkpoint(mean, k, delta)
                del mean
            if delta < targetError:
                break
            if (verbose and targetError > 0 and 2 * k <= nRuns
                    and delta > np.sqrt(2) * targetError):
                # Checks fall at powers of 2: the first one past k (delta / target)^2
                need = 2 ** int(np.ceil(np.log2(k * (delta / targetError)**2)))
                print(f'  the change falls by about 1/sqrt(2) per doubling, so {2 * k} runs '
                      f'are unlikely to reach the target; it would likely take at least '
                      f'{need:,} runs (about {_duration(elapsed / k * need)} in all)', flush=True)
            if maxHours is not None and k < nRuns and 2 * elapsed > maxHours * 3600:
                timedOut = True
                break
        if not single and (k & (k - 1)) == 0:
            if half is None:
                half = total.copy()
            else:
                half[:] = total
    if verbose and not single:
        if delta < targetError:
            print(f'Converged after {k} lattice runs (change {100 * delta:.2f}%)', flush=True)
        elif timedOut:
            print(f'Stopped at {k} lattice runs without converging (change '
                  f'{100 * delta:.2f}%, target {100 * targetError:.2f}%): {2 * k} runs would '
                  f'take about {_duration(2 * elapsed)}, past the {maxHours:g} hour limit',
                  flush=True)
        else:
            print(f'Stopped at {k} lattice runs without converging (change '
                  f'{100 * delta:.2f}%, target {100 * targetError:.2f}%); a finer '
                  f'spacing or more runs would reduce the error', flush=True)
    return total / k, k, delta
