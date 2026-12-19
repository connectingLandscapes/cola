# -*- coding: utf-8 -*-
"""
Check lattice sources (lattice_sources.py) and the source weights they
use in grid_dijkstra's kernels and corridors.

Run with pytest, or directly:
    python inst/python/tests/test_lattice_sources.py
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PYDIR = os.path.dirname(HERE)
sys.path.insert(0, PYDIR)

import grid_dijkstra as gd
import lattice_sources as ls


def landscape(seed=5, shape=(60, 70)):
    """Resistance 1-20 with nodata holes, and a habitat raster (0-100)
    that falls as resistance rises."""
    rng = np.random.default_rng(seed)
    r = rng.uniform(1, 20, size=shape).astype('float32')
    r[rng.random(shape) < 0.05] = -9999
    hab = (100 * (1 - (r - 1) / 19) ** 2).astype('float32')
    hab[r == -9999] = -9999
    return r, hab


def sample_points(hab, sMin, sMax, n, rng):
    """create_source_points.py's sampler, with a given generator."""
    q = ls.rescale_habitat(hab.copy(), sMin, sMax)
    keep = np.argwhere(q - rng.random(q.shape) > 0)
    pick = np.sort(rng.choice(len(keep), n, replace=False))
    return keep[pick, 0], keep[pick, 1]


def test_weights_none_unchanged():
    """No weights and weights of 1 give identical kernels and corridors,
    for both kernel paths (private buffers and tiles)."""
    r, _ = landscape()
    rng = np.random.default_rng(1)
    vr, vc = np.nonzero(r >= 1)
    pick = np.unique(rng.choice(len(vr), 50, replace=False))
    rows, cols = vr[pick], vc[pick]
    ones = np.ones(len(rows))
    for tForm in ('linear', 'gaussian'):
        for cap in (None, 7):
            a = gd.crk_windowed(r, rows, cols, 10.0, 150.0, tForm, cap=cap, verbose=False)
            b = gd.crk_windowed(r, rows, cols, 10.0, 150.0, tForm, cap=cap, verbose=False,
                                weights=ones)
            assert np.array_equal(a, b)
    pairs = gd.lcc_pairs_window(r, rows, cols, 10.0, 200.0, verbose=False)
    for cap in (None, 6):
        a = gd.lcc_grid(r, rows, cols, pairs, 10.0, 200.0, 20, cap=cap, verbose=False)
        b = gd.lcc_grid(r, rows, cols, pairs, 10.0, 200.0, 20, cap=cap, verbose=False,
                        weights=ones)
        assert a.dtype == np.int64 and b.dtype == np.float32
        assert np.array_equal(a, b)


def test_weights_scale_each_source():
    """Weighted kernels equal the weighted sum of single-source kernels,
    and weighted corridors the weighted sum of single-pair corridors."""
    r, _ = landscape()
    rng = np.random.default_rng(2)
    vr, vc = np.nonzero(r >= 1)
    pick = np.unique(rng.choice(len(vr), 12, replace=False))
    rows, cols = vr[pick], vc[pick]
    w = rng.uniform(0.1, 1, len(rows))
    got = gd.crk_windowed(r, rows, cols, 10.0, 150.0, 'linear', verbose=False, weights=w)
    ref = sum(w[i] * gd.crk_windowed(r, rows[i:i + 1], cols[i:i + 1], 10.0, 150.0,
                                     'linear', verbose=False) for i in range(len(rows)))
    assert np.allclose(got, ref, rtol=1e-12, atol=0)
    pairs = gd.lcc_pairs_window(r, rows, cols, 10.0, 250.0, verbose=False)
    got = gd.lcc_grid(r, rows, cols, pairs, 10.0, 250.0, 30, cap=4, verbose=False, weights=w)
    ref = np.zeros(r.shape)
    for a, b in pairs:
        one = gd.lcc_grid(r, rows, cols, np.array([[a, b]]), 10.0, 250.0, 30, verbose=False)
        ref += w[a] * w[b] * one
    assert np.allclose(got, ref, rtol=1e-12, atol=0)


def test_lattice_builder():
    r, hab = landscape()
    w = ls.habitat_weights(ls.rescale_habitat(hab.copy(), 0, 100), r)
    # Spacing 1 is every habitat cell
    rows, cols, ws = ls.lattice(w, 1, 0, 0)
    assert len(rows) == np.count_nonzero(w > 0)
    assert np.array_equal(ws, w[rows, cols])
    rows, cols, ws = ls.lattice(w, 4)
    assert np.all(rows % 4 == 2) and np.all(cols % 4 == 2) and np.all(ws > 0)
    # Nodata on the resistance grid gets weight 0
    assert np.all(w[r == -9999] == 0)
    # Resistance input is inverted
    q = ls.rescale_habitat(np.array([0., 50., 100., -9999.], dtype='float32'), 0, 100, 'No')
    assert np.allclose(q[:3], [1, 0.5, 0]) and np.isnan(q[3])


def test_typical_resistance_and_spacing():
    res = np.array([[1, 2], [3, 50]], dtype='float32')
    w = np.array([[0.1, 0.5], [0.3, 0.1]])
    # Cumulative weight by resistance: 0.1, 0.6, ... reaches half (0.5) at 2
    assert ls.typical_resistance(res, w) == 2
    s, suggested = ls.parse_spacing('auto', 500, 10, 0.3)
    assert s == suggested == 15
    assert ls.parse_spacing('7', 500, 10, 0.3) == (7, 15)
    # Measured reach on uniform resistance 1: a disc of radius dThreshold
    r = np.ones((81, 81), dtype='float32')
    w = np.zeros(r.shape)
    w[40, 40] = 1
    reach = ls.measured_reach(r, w, 1.0, 30.0)
    assert 28 < reach < 31, reach
    # Higher resistance shrinks it in proportion
    assert abs(ls.measured_reach(4 * r, w, 1.0, 120.0) - reach) < 1e-9
    # Coasts and the raster edge do not shorten it: a cell on the corner of
    # the map, and one on a coast with sea (nodata) on one side
    w2 = np.zeros(r.shape)
    w2[0, 0] = 1
    assert 28 < ls.measured_reach(r, w2, 1.0, 30.0) < 31
    sea = r.copy()
    sea[:, 41:] = -9999
    assert abs(ls.measured_reach(sea, w, 1.0, 30.0) - reach) < 1.5


def test_typical_resistance_strips():
    rng = np.random.default_rng(1)
    res = rng.integers(1, 20, (40, 30)).astype('float32')
    res[5:9, 3:7] = -9999
    w = rng.uniform(0, 1, res.shape) * (rng.uniform(size=res.shape) > 0.3)
    w[res == -9999] = 0
    want = ls.typical_resistance(res, w)
    # Strips of 3 rows (90 cells) give the same value as the whole raster
    got = ls.typical_resistance_strips(lambda a, b: res[a:b], lambda a, b: w[a:b], res.shape,
                                       cells=90)
    assert got == want


def test_change_measure():
    rng = np.random.default_rng(3)
    a = rng.uniform(1, 2, (30, 30))
    inside = ls._interior(a.shape, 3)
    assert ls.change(a, 2 * a, inside) == 0
    assert abs(ls.change(a * 1.1 * (np.arange(30) < 15)[None, :] + a * (np.arange(30) >= 15)[None, :],
                         a, inside) - 0.05) < 0.03
    # The strip version (desktop and HPC) gives the same value, also when
    # strips split the raster
    b = a * rng.uniform(0.8, 1.2, a.shape)
    want = ls.change(b, a, inside)
    get = lambda x: (lambda r0, r1: x[r0:r1])
    assert ls.change_strips(get(b), get(a), a.shape, 3) == want
    old = ls.strip_rows
    try:
        ls.strip_rows = lambda shape, cells=2**24: old(shape, 60)
        assert abs(ls.change_strips(get(b), get(a), a.shape, 3) - want) < 1e-12
    finally:
        ls.strip_rows = old


def test_lcc_lattice_memory_budget():
    """Lattice lcc stops before its first run if the raster-sized arrays
    alone exceed the memory budget, and says what they need."""
    r, hab = landscape(shape=(30, 35))
    w = ls.habitat_weights(ls.rescale_habitat(hab.copy(), 0, 100), r)
    assert w.dtype == np.float32
    need = (w.nbytes + 8 * r.size + r.nbytes + 8 * (r.size + 1)) / 2**30
    try:
        ls.lcc_lattice(r, w, 10.0, 300.0, 200, 25, 2, maxShifts=4, seed=1, verbose=False,
                       memGB=0.9 * need)
        assert False, 'no MemoryError'
    except MemoryError as e:
        assert 'lcc_hpc.py' in str(e) and 'bytes per cell' in str(e), str(e)


def test_crk_lattice_matches_random_points():
    """Kernels: mean of random-point runs vs lattice x N / W (ratio of totals
    within about 1%, and close cell by cell)."""
    r, hab = landscape(shape=(30, 35))
    w = ls.habitat_weights(ls.rescale_habitat(hab.copy(), 0, 100), r)
    N, runs = 25, 2000
    rng = np.random.default_rng(4)
    mean = np.zeros(r.shape)
    for _ in range(runs):
        rows, cols = sample_points(hab, 0, 100, N, rng)
        ok = r[rows, cols] != -9999
        mean += gd.crk_windowed(r, rows[ok], cols[ok], 10.0, 300.0, 'linear', verbose=False)
    mean /= runs
    lat = ls.crk_lattice(r, w, 10.0, 300.0, 'linear', N, 1, verbose=False)
    ratio = lat.sum() / mean.sum()
    assert abs(ratio - 1) < 0.01, ratio
    sel = mean > 0.01 * mean.mean()
    err = np.median(np.abs(lat[sel] / mean[sel] - 1))
    assert err < 0.04, err


def test_lcc_lattice_matches_random_points():
    """Corridors: mean of random-point runs vs lattice x N (N - 1) / W^2."""
    r, hab = landscape(shape=(30, 35))
    w = ls.habitat_weights(ls.rescale_habitat(hab.copy(), 0, 100), r)
    N, runs, dThr, tol = 25, 2000, 300.0, 200
    rng = np.random.default_rng(6)
    mean = np.zeros(r.shape)
    for _ in range(runs):
        rows, cols = sample_points(hab, 0, 100, N, rng)
        ok = r[rows, cols] != -9999
        rows, cols = rows[ok], cols[ok]
        pairs = gd.lcc_pairs_window(r, rows, cols, 10.0, dThr, verbose=False)
        if len(pairs):
            mean += gd.lcc_grid(r, rows, cols, pairs, 10.0, dThr, tol, verbose=False)
    mean /= runs
    lat, k, _ = ls.lcc_lattice(r, w, 10.0, dThr, tol, N, 1, maxShifts=1, verbose=False)
    assert k == 1
    ratio = lat.sum() / mean.sum()
    assert abs(ratio - 1) < 0.02, ratio
    sel = mean > 0.01 * mean.mean()
    err = np.median(np.abs(lat[sel] / mean[sel] - 1))
    assert err < 0.08, err


def test_lcc_shifted_runs_converge():
    """Shifted coarse lattices approach the every-cell lattice, and the
    stopping rule reports how many runs it took."""
    r, hab = landscape(shape=(30, 35))
    w = ls.habitat_weights(ls.rescale_habitat(hab.copy(), 0, 100), r)
    N, dThr, tol = 25, 300.0, 200
    fine, _, _ = ls.lcc_lattice(r, w, 10.0, dThr, tol, N, 1, maxShifts=1, verbose=False)
    one, _, _ = ls.lcc_lattice(r, w, 10.0, dThr, tol, N, 2, maxShifts=1, verbose=False)
    avg, k, delta = ls.lcc_lattice(r, w, 10.0, dThr, tol, N, 2, maxShifts=16, seed=1,
                                   targetError=0.0, verbose=False)
    assert k == 16 and np.isfinite(delta)
    # A loose target stops early
    _, kStop, dStop = ls.lcc_lattice(r, w, 10.0, dThr, tol, N, 2, maxShifts=16, seed=1,
                                     targetError=0.5, verbose=False)
    assert kStop < 16 and dStop < 0.5
    sel = fine > 0.01 * fine.mean()

    def err(x):
        return np.median(np.abs(x[sel] * fine.sum() / x.sum() / fine[sel] - 1))
    assert err(avg) < 0.5 * err(one), (err(avg), err(one))
    # Two-origin pairing is unbiased: the total matches the every-cell lattice
    assert abs(avg.sum() / fine.sum() - 1) < 0.02, avg.sum() / fine.sum()
    # Same seed, same result
    again, _, _ = ls.lcc_lattice(r, w, 10.0, dThr, tol, N, 2, maxShifts=16, seed=1,
                                 targetError=0.0, verbose=False)
    assert np.array_equal(avg, again)


def test_lcc_time_limit_and_checkpoint():
    """The checkpoint gets the running mean at each check, and a time
    limit stops at the first check whose next doubling would pass it."""
    r, hab = landscape(shape=(30, 35))
    w = ls.habitat_weights(ls.rescale_habitat(hab.copy(), 0, 100), r)
    N, dThr, tol = 25, 300.0, 200
    saved = []

    def ck(mean, k, change):
        saved.append((k, change, mean.copy()))
    avg, k, delta = ls.lcc_lattice(r, w, 10.0, dThr, tol, N, 2, maxShifts=8, seed=1,
                                   targetError=0.0, verbose=False, checkpoint=ck)
    assert k == 8 and [s[0] for s in saved] == [2, 4, 8]
    assert saved[-1][1] == delta and np.array_equal(saved[-1][2], avg)
    # Same runs, so the checkpoint at 2 is the mean a 2-run limit gives
    two, k2, _ = ls.lcc_lattice(r, w, 10.0, dThr, tol, N, 2, maxShifts=2, seed=1,
                                targetError=0.0, verbose=False)
    assert k2 == 2 and np.array_equal(saved[0][2], two)
    # A limit of about a microsecond stops at the first check
    saved.clear()
    lim, kl, _ = ls.lcc_lattice(r, w, 10.0, dThr, tol, N, 2, maxShifts=8, seed=1,
                                targetError=0.0, verbose=False, maxHours=1e-9, checkpoint=ck)
    assert kl == 2 and np.array_equal(lim, two) and [s[0] for s in saved] == [2]
    # A generous limit changes nothing
    big, kb, _ = ls.lcc_lattice(r, w, 10.0, dThr, tol, N, 2, maxShifts=8, seed=1,
                                targetError=0.0, verbose=False, maxHours=100)
    assert kb == 8 and np.array_equal(big, avg)


def test_lcc_lattice_no_habitat():
    """A raster with no habitat gives zero corridors, not a division error."""
    r, hab = landscape(shape=(30, 35))
    w = np.zeros(r.shape, dtype=np.float32)
    for s, shifts in ((2, 4), (2, 1)):
        avg, k, _ = ls.lcc_lattice(r, w, 10.0, 300.0, 200, 25, s, maxShifts=shifts, seed=1,
                                   targetError=0.0, verbose=False)
        assert not avg.any()


if __name__ == '__main__':
    failed = 0
    for name, fn in list(globals().items()):
        if name.startswith('test_') and callable(fn):
            try:
                fn()
                print('PASS', name)
            except Exception as e:
                failed += 1
                print('FAIL', name, '\n   ', repr(e)[:2000])
    sys.exit(1 if failed else 0)
