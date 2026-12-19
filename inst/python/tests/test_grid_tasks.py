# -*- coding: utf-8 -*-
"""
Check the HPC task split (grid_tasks.py, crk_hpc.py): windowed reads give
the values crk.py reads, plans cover every source within the memory
limit, and plan/run/merge gives the surface crk.py writes.

Run with pytest, or directly:
    python inst/python/tests/test_grid_tasks.py
"""
import os
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PYDIR = os.path.dirname(HERE)
sys.path.insert(0, PYDIR)
sys.path.insert(0, HERE)

import cola_functions as cf
import grid_dijkstra as gd
import grid_tasks as gt
import crk_hpc
from test_grid_dijkstra import low_raster, pick_cells, run_script, read_tif

RTOL = 1e-12


def write_tif(path, a, cSize=30.0, nodata=-9999):
    import rasterio as rio
    from rasterio.transform import from_origin
    profile = dict(driver='GTiff', height=a.shape[0], width=a.shape[1], count=1,
                   dtype=str(a.dtype), crs='EPSG:32650', nodata=nodata,
                   transform=from_origin(500000, 600000, cSize, cSize))
    with rio.open(path, 'w', **profile) as dst:
        dst.write(a, 1)


def write_points(path, rows, cols, cSize=30.0):
    import pandas as pd
    pd.DataFrame({'x': 500000 + (np.asarray(cols) + 0.5) * cSize,
                  'y': 600000 - (np.asarray(rows) + 0.5) * cSize}).to_csv(path, index=False)


def crk_read(rg):
    """The grid and profile exactly as crk.py reads them."""
    r, profile = cf.read2flt32array('None', rg)
    r, profile = cf.checkNoData(r, profile)
    return cf.checkRasterVals(r, profile)


def odd_raster(seed, dtype, nodata, shape=(37, 41)):
    """Values crk.py's preprocessing changes: zeros, values in (0, 1),
    nan and the nodata value."""
    rng = np.random.default_rng(seed)
    a = rng.uniform(0, 20, size=shape)
    a[rng.random(shape) < 0.1] = 0
    a[rng.random(shape) < 0.1] = 0.5
    if dtype == 'uint8':
        a = np.round(a)
    if nodata is not None:
        a[rng.random(shape) < 0.1] = nodata
    if np.issubdtype(np.dtype(dtype), np.floating):
        a[rng.random(shape) < 0.05] = np.nan
    return a.astype(dtype)


def test_window_reads_match_crk_preprocessing():
    old = gt.STRIP_BYTES
    try:
        with tempfile.TemporaryDirectory() as tmp:
            for i, (dtype, nodata) in enumerate([('float32', -9999), ('float32', None),
                                                 ('float32', np.nan), ('float64', -1.0),
                                                 ('uint8', 255), ('uint8', None)]):
                rg = os.path.join(tmp, f'r{i}.tif')
                write_tif(rg, odd_raster(i, dtype, nodata), nodata=nodata)
                r, profile = crk_read(rg)
                prof, srcNodata = gt.raster_info(rg)
                assert prof == profile, (dtype, nodata)
                rng = np.random.default_rng(i)
                for _ in range(20):
                    r0, r1 = np.sort(rng.integers(0, r.shape[0] + 1, 2))
                    c0, c1 = np.sort(rng.integers(0, r.shape[1] + 1, 2))
                    w = gt.read_window(rg, srcNodata, r0, r1, c0, c1)
                    np.testing.assert_array_equal(w, r[r0:r1, c0:c1], err_msg=str((dtype, nodata)))
                # Sources: off the grid, on nodata and duplicated points
                # are dropped as crk.py drops them; read in many strips
                gt.STRIP_BYTES = 4 * r.shape[1] * 3
                rows = np.concatenate([rng.integers(-3, r.shape[0] + 3, 60), [5, 5]])
                cols = np.concatenate([rng.integers(-3, r.shape[1] + 3, 60), [7, 7]])
                xy = np.column_stack([500000 + (cols + 0.5) * 30.0, 600000 - (rows + 0.5) * 30.0])
                sr, sc = gt.source_cells(rg, srcNodata, xy)
                ok = (rows >= 0) & (rows < r.shape[0]) & (cols >= 0) & (cols < r.shape[1])
                ci = np.column_stack([rows[ok], cols[ok]])
                ci = np.unique(ci[r[ci[:, 0], ci[:, 1]] != -9999], axis=0)
                np.testing.assert_array_equal(np.column_stack([sr, sc]), ci)
                gt.STRIP_BYTES = old
    finally:
        gt.STRIP_BYTES = old


def test_plan_crk_blocks():
    r = low_raster(11)
    rows, cols = pick_cells(r, 60, 3)
    for margin in (4, 15, 200, -1):
        if margin < 0:
            srcW = r.size
        else:
            srcW = min(r.shape[0], 2 * margin + 1) * min(r.shape[1], 2 * margin + 1)
        for nTasks in (1, 4, 7, 100):
            for avail in (gt.window_need(r.size, srcW), gt.window_need(4 * srcW, srcW),
                          gt.window_need(srcW, srcW)):
                try:
                    blocks, wins, sW = gt.plan_crk_blocks(rows, cols, margin, r.shape, nTasks, avail)
                except MemoryError:
                    # Only when a single source's window is too big
                    assert margin >= 0 and avail < gt.window_need(
                        max(np.prod(np.diff(gd._block_window(rows, cols, [i], margin, r.shape))[[0, 2]])
                            for i in range(len(rows))), srcW)
                    continue
                assert sW == srcW
                allIdx = np.sort(np.concatenate(blocks))
                np.testing.assert_array_equal(allIdx, np.arange(len(rows)))
                assert len(blocks) >= min(nTasks, len(rows))
                for b, w in zip(blocks, wins):
                    assert gt.window_need((w[1] - w[0]) * (w[3] - w[2]), srcW) <= avail
                    # The window holds every source's search window
                    for i in b:
                        sw = gd._block_window(rows, cols, [i], margin, r.shape)
                        assert w[0] <= sw[0] and sw[1] <= w[1] and w[2] <= sw[2] and sw[3] <= w[3]
                tasks = gt.assign_tasks([len(b) for b in blocks], nTasks)
                assert len(tasks) == min(nTasks, len(blocks))
                np.testing.assert_array_equal(np.sort(np.concatenate(tasks)), np.arange(len(blocks)))
                loads = [sum(len(blocks[b]) for b in t) for t in tasks]
                assert max(loads) - min(loads) <= max(len(b) for b in blocks)


def ones_raster(seed):
    """low_raster with a large resistance-1 area, where kernels reach the
    full search radius in straight lines, so windows are tight."""
    r = low_raster(seed)
    sub = r[15:105, 20:130]
    sub[sub != -9999] = 1
    return r


def plan_args(tmp, xyf, rg, dist, tForm, tkv, nTasks, taskMem):
    return ['plan', '--points', xyf, '--resistance', rg, '--workdir', os.path.join(tmp, 'wd'),
            '--dist', dist, '--shape', tForm, '--tkv', tkv, '--kvol', 3, '--tasks', nTasks,
            '--task-mem', taskMem, '--threads', 2]


def test_crk_tasks_match_windowed():
    """plan/run/merge in process: the merged float64 surface matches
    crk_windowed() on the whole raster, for blocks split by tasks and by
    the memory limit, with an in-memory and an on-disk sum."""
    import json
    old = gt.STRIP_BYTES
    try:
        for seed in (11, 13):
            r = low_raster(seed) if seed == 11 else ones_raster(seed)
            rows, cols = pick_cells(r, 40, seed)
            for dCells in (5, 20, 1e6):
                for tForm in gd.KERNEL_SHAPES:
                    tkv = 'yes' if tForm == 'gaussian' else 'no'
                    dist = dCells * 30.0 if tForm != 'inversesquare' else (dCells * 30.0)**2
                    ref = gd.crk_windowed(r, rows, cols, 30.0, dist, tForm, tkv=tkv, kvol=3,
                                          nThreads=2, verbose=False)
                    margin = gd._margin(gd._kernel_params(tForm, dist, tkv, 3)[3], 30.0)
                    srcW = r.size if margin < 0 else (min(r.shape[0], 2 * margin + 1) *
                                                      min(r.shape[1], 2 * margin + 1))
                    for nTasks, extra in ((1, r.size), (5, r.size), (3, 2 * srcW)):
                        taskMem = gt.OVERHEAD_GB + gt.window_need(extra, srcW) / 2**30
                        with tempfile.TemporaryDirectory() as tmp:
                            rg, xyf = os.path.join(tmp, 'r.tif'), os.path.join(tmp, 'p.csv')
                            write_tif(rg, r)
                            write_points(xyf, rows, cols)
                            gt.STRIP_BYTES = 4 * r.shape[1] * 7
                            wd = os.path.join(tmp, 'wd')
                            crk_hpc.main([str(a) for a in plan_args(tmp, xyf, rg, dist, tForm,
                                                                    tkv, nTasks, taskMem)])
                            p = gt.read_plan(wd, 'crk')
                            for t in range(len(p['tasks'])):
                                crk_hpc.main(['run', wd, '--task', str(t), '--threads', '2'])
                            for memGB in (8, 1e-6):
                                tot = gt.sum_parts(wd, p['shape'], len(p['blocks']),
                                                   memGB=memGB, verbose=False)
                                key = (seed, dCells, tForm, nTasks, extra, memGB, len(p['blocks']))
                                np.testing.assert_array_equal(tot > 0, ref > 0, err_msg=str(key))
                                np.testing.assert_allclose(tot, ref, rtol=RTOL, atol=0,
                                                           err_msg=str(key))
                                del tot
                            gt.STRIP_BYTES = old
    finally:
        gt.STRIP_BYTES = old


def test_crk_hpc_script_matches_crk():
    """End to end: the merged GeoTIFF and quantiles match crk.py's; merge
    names the tasks still to run; rerunning a task skips finished blocks."""
    import subprocess
    import pandas as pd
    import rasterio as rio
    r = low_raster(12)
    rows, cols = pick_cells(r, 30, 5)
    # Extra points: off the grid, on nodata, and a duplicate
    nd = np.argwhere(r == -9999)[0]
    rows = np.concatenate([rows, [-2, nd[0], rows[0]]])
    cols = np.concatenate([cols, [3, nd[1], cols[0]]])
    with tempfile.TemporaryDirectory() as tmp:
        rg, xyf = os.path.join(tmp, 'r.tif'), os.path.join(tmp, 'p.csv')
        write_tif(rg, r)
        write_points(xyf, rows, cols)
        ref = os.path.join(tmp, 'ref.tif')
        run_script('crk.py', [xyf, rg, ref, 600, 'linear', 'no', 1, 2, 'None', 'grid'])
        m = gd._margin(gd._kernel_params('linear', 600, 'no', 1)[3], 30.0)
        srcW = (2 * m + 1)**2
        taskMem = gt.OVERHEAD_GB + gt.window_need(3 * srcW, srcW) / 2**30
        run_script('crk_hpc.py', plan_args(tmp, xyf, rg, 600, 'linear', 'no', 4, taskMem))
        wd = os.path.join(tmp, 'wd')
        p = gt.read_plan(wd, 'crk')
        assert len(p['blocks']) > 4
        assert os.path.exists(os.path.join(wd, 'submit_slurm.sh'))
        for t in range(1, len(p['tasks'])):
            run_script('crk_hpc.py', ['run', wd, '--task', t])
        out = os.path.join(tmp, 'hpc.tif')
        res = subprocess.run([sys.executable, os.path.join(PYDIR, 'crk_hpc.py'), 'merge', wd,
                              '--out', out], capture_output=True, text=True, cwd=PYDIR)
        assert res.returncode != 0 and 'rerun task(s) 0.' in res.stderr, res.stderr[-1000:]
        env = dict(os.environ, SLURM_ARRAY_TASK_ID='0')
        for _ in range(2):
            res = subprocess.run([sys.executable, os.path.join(PYDIR, 'crk_hpc.py'), 'run', wd],
                                 capture_output=True, text=True, cwd=PYDIR, env=env)
            assert res.returncode == 0, res.stderr[-1000:]
        assert ', 0 to do' in res.stdout
        run_script('crk_hpc.py', ['merge', wd, '--out', out])
        a, b = read_tif(ref), read_tif(out)
        assert a.max() > 0
        np.testing.assert_allclose(b, a, rtol=1e-6, atol=0)
        with rio.open(ref) as s1, rio.open(out) as s2:
            assert s1.profile == s2.profile
        qa = pd.read_csv(ref.replace('.tif', '_quantiles.csv'))
        qb = pd.read_csv(out.replace('.tif', '_quantiles.csv'))
        np.testing.assert_allclose(qb.value, qa.value, rtol=1e-6)


import lcc_hpc


def test_target_distances_on_block_window():
    """Searches from some sources, run on a block window read from disk,
    give the same distances as the full-raster source matrix."""
    for r, cSize in ((low_raster(11), 10.0), (ones_raster(13), 10.0)):
        rows, cols = pick_cells(r, 50, 2)
        for dCells in (6, 20):
            maxDist = dCells * cSize * 1.5
            M = gd.cost_distance_matrix_window(r, rows, cols, cSize, maxDist=maxDist)
            margin = gd._margin(maxDist, cSize)
            for b in gd.kd_blocks(rows, cols, np.arange(len(rows)), 7):
                r0, r1, c0, c1 = gd._block_window(rows, cols, b, margin, r.shape)
                tgt = np.flatnonzero((rows >= r0) & (rows < r1) & (cols >= c0) & (cols < c1))
                D = gd.target_distances_window(r[r0:r1, c0:c1], rows[b] - r0, cols[b] - c0,
                                               rows[tgt] - r0, cols[tgt] - c0, cSize, maxDist, 3)
                np.testing.assert_array_equal(D, M[np.ix_(b, tgt)])
                # Targets outside the block window are out of reach
                out = np.setdiff1d(np.arange(len(rows)), tgt)
                assert np.isinf(M[np.ix_(b, out)]).all()


def lcc_plan_args(tmp, xyf, rg, dist, radius, tol, nTasks, taskMem, threads=2):
    return ['plan', '--points', xyf, '--resistance', rg, '--workdir', os.path.join(tmp, 'wd'),
            '--out', os.path.join(tmp, 'hpc.tif'), '--dist', dist, '--radius', radius,
            '--tolerance', tol, '--tasks', nTasks, '--task-mem', taskMem, '--threads', threads]


def tight_lcc_mem(rows, cols, pairs, shape, cSize, dThr, tol, threads=2):
    """A task memory limit 1.5 times what single-source blocks need in
    either step, so blocks are split by memory."""
    m1 = gd._margin(dThr if dThr > 0 else np.inf, cSize)
    srcW = gt.source_window(m1, shape)
    one = [gt.pair_need(rows, cols, [i], gd._block_window(rows, cols, [i], m1, shape), srcW,
                        threads) for i in range(len(rows))]
    m2 = gd._margin(gd.lcc_radius(dThr, tol), cSize)
    pl = gt.plan_corridor_blocks(rows, cols, pairs, m2, shape, len(rows), np.inf)
    return gt.OVERHEAD_GB + 1.5 * max(max(one), pl['need']) / 2**30


def run_lcc_tasks(wd):
    import json
    with open(os.path.join(wd, 'plan.json')) as fh:
        n = json.load(fh)['n_tasks']
    for t in range(n):
        lcc_hpc.main(['pairs', wd, '--task', str(t)])
    lcc_hpc.main(['plan-corridors', wd])
    for t in range(n):
        lcc_hpc.main(['run', wd, '--task', str(t)])


def test_lcc_tasks_match_lcc_grid():
    """The pair and corridor tasks give exactly lcc.py's pairs and
    lcc_grid()'s corridor counts, for blocks split by task count and by
    memory (so that pairs cross blocks), with and without a threshold."""
    old = gt.STRIP_BYTES
    nCross = 0
    cases = []
    for r in (low_raster(11), ones_raster(13)):
        rows, cols = pick_cells(r, 40, 7)
        cases.append((r, rows, cols, (160.0, 500.0, 0)))
    # Points in a line on resistance 1, exactly the threshold apart: pairs
    # and corridors reach the window edges, where blocks meet
    r = np.ones((30, 200), dtype='float32')
    cols = np.arange(4, 200, 16)
    cases.append((r, np.full(len(cols), 15), cols, (160.0,)))
    cSize = 10.0
    try:
        for r, rows, cols, dThrs in cases:
            for dThr in dThrs:
                for tol in (0, int(3 * cSize)):
                    M = gd.cost_distance_matrix_window(r, rows, cols, cSize,
                                                       maxDist=dThr if dThr > 0 else np.inf)
                    pairs = gd.lcc_pairs(M, dThr)
                    if len(pairs) == 0:
                        continue
                    ref = gd.lcc_grid(r, rows, cols, pairs, cSize, dThr, tol, nThreads=2,
                                      verbose=False)
                    tight = tight_lcc_mem(rows, cols, pairs, r.shape, cSize, dThr, tol)
                    for nTasks, taskMem in ((1, 8), (5, 8), (3, tight)):
                        with tempfile.TemporaryDirectory() as tmp:
                            rg, xyf = os.path.join(tmp, 'r.tif'), os.path.join(tmp, 'p.csv')
                            write_tif(rg, r, cSize)
                            write_points(xyf, rows, cols, cSize)
                            gt.STRIP_BYTES = 4 * r.shape[1] * 7
                            wd = os.path.join(tmp, 'wd')
                            lcc_hpc.main([str(a) for a in lcc_plan_args(
                                tmp, xyf, rg, dThr, 0, tol, nTasks, taskMem)])
                            run_lcc_tasks(wd)
                            key = (cSize, dThr, tol, nTasks, taskMem)
                            np.testing.assert_array_equal(
                                np.load(lcc_hpc._pairs_path(wd, 0)), pairs, err_msg=str(key))
                            c = gt.read_plan(wd, 'lcc', lcc_hpc.CORRIDORS)
                            if taskMem != 8:
                                assert len(c['blocks']) > 1
                            blockOf = np.full(len(rows), -1)
                            for k, b in enumerate(c['blocks']):
                                blockOf[b] = k
                            nCross += int(gd.owned_pairs(blockOf, pairs)[3].sum())
                            for memGB in (8, 1e-6):
                                got = gt.sum_parts(wd, r.shape, len(c['blocks']), memGB=memGB,
                                                   verbose=False, kind='corridors',
                                                   dtype=np.int64)
                                np.testing.assert_array_equal(got, ref, err_msg=str(key))
                                del got
                            gt.STRIP_BYTES = old
        assert nCross > 0
    finally:
        gt.STRIP_BYTES = old


def test_smoothing_in_strips():
    """lcc.py's smoothing in row strips (when the raster does not fit the
    memory budget) matches smoothing the whole raster, up to float32
    rounding."""
    from scipy.signal import convolve
    old = gt.STRIP_BYTES
    try:
        rng = np.random.default_rng(4)
        counts = rng.integers(0, 30, size=(83, 61)) * (rng.random((83, 61)) < 0.3)
        for gRad in (0, 1, 2, 5):
            full = (counts.astype('float32') if gRad == 0 else
                    convolve(counts.astype('float32'), gt.gauss_kern(gRad)[0], mode='same'))
            np.testing.assert_array_equal(gt.smoothed(counts, gRad, 8)(0, 83), full)
            for rowsPer in (1, 4, 9):
                gt.STRIP_BYTES = 12 * 61 * rowsPer
                f = gt.smoothed(counts, gRad, 1e-9)
                got = np.concatenate([f(r0, r1) for r0, r1 in gt._strips(83, 61, 12)])
                # lcc.py's whole-raster convolve may use FFTs, with
                # float32-level rounding (even small negatives for 0);
                # small strips are convolved directly
                np.testing.assert_allclose(got, full, rtol=0, atol=1e-6 * full.max())
                gt.STRIP_BYTES = old
    finally:
        gt.STRIP_BYTES = old


def test_lcc_hpc_script_matches_lcc():
    """End to end: the merged, smoothed GeoTIFF equals lcc.py's; later
    steps name the tasks still to run; reruns skip finished blocks."""
    import subprocess
    import rasterio as rio
    r = ones_raster(13)
    rows, cols = pick_cells(r, 30, 5)
    # Extra points: off the grid, on nodata, and a duplicate
    nd = np.argwhere(r == -9999)[0]
    rows = np.concatenate([rows, [-2, nd[0], rows[0]]])
    cols = np.concatenate([cols, [3, nd[1], cols[0]]])
    script = os.path.join(PYDIR, 'lcc_hpc.py')

    def call(args, env=None):
        return subprocess.run([sys.executable, script] + [str(x) for x in args],
                              capture_output=True, text=True, cwd=PYDIR, env=env)
    with tempfile.TemporaryDirectory() as tmp:
        rg, xyf = os.path.join(tmp, 'r.tif'), os.path.join(tmp, 'p.csv')
        write_tif(rg, r)
        write_points(xyf, rows, cols)
        ref = os.path.join(tmp, 'ref.tif')
        run_script('lcc.py', [xyf, rg, ref, 900, 2, 60, 2, 'None', 'grid'])
        ok = (rows >= 0) & (cols >= 0)
        sr, sc = np.unique(np.column_stack([rows[ok], cols[ok]]), axis=0).T
        keep = r[sr, sc] != -9999
        sr, sc = sr[keep], sc[keep]
        M = gd.cost_distance_matrix_window(r, sr, sc, 30.0, maxDist=900)
        taskMem = tight_lcc_mem(sr, sc, gd.lcc_pairs(M, 900), r.shape, 30.0, 900, 60)
        run_script('lcc_hpc.py', lcc_plan_args(tmp, xyf, rg, 900, 2, 60, 4, taskMem))
        wd = os.path.join(tmp, 'wd')
        assert os.path.exists(os.path.join(wd, 'submit_slurm.sh'))
        for t in range(1, 4):
            run_script('lcc_hpc.py', ['pairs', wd, '--task', t])
        res = call(['plan-corridors', wd])
        assert res.returncode != 0 and 'rerun task(s) 0.' in res.stderr, res.stderr[-1000:]
        res = call(['pairs', wd], env=dict(os.environ, SLURM_ARRAY_TASK_ID='0'))
        assert res.returncode == 0, res.stderr[-1000:]
        run_script('lcc_hpc.py', ['plan-corridors', wd])
        c = gt.read_plan(wd, 'lcc', lcc_hpc.CORRIDORS)
        assert len(c['blocks']) > 4
        busy = [t for t in range(4) if c['tasks'][t]]
        for t in busy[1:]:
            run_script('lcc_hpc.py', ['run', wd, '--task', t])
        res = call(['merge', wd])
        assert res.returncode != 0 and f'rerun task(s) {busy[0]}.' in res.stderr, \
            res.stderr[-1000:]
        for _ in range(2):
            res = call(['run', wd, '--task', busy[0]])
            assert res.returncode == 0, res.stderr[-1000:]
        assert ', 0 to do' in res.stdout
        run_script('lcc_hpc.py', ['merge', wd])
        out = os.path.join(tmp, 'hpc.tif')
        a, b = read_tif(ref), read_tif(out)
        assert a.max() > 0
        np.testing.assert_array_equal(b, a)
        with rio.open(ref) as s1, rio.open(out) as s2:
            assert s1.profile == s2.profile


def habitat_raster(r, seed):
    """Suitability 0-100 on r's grid, with some no data cells."""
    rng = np.random.default_rng(seed)
    h = rng.uniform(0, 100, size=r.shape).astype('float32')
    h[rng.random(r.shape) < 0.05] = -9999
    return h


def hpc_pipeline(script, wd, steps):
    """Run every task of each step, then the steps without tasks."""
    import json
    for step in steps:
        if step in ('run', 'pairs'):
            with open(os.path.join(wd, 'plan.json')) as fh:
                p = json.load(fh)
            n = p.get('n_tasks', len(p['tasks']))
            for t in range(n):
                run_script(script, [step, wd, '--task', t])
        else:
            run_script(script, [step, wd] if isinstance(step, str) else [step[0], wd] + step[1:])


def test_crk_hpc_lattice_matches_crk():
    """Lattice mode: crk_hpc.py gives crk.py's lattice surface (same
    measured reach, spacing, weights and scale), split over blocks."""
    import subprocess
    r = low_raster(12)
    h = habitat_raster(r, 4)
    with tempfile.TemporaryDirectory() as tmp:
        rg, hab = os.path.join(tmp, 'r.tif'), os.path.join(tmp, 'h.tif')
        write_tif(rg, r)
        write_tif(hab, h)
        ref = os.path.join(tmp, 'ref.tif')
        res = subprocess.run([sys.executable, os.path.join(PYDIR, 'crk.py'), hab, rg, ref,
                              '600', 'linear', 'no', '1', '2', 'None', 'grid', '8', 'lattice',
                              '20', '100', 'Yes', '50', 'auto'],
                             capture_output=True, text=True, cwd=PYDIR)
        assert res.returncode == 0, res.stderr[-2000:]
        wd = os.path.join(tmp, 'wd')
        m = gd._margin(600, 30.0)
        taskMem = gt.OVERHEAD_GB + gt.window_need(3 * (2 * m + 1)**2, (2 * m + 1)**2) / 2**30
        plan = subprocess.run([sys.executable, os.path.join(PYDIR, 'crk_hpc.py'), 'plan',
                               '--habitat', hab, '--smin', '20', '--smax', '100', '--npoints',
                               '50', '--resistance', rg, '--workdir', wd, '--dist', '600',
                               '--tasks', '4', '--task-mem', str(taskMem), '--threads', '2'],
                              capture_output=True, text=True, cwd=PYDIR)
        assert plan.returncode == 0, plan.stderr[-2000:]
        spacing = [l for l in res.stdout.splitlines() if l.startswith('Suggested spacing')]
        assert spacing and spacing[0] in plan.stdout, (spacing, plan.stdout)
        assert len(gt.read_plan(wd, 'crk')['blocks']) > 1
        out = os.path.join(tmp, 'hpc.tif')
        hpc_pipeline('crk_hpc.py', wd, ['run', ['merge', '--out', out]])
        a, b = read_tif(ref), read_tif(out)
        assert a.max() > 0
        np.testing.assert_allclose(b, a, rtol=1e-5, atol=1e-6 * a.max())


def test_lcc_hpc_lattice_matches_lcc():
    """Lattice mode: lcc_hpc.py's averaged two-lattice runs (and a single
    lattice) give lcc.py's surface for the same seed and number of runs,
    and merge reports the change from half the runs to all."""
    import subprocess
    r = ones_raster(13)
    h = habitat_raster(r, 5)
    with tempfile.TemporaryDirectory() as tmp:
        rg, hab = os.path.join(tmp, 'r.tif'), os.path.join(tmp, 'h.tif')
        write_tif(rg, r)
        write_tif(hab, h)
        for runs, spacing in ((4, '4'), (1, '3')):
            ref = os.path.join(tmp, f'ref{runs}.tif')
            res = subprocess.run([sys.executable, os.path.join(PYDIR, 'lcc.py'), hab, rg, ref,
                                  '600', '2', '60', '2', 'None', 'grid', '8', 'lattice', '20',
                                  '100', 'Yes', '40', spacing, '0', str(runs), '3'],
                                 capture_output=True, text=True, cwd=PYDIR)
            assert res.returncode == 0, res.stderr[-2000:]
            wd = os.path.join(tmp, f'wd{runs}')
            out = os.path.join(tmp, f'hpc{runs}.tif')
            run_script('lcc_hpc.py', ['plan', '--habitat', hab, '--smin', 20, '--smax', 100,
                                      '--npoints', 40, '--spacing', spacing, '--runs', runs,
                                      '--seed', 3, '--resistance', rg, '--workdir', wd,
                                      '--out', out, '--dist', 600, '--radius', 2,
                                      '--tolerance', 60, '--tasks', 3, '--threads', 2])
            p = gt.read_plan(wd, 'lcc')
            assert len(p['runs']) == runs and len(p['blocks']) >= runs
            hpc_pipeline('lcc_hpc.py', wd, ['pairs', 'plan-corridors', 'run'])
            merged = subprocess.run([sys.executable, os.path.join(PYDIR, 'lcc_hpc.py'), 'merge',
                                     wd], capture_output=True, text=True, cwd=PYDIR)
            assert merged.returncode == 0, merged.stderr[-2000:]
            if runs > 1:
                # lcc.py's last change (2 to 4 runs) and the merge report agree
                d1 = [l for l in res.stdout.splitlines() if 'change from 2 to 4 runs' in l]
                d2 = [l for l in merged.stdout.splitlines() if 'Change from 2 to 4' in l]
                assert d1 and d2
                v1 = float(d1[0].split(':')[1].split('%')[0])
                v2 = float(d2[0].split(':')[1].split('%')[0])
                assert abs(v1 - v2) < 0.02, (d1, d2)
            a, b = read_tif(ref), read_tif(out)
            assert a.max() > 0
            np.testing.assert_allclose(b, a, rtol=1e-5, atol=1e-6 * a.max())


def test_lcc_hpc_merge_completed_runs():
    """merge --completed averages the lattice runs whose corridor blocks
    all finished; a plain merge refuses and points to it."""
    import subprocess
    r = ones_raster(13)
    h = habitat_raster(r, 5)
    with tempfile.TemporaryDirectory() as tmp:
        rg, hab = os.path.join(tmp, 'r.tif'), os.path.join(tmp, 'h.tif')
        write_tif(rg, r)
        write_tif(hab, h)
        wd, out = os.path.join(tmp, 'wd'), os.path.join(tmp, 'out.tif')
        run_script('lcc_hpc.py', ['plan', '--habitat', hab, '--smin', 20, '--smax', 100,
                                  '--npoints', 40, '--spacing', 4, '--runs', 4, '--seed', 3,
                                  '--resistance', rg, '--workdir', wd, '--out', out,
                                  '--dist', 600, '--tolerance', 60, '--tasks', 3,
                                  '--threads', 2])
        hpc_pipeline('lcc_hpc.py', wd, ['pairs', 'plan-corridors', 'run'])
        p = gt.read_plan(wd, 'lcc')
        c = gt.read_plan(wd, 'lcc', lcc_hpc.CORRIDORS)
        blockRun = np.array(c['block_run'])
        runSum = [gt.sum_parts(wd, p['shape'], len(c['blocks']), kind='corridors',
                               blocks=np.flatnonzero(blockRun == k).tolist(), verbose=False)
                  for k in range(4)]
        # Lose run 1's corridor blocks, as if its tasks hit a time limit
        gone = 1
        assert np.any(blockRun == gone)
        for b in np.flatnonzero(blockRun == gone):
            os.remove(gt.part_path(wd, int(b), 'corridors'))

        def merge(*extra):
            return subprocess.run([sys.executable, os.path.join(PYDIR, 'lcc_hpc.py'), 'merge',
                                   wd] + list(extra), capture_output=True, text=True, cwd=PYDIR)
        plain = merge()
        assert plain.returncode != 0 and '--completed' in plain.stderr, plain.stderr[-500:]
        done = merge('--completed')
        assert done.returncode == 0, done.stderr[-2000:]
        assert 'Merging the 3 of 4 lattice runs' in done.stdout, done.stdout
        assert 'Change from 1 to 3 lattice runs' in done.stdout, done.stdout
        want = (runSum[0] + runSum[2] + runSum[3]) / 3
        got = read_tif(out)
        assert want.max() > 0
        assert np.allclose(got, want.astype('float32'), rtol=1e-6, atol=1e-6)


if __name__ == '__main__':
    failed = 0
    for name, fn in list(globals().items()):
        if name.startswith('test_') and callable(fn):
            try:
                fn()
                print('PASS', name)
            except (Exception, SystemExit) as e:
                failed += 1
                import traceback
                print('FAIL', name, '\n   ', traceback.format_exc()[-3000:])
    sys.exit(1 if failed else 0)
