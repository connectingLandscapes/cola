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
                                tot = gt.sum_parts(wd, p, memGB=memGB, verbose=False)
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


if __name__ == '__main__':
    failed = 0
    for name, fn in list(globals().items()):
        if name.startswith('test_') and callable(fn):
            try:
                fn()
                print('PASS', name)
            except Exception as e:
                failed += 1
                import traceback
                print('FAIL', name, '\n   ', traceback.format_exc()[-3000:])
    sys.exit(1 if failed else 0)
