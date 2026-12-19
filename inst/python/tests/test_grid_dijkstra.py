# -*- coding: utf-8 -*-
"""
Check the grid Dijkstra backend (grid_dijkstra.py) against the
Networkit graph it replaces, on small synthetic rasters.

Run with pytest, or directly:
    python inst/python/tests/test_grid_dijkstra.py
"""
import os
import sys
import subprocess
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PYDIR = os.path.dirname(HERE)
sys.path.insert(0, PYDIR)

import networkit as nk
import cola_functions as cf
import grid_dijkstra as gd

# Relative tolerance. Distances are expected to be identical; kernel sums
# can differ in summation order only.
RTOL = 1e-12


def make_raster(seed, shape=(40, 50), integer=False, holes=True):
    """Random float32 resistance grid with nodata holes and a barrier wall."""
    rng = np.random.default_rng(seed)
    if integer:
        r = rng.integers(1, 10, size=shape).astype('float32')
    else:
        r = rng.uniform(1, 100, size=shape).astype('float32')
    if holes:
        r[rng.random(shape) < 0.1] = -9999
        # A wall with one diagonal gap (diagonal moves cross it)
        r[shape[0] // 2, :] = -9999
        r[shape[0] // 2 - 1, 5] = 1
        r[shape[0] // 2 + 1, 6] = 1
        r[shape[0] // 2, 5:7] = -9999
    return r


def pick_sources(r, nodeMap, n, seed):
    rng = np.random.default_rng(seed)
    valid = np.flatnonzero(nodeMap.ravel() >= 0)
    cells = np.unique(rng.choice(valid, size=n, replace=False))
    # include corner/edge cells where valid
    for flat in (0, r.size - 1, r.shape[1] - 1):
        if nodeMap.ravel()[flat] >= 0:
            cells = np.unique(np.append(cells, flat))
    return nodeMap.ravel()[cells]


def networkit_distances(r, cSize, sources):
    """Distances as crk.py / lcc.py compute them with Networkit."""
    edges, nodeids, idmap = cf.generate_edges(r, cSize)
    nkG = nk.Graph(len(idmap), weighted=True)
    for i in edges:
        nkG.addEdge(i[0], i[1], w=i[2], addMissing=False, checkMultiEdge=False)
    spsp = nk.distance.SPSP(nkG, [int(s) for s in sources])
    spsp.run()
    d = spsp.getDistances(asarray=True)
    d[d == np.finfo(np.float64).max] = np.inf
    return d, np.array(nodeids)


CASES = [
    dict(seed=1, cSize=30.0, integer=False),
    dict(seed=2, cSize=37.5, integer=False),
    dict(seed=3, cSize=100.0, integer=True),   # many tied paths
    dict(seed=4, cSize=1.0, integer=True, holes=False),
]


def test_node_numbering_matches_generate_edges():
    for case in CASES:
        r = make_raster(case['seed'], integer=case['integer'], holes=case.get('holes', True))
        nodeMap, nodeids = gd.grid_nodes(r)
        _, nodeidsNk, idmap = cf.generate_edges(r, case['cSize'])
        assert np.array_equal(nodeids, np.array(nodeidsNk))
        for flat, node in idmap.items():
            assert nodeMap.ravel()[flat] == node


def test_distances_match_networkit():
    for case in CASES:
        r = make_raster(case['seed'], integer=case['integer'], holes=case.get('holes', True))
        nodeMap, _ = gd.grid_nodes(r)
        sources = pick_sources(r, nodeMap, 8, case['seed'])
        dNk, _ = networkit_distances(r, case['cSize'], sources)
        dGrid = gd.cost_distance_grid(r, nodeMap, sources, case['cSize'], nThreads=4)
        # Same unreachable cells
        assert np.array_equal(np.isinf(dNk), np.isinf(dGrid))
        fin = np.isfinite(dNk)
        np.testing.assert_allclose(dGrid[fin], dNk[fin], rtol=RTOL, atol=0)


def test_distance_cutoff():
    r = make_raster(5)
    cSize = 30.0
    nodeMap, _ = gd.grid_nodes(r)
    sources = pick_sources(r, nodeMap, 6, 5)
    full = gd.cost_distance_grid(r, nodeMap, sources, cSize)
    maxDist = np.nanpercentile(full[np.isfinite(full)], 30)
    cut = gd.cost_distance_grid(r, nodeMap, sources, cSize, maxDist=maxDist)
    inside = full <= maxDist
    assert np.array_equal(cut[inside], full[inside])
    assert np.all(np.isinf(cut[~inside]))


def networkit_crk(r, cSize, sources, dThreshold, tForm, tkv, kvol):
    """crk.py's Networkit kernel code, unchanged, on in-memory inputs."""
    ccArr, _ = networkit_distances(r, cSize, sources)
    ccArr[np.isinf(ccArr)] = np.nan
    if tForm == 'linear':
        ccArr = 1 - (1/dThreshold) * ccArr
        ccArr[ccArr < 0] = 0
        ccArr[np.isnan(ccArr)] = 0
    elif tForm == 'inverse':
        ccArr = 1/(ccArr + 1)
        ccArr[ccArr < 1/(dThreshold + 1)] = 0
        ccArr[np.isnan(ccArr)] = 0
    elif tForm == 'inversesquare':
        ccArr = 1/(ccArr**2 + 1)
        ccArr[ccArr < 1/(dThreshold + 1)] = 0
        ccArr[np.isnan(ccArr)] = 0
    elif tForm == 'gaussian':
        dispScale = dThreshold/4
        ccArr = np.exp(-1*((ccArr**2)/(2*(dispScale**2))))
        ccArr[ccArr < np.exp(-1*((dThreshold**2)/(2*(dispScale**2))))] = 0
        ccArr[np.isnan(ccArr)] = 0
    if tkv == 'yes':
        ccArr = ccArr * (kvol * 3/(np.pi*dThreshold**2))
    return np.sum(ccArr, axis=0)


def test_crk_matches_networkit():
    for case in CASES:
        r = make_raster(case['seed'], integer=case['integer'], holes=case.get('holes', True))
        cSize = case['cSize']
        nodeMap, _ = gd.grid_nodes(r)
        sources = pick_sources(r, nodeMap, 10, case['seed'])
        dAll, _ = networkit_distances(r, cSize, sources)
        # A threshold that cuts each kernel off part way across the grid
        dThreshold = float(np.percentile(dAll[np.isfinite(dAll)], 40))
        for tForm in gd.KERNEL_SHAPES:
            # inversesquare reaches sqrt(dThreshold); use a threshold that
            # makes that cutoff fall inside the grid too
            dThr = dThreshold**2 if tForm == 'inversesquare' else dThreshold
            for tkv, kvol in (('no', 1), ('yes', 5)):
                ref = networkit_crk(r, cSize, sources, dThr, tForm, tkv, kvol)
                got = gd.crk_grid(r, nodeMap, sources, cSize, dThr, tForm,
                                  tkv=tkv, kvol=kvol, nThreads=4)
                assert np.array_equal(ref > 0, got > 0), (case, tForm, tkv)
                np.testing.assert_allclose(got, ref, rtol=RTOL, atol=0,
                                           err_msg=str((case, tForm, tkv)))


def write_inputs(tmp, seed=7, shape=(60, 70), cSize=30.0, nPts=15):
    """Write a resistance GeoTIFF and a points CSV for the script tests."""
    import rasterio as rio
    from rasterio.transform import from_origin
    import pandas as pd

    r = make_raster(seed, shape=shape)
    rg = os.path.join(tmp, 'res.tif')
    profile = dict(driver='GTiff', height=r.shape[0], width=r.shape[1], count=1,
                   dtype='float32', crs='EPSG:32650', nodata=-9999,
                   transform=from_origin(500000, 600000, cSize, cSize))
    with rio.open(rg, 'w', **profile) as dst:
        dst.write(r, 1)
    # Points at cell centres; any on nodata are dropped by the scripts
    rng = np.random.default_rng(seed)
    rows = rng.integers(0, r.shape[0], nPts)
    cols = rng.integers(0, r.shape[1], nPts)
    xy = pd.DataFrame({'x': 500000 + (cols + 0.5) * cSize,
                       'y': 600000 - (rows + 0.5) * cSize})
    xyf = os.path.join(tmp, 'pts.csv')
    xy.to_csv(xyf, index=False)
    return xyf, rg


def run_script(script, args):
    cmd = [sys.executable, os.path.join(PYDIR, script)] + [str(a) for a in args]
    res = subprocess.run(cmd, capture_output=True, text=True, cwd=PYDIR)
    assert res.returncode == 0, res.stdout[-2000:] + res.stderr[-2000:]


def read_tif(path):
    import rasterio as rio
    with rio.open(path) as src:
        return src.read(1)


def test_crk_script_backends_agree():
    """End to end: crk.py writes the same raster with either backend,
    including with a memory budget small enough to run one tile at a time."""
    with tempfile.TemporaryDirectory() as tmp:
        xyf, rg = write_inputs(tmp)
        for tForm, tkv in (('linear', 'no'), ('gaussian', 'yes')):
            out = {}
            for backend, memGB in (('networkit', 8), ('grid', 8), ('grid', 0.0003)):
                ofile = os.path.join(tmp, f'crk_{backend}_{memGB}.tif')
                run_script('crk.py', [xyf, rg, ofile, 40000, tForm, tkv, 3, 2, 'None',
                                      backend, memGB])
                out[(backend, memGB)] = read_tif(ofile)
            ref = out[('networkit', 8)]
            for key in (('grid', 8), ('grid', 0.0003)):
                assert out[key].max() > 0
                np.testing.assert_allclose(out[key], ref, rtol=1e-6, atol=0, err_msg=str(key))


def test_distance_matrix_matches_networkit():
    for case in CASES:
        r = make_raster(case['seed'], integer=case['integer'], holes=case.get('holes', True))
        nodeMap, _ = gd.grid_nodes(r)
        sources = pick_sources(r, nodeMap, 12, case['seed'])
        dNk, _ = networkit_distances(r, case['cSize'], sources)
        ref = dNk[:, sources]
        for maxDist in (np.inf, float(np.median(ref[np.isfinite(ref)]))):
            got = gd.cost_distance_matrix_grid(r, nodeMap, sources, case['cSize'],
                                               maxDist=maxDist, nThreads=4)
            want = np.where(ref <= maxDist, ref, np.inf)
            assert np.array_equal(got, want), (case, maxDist)


def test_cdmat_script_backends_agree():
    """End to end: create_cdmat.py writes the same matrix with either backend."""
    import pandas as pd
    with tempfile.TemporaryDirectory() as tmp:
        xyf, rg = write_inputs(tmp, seed=8)
        for dThreshold in (0, 40000):
            out = {}
            for backend in ('networkit', 'grid'):
                ofile = os.path.join(tmp, 'cdmat_' + backend + '.csv')
                run_script('create_cdmat.py', [xyf, rg, ofile, dThreshold, 2, 'None', backend])
                out[backend] = pd.read_csv(ofile, header=None).to_numpy()
            assert np.array_equal(out['grid'], out['networkit']), dThreshold


def test_lcc_script_backends_agree():
    """End to end: lcc.py writes the same corridors with either backend,
    including with a memory budget small enough to force many blocks,
    and with no distance threshold."""
    with tempfile.TemporaryDirectory() as tmp:
        xyf, rg = write_inputs(tmp, seed=9)
        for dThr, gRad, tol in ((40000, 0, 0), (40000, 0, 5000), (40000, 2, 2000),
                                (0, 0, 2000)):
            out = {}
            for backend, memGB in (('networkit', 8), ('grid', 8), ('grid', 0.0005)):
                ofile = os.path.join(tmp, 'lcc_' + backend + str(memGB) + '.tif')
                run_script('lcc.py', [xyf, rg, ofile, dThr, gRad, tol, 2, 'None',
                                      backend, memGB])
                out[(backend, memGB)] = read_tif(ofile)
            ref = out[('networkit', 8)]
            assert ref.max() > 0
            for key in (('grid', 8), ('grid', 0.0005)):
                assert np.array_equal(out[key], ref), (dThr, gRad, tol, key)


def full_search_lcc(r, rows, cols, cSize, dThr, tol):
    """lcc.py's corridor loop on full-raster distances (PR 1's grid
    backend), for comparing with the windowed lcc_grid()."""
    nodeMap, nodeids = gd.grid_nodes(r)
    sources = nodeMap[rows, cols]
    ccArr = gd.cost_distance_grid(r, nodeMap, sources, cSize)
    thList = []
    for lst in ccArr[:, sources].tolist():
        if dThr > 0:
            thList.append([i for i, j in enumerate(lst) if (j <= dThr) and (j > 0)])
        else:
            thList.append([i for i, j in enumerate(lst) if (j > 0) and np.isfinite(j)])
    reOrder = cf.sourceTargetPairs(list(range(len(thList))), thList)
    ccArr[np.isinf(ccArr)] = np.nan
    lccSum = np.zeros((ccArr.shape[1],))
    for s, t in reOrder:
        lcc = ccArr[s, :] + ccArr[t, :]
        lcpVal = np.nanmin(lcc)
        lcc = np.where(lcc <= lcpVal + tol + 0.001, 1, 0)
        lccSum = lcc + lccSum
    out = np.zeros(r.size, 'float32')
    out[nodeids] = lccSum
    return out.reshape(r.shape), reOrder


def low_raster(seed, shape=(120, 150)):
    """Low resistances (1-3) so that windows are smaller than the raster,
    with nodata holes and walls that force long detours."""
    rng = np.random.default_rng(seed)
    r = rng.uniform(1, 3, size=shape).astype('float32')
    r[rng.random(shape) < 0.08] = -9999
    r[shape[0] // 2, 10:] = -9999
    r[10:shape[0] // 2, shape[1] // 3] = -9999
    return r


def pick_cells(r, n, seed):
    rng = np.random.default_rng(seed)
    vr, vc = np.nonzero(r >= 1)
    pick = np.unique(rng.choice(len(vr), n, replace=False))
    rows, cols = vr[pick], vc[pick]
    # include a corner cell where valid
    if r[-1, -1] >= 1:
        rows, cols = np.append(rows, r.shape[0] - 1), np.append(cols, r.shape[1] - 1)
    return rows, cols


def test_seed_search_matches_min_of_searches():
    """A search from a group of cells gives each node the minimum over
    per-cell searches; maxDist and nearest() agree with that too."""
    for case in CASES:
        r = make_raster(case['seed'], integer=case['integer'], holes=case.get('holes', True))
        cSize = case['cSize']
        nodeMap, _ = gd.grid_nodes(r)
        search = gd.SeedSearch(r, cSize)
        for k in range(3):
            # A group of cells and a separate group of targets
            rows, cols = pick_cells(r, 8, case['seed'] * 10 + k)
            seeds = search.nodes(rows[:5], cols[:5])
            targets = np.setdiff1d(search.nodes(rows[5:], cols[5:]), seeds)
            full = gd.cost_distance_grid(r, nodeMap, seeds, cSize).min(axis=0)
            for maxDist in (np.inf, float(np.median(full[np.isfinite(full)]))):
                nodes, d = search.distances(seeds, maxDist)
                got = np.full(full.shape, np.inf)
                got[nodes] = d
                want = np.where(full <= maxDist, full, np.inf)
                assert np.array_equal(got, want), (case, k, maxDist)
            if len(targets):
                assert search.nearest(seeds, targets) == full[targets].min(), (case, k)
            # Work arrays are reset between searches
            assert np.all(np.isinf(search.dist)) and not search.isTarget.any()


def test_window_matrix_matches_grid():
    for case in CASES:
        r = make_raster(case['seed'], integer=case['integer'], holes=case.get('holes', True))
        nodeMap, _ = gd.grid_nodes(r)
        rows, cols = pick_cells(r, 12, case['seed'])
        ref = gd.cost_distance_matrix_grid(r, nodeMap, nodeMap[rows, cols], case['cSize'])
        for maxDist in (np.inf, float(np.median(ref[np.isfinite(ref)]))):
            want = np.where(ref <= maxDist, ref, np.inf)
            got = gd.cost_distance_matrix_window(r, rows, cols, case['cSize'],
                                                 maxDist=maxDist, nThreads=4)
            assert np.array_equal(got, want), (case, maxDist)


def test_window_distances_match_grid():
    r = low_raster(13)
    cSize = 10.0
    rows, cols = pick_cells(r, 6, 13)
    nodeMap, nodeids = gd.grid_nodes(r)
    maxDist = 400.0
    full = gd.cost_distance_grid(r, nodeMap, nodeMap[rows, cols], cSize, maxDist=maxDist)
    m = gd._margin(maxDist, cSize)
    for s in range(len(rows)):
        r0, r1 = max(0, rows[s] - m), min(r.shape[0], rows[s] + m + 1)
        c0, c1 = max(0, cols[s] - m), min(r.shape[1], cols[s] + m + 1)
        assert (r1 - r0) * (c1 - c0) < r.size  # a real window
        win = gd.Window(r, r0, r1, c0, c1)
        got = gd.window_distances(win, win.nodes([rows[s]], [cols[s]]), cSize, maxDist)[0]
        want = np.full(r.shape, np.inf)
        want.ravel()[nodeids] = full[s]
        gotFull = np.full((r1 - r0, c1 - c0), np.inf)
        gotFull[win.nodeRows, win.nodeCols] = got
        assert np.array_equal(gotFull, want[r0:r1, c0:c1])
        # nothing reachable within maxDist lies outside the window
        outside = np.ones(r.shape, bool)
        outside[r0:r1, c0:c1] = False
        assert np.all(np.isinf(want[outside]))


def test_lcc_pairs_match_source_target_pairs():
    for case in CASES:
        r = make_raster(case['seed'], integer=case['integer'], holes=case.get('holes', True))
        rows, cols = pick_cells(r, 15, case['seed'])
        M = gd.cost_distance_matrix_window(r, rows, cols, case['cSize'])
        for dThr in (0, float(np.percentile(M[np.isfinite(M)], 30))):
            _, reOrder = full_search_lcc(r, rows, cols, case['cSize'], dThr, 0)
            assert np.array_equal(gd.lcc_pairs(M, dThr), reOrder)


def test_lcc_pairs_window_matches_matrix():
    """Pairs from blocks of sources equal the pairs from the full matrix,
    with one block, blocks split by the distance array limit and blocks
    split by memory."""
    line = np.ones((30, 200), dtype='float32')
    lineCols = np.arange(4, 200, 16)
    cases = [(make_raster(c['seed'], integer=c['integer'], holes=c.get('holes', True)),
              c['cSize'], *pick_cells(make_raster(c['seed'], integer=c['integer'],
                                                  holes=c.get('holes', True)), 30, c['seed']))
             for c in CASES]
    cases.append((low_raster(11), 10.0, *pick_cells(low_raster(11), 60, 11)))
    # Points exactly the threshold apart on resistance 1 (searches reach
    # the window edge)
    cases.append((line, 10.0, np.full(len(lineCols), 15), lineCols))
    old = gd.PAIR_MATRIX_BYTES
    try:
        for r, cSize, rows, cols in cases:
            M = gd.cost_distance_matrix_window(r, rows, cols, cSize)
            fin = M[np.isfinite(M) & (M > 0)]
            for dThr in (0, float(np.percentile(fin, 20)), 160.0):
                want = gd.lcc_pairs(M, dThr)
                maxDist = dThr if dThr > 0 else np.inf
                margin = gd._margin(maxDist, cSize)
                srcW = gd.source_window(margin, r.shape)
                one = max(gd.pair_need(rows, cols, [i],
                                       gd._block_window(rows, cols, [i], margin, r.shape),
                                       srcW, 2) for i in range(len(rows)))
                tight = (r.nbytes + 64 * len(rows) + 1.5 * one) / 2**30
                for limit, memGB in ((old, 8), (8 * 3 * len(rows), 8), (old, tight)):
                    gd.PAIR_MATRIX_BYTES = limit
                    got = gd.lcc_pairs_window(r, rows, cols, cSize, dThr, memGB=memGB,
                                              nThreads=2, verbose=False)
                    assert np.array_equal(got, want), (cSize, dThr, limit, memGB)
        # One source alone over the budget is an error
        r, cSize, rows, cols = cases[-2]
        try:
            gd.lcc_pairs_window(r, rows, cols, cSize, 100.0,
                                memGB=(r.nbytes + 64 * len(rows) + 1000) / 2**30, verbose=False)
        except MemoryError as e:
            assert 'one source' in str(e), e
        else:
            raise AssertionError('expected MemoryError')
    finally:
        gd.PAIR_MATRIX_BYTES = old


def test_lcc_cross_pairs_match_filtered_pairs():
    """Pairs found from one group's searches equal lcc_pairs_window()'s
    pairs with one source in each group, also with thresholds at and just
    below pair distances, where the two directions may round differently
    (so pairs get checked from their other end)."""
    cases = [(make_raster(c['seed'], integer=c['integer'], holes=c.get('holes', True)),
              c['cSize'], *pick_cells(make_raster(c['seed'], integer=c['integer'],
                                                  holes=c.get('holes', True)), 30, c['seed']))
             for c in CASES]
    cases.append((low_raster(11), 10.0, *pick_cells(low_raster(11), 60, 11)))
    checked = 0
    for r, cSize, rows, cols in cases:
        M = gd.cost_distance_matrix_window(r, rows, cols, cSize)
        fin = M[np.isfinite(M) & (M > 0)]
        cuts = [0, 160.0, float(np.percentile(fin, 20))]
        for q in (10, 50, 90):
            d = float(np.percentile(fin, q, method='nearest'))
            cuts += [d, float(np.nextafter(d, 0))]
        for cross in (len(rows) // 3, len(rows) // 2):
            for dThr in cuts:
                full = gd.lcc_pairs_window(r, rows, cols, cSize, dThr, nThreads=2,
                                           verbose=False)
                want = full[(full[:, 0] < cross) != (full[:, 1] < cross)]
                got = gd.lcc_cross_pairs_window(r, rows, cols, cross, cSize, dThr,
                                                nThreads=2, verbose=False)
                assert np.array_equal(got, want), (cSize, cross, dThr)
                checked += 1
    assert checked == len(cases) * 2 * 9


def test_lcc_grid_matches_full_search():
    """Windowed corridors equal full-raster corridors exactly, for any
    block size (cap 1 puts every pair across blocks, so every partner
    search is pruned)."""
    cases = [(low_raster(11), 10.0, 40), (low_raster(12), 1.0, 40),
             (make_raster(3, shape=(60, 70), integer=True), 100.0, 25)]
    for r, cSize, n in cases:
        rows, cols = pick_cells(r, n, 7)
        for dCells in (8, 25, 0):
            dThr = dCells * cSize * 2.0
            for tol in (0, 3 * cSize):
                ref, reOrder = full_search_lcc(r, rows, cols, cSize, dThr, tol)
                maxDist = dThr if dThr > 0 else np.inf
                M = gd.cost_distance_matrix_window(r, rows, cols, cSize, maxDist=maxDist)
                pairs = gd.lcc_pairs(M, dThr)
                if len(pairs) == 0:
                    continue
                for cap in (None, 1, 3):
                    got = gd.lcc_grid(r, rows, cols, pairs, cSize, dThr, tol,
                                      nThreads=4, cap=cap, verbose=False)
                    assert np.array_equal(got.astype('float32'), ref), (cSize, dThr, tol, cap)


def test_lcc_grid_memory_budget():
    r = low_raster(14)
    cSize = 10.0
    rows, cols = pick_cells(r, 40, 14)
    dThr = 500.0
    M = gd.cost_distance_matrix_window(r, rows, cols, cSize, maxDist=dThr)
    pairs = gd.lcc_pairs(M, dThr)
    margin = gd._margin((dThr + 0.001) * (1 + 1e-9), cSize)
    one = gd.plan_lcc_blocks(r >= 1, rows, cols, pairs, margin, np.inf)
    assert len(one['blocks']) == 1
    small = gd.plan_lcc_blocks(r >= 1, rows, cols, pairs, margin, one['need'] / 5)
    assert len(small['blocks']) > 1 and small['need'] <= one['need'] / 5
    # A budget too small for even one source per block is an error
    try:
        gd.lcc_grid(r, rows, cols, pairs, cSize, dThr, 0, memGB=r.nbytes * 4 / 2**30,
                    verbose=False)
    except MemoryError:
        pass
    else:
        raise AssertionError('expected MemoryError')


def test_crk_windowed_matches_grid():
    """Windowed kernels equal full-raster kernels (to rounding, as the sums
    are taken in a different order) for any tile size and thread count,
    and reach exactly the same cells."""
    cases = [(low_raster(11), 10.0), (low_raster(12), 1.0),
             (make_raster(3, shape=(60, 70), integer=True), 100.0)]
    for r, cSize in cases:
        rows, cols = pick_cells(r, 30, 5)
        nodeMap, nodeids = gd.grid_nodes(r)
        for dCells in (5, 20, 1e6):
            for tForm in gd.KERNEL_SHAPES:
                dThr = dCells * cSize * 2.0
                if tForm == 'inversesquare':
                    dThr = dThr**2
                for tkv, kvol in (('no', 1), ('yes', 5)):
                    ref = np.zeros(r.size)
                    ref[nodeids] = gd.crk_grid(r, nodeMap, nodeMap[rows, cols], cSize,
                                               dThr, tForm, tkv, kvol, nThreads=4)
                    ref = ref.reshape(r.shape)
                    for cap, nThreads in ((None, 4), (1, 4), (3, 3), (None, 1)):
                        got = gd.crk_windowed(r, rows, cols, cSize, dThr, tForm, tkv, kvol,
                                              nThreads=nThreads, cap=cap, verbose=False)
                        msg = str((cSize, dCells, tForm, tkv, cap, nThreads))
                        assert np.array_equal(got > 0, ref > 0), msg
                        np.testing.assert_allclose(got, ref, rtol=1e-12, atol=0, err_msg=msg)


def test_crk_windowed_memory_budget():
    r = low_raster(14)
    cSize = 10.0
    rows, cols = pick_cells(r, 40, 14)
    margin = gd._margin(300.0 * (1 + 1e-9), cSize)
    big = gd.plan_crk_tiles(rows, cols, margin, r.shape, 4, np.inf)
    assert len(big['tiles']) == 4 and big['slots'] == 4
    small = gd.plan_crk_tiles(rows, cols, margin, r.shape, 4, big['need'] / 3)
    assert small['need'] <= big['need'] / 3 and len(small['tiles']) > 4
    # Too small for even one source at a time
    try:
        gd.crk_windowed(r, rows, cols, cSize, 300.0, 'linear',
                        memGB=r.nbytes * 4.5 / 2**30, verbose=False)
    except MemoryError:
        pass
    else:
        raise AssertionError('expected MemoryError')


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
