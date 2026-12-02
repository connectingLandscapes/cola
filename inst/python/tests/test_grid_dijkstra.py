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
    """End to end: crk.py writes the same raster with either backend."""
    with tempfile.TemporaryDirectory() as tmp:
        xyf, rg = write_inputs(tmp)
        for tForm, tkv in (('linear', 'no'), ('gaussian', 'yes')):
            out = {}
            for backend in ('networkit', 'grid'):
                ofile = os.path.join(tmp, 'crk_' + backend + '.tif')
                run_script('crk.py', [xyf, rg, ofile, 40000, tForm, tkv, 3, 2, 'None', backend])
                out[backend] = read_tif(ofile)
            assert out['grid'].max() > 0
            np.testing.assert_allclose(out['grid'], out['networkit'], rtol=1e-6, atol=0)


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
    """End to end: lcc.py writes the same corridors with either backend."""
    with tempfile.TemporaryDirectory() as tmp:
        xyf, rg = write_inputs(tmp, seed=9)
        for gRad, tol in ((0, 0), (0, 5000), (2, 2000)):
            out = {}
            for backend in ('networkit', 'grid'):
                ofile = os.path.join(tmp, 'lcc_' + backend + '.tif')
                run_script('lcc.py', [xyf, rg, ofile, 40000, gRad, tol, 2, 'None', backend])
                out[backend] = read_tif(ofile)
            assert out['grid'].max() > 0
            assert np.array_equal(out['grid'], out['networkit']), (gRad, tol)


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
