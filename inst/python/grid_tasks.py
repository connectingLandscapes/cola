# -*- coding: utf-8 -*-
"""
Split grid backend runs into independent tasks for HPC clusters.

A run is planned once: sources are grouped into spatial blocks whose
raster windows fit a per-task memory limit, and blocks are dealt out to
tasks. Each task then reads only its blocks' windows from disk and saves
a partial result per block. A merge step adds the partials, in block
order, into the full output. Tasks share nothing but the plan file and
the partials directory, so they can run as a job array, in any order,
and be rerun after a failure without redoing finished blocks.

Raster values are preprocessed as crk.py does (cf.read2flt32array,
cf.checkNoData, cf.checkRasterVals); those rules are per cell, so a
window read gives the same values as a full read.
"""

import json
import os
import time

import numpy as np
import rasterio as rio
from rasterio.crs import CRS
from rasterio.windows import Window

import grid_dijkstra as gd

PLAN_VERSION = 1
# Memory kept aside in each task for Python, numba and the libraries
OVERHEAD_GB = 0.5
# Largest strip of raster rows read or written at once
STRIP_BYTES = 2**28


# ---------------------------------------------------------------------------
# Raster access
# ---------------------------------------------------------------------------

def raster_info(rg, upCRS='None'):
    """
    The rasterio profile crk.py would write with, without reading the
    data. A user CRS is applied to the profile only (crk.py also writes
    it into the input file).
    """
    with rio.open(rg) as src:
        profile = src.profile.copy()
    if upCRS != 'None':
        profile['crs'] = CRS.from_string(upCRS)
    if profile['crs'] is None or profile['crs'].is_geographic:
        raise Exception('Coordinate reference system of input file is missing or geographic. '
                        'CoLa requires input files to have a projected, equal area '
                        'coordinate reference system.')
    if profile['transform'][0] != np.abs(profile['transform'][4]):
        raise Exception('X and Y cell dimensions must be equal. Reformat resistance grid so '
                        'that cell dimensions are the same in X and Y directions.')
    srcNodata = profile['nodata']
    profile.update(dtype='float32', count=1, nodata=-9999)
    return profile, srcNodata


def prep_values(a, srcNodata):
    """crk.py's preprocessing of resistance values, applied to any window."""
    if a.dtype != 'float32':
        a = a.astype('float32')
    if srcNodata != -9999:
        if srcNodata is None:
            a[a == 0] = -9999
        elif np.isnan(srcNodata):
            a[np.isnan(a)] = -9999
        else:
            a[a == srcNodata] = -9999
    a[(a > 0) & (a < 1)] = 1
    return a


def read_window(rg, srcNodata, r0, r1, c0, c1):
    """Rows r0:r1 and columns c0:c1 of the resistance grid, preprocessed."""
    with rio.open(rg) as src:
        a = src.read(1, window=Window(c0, r0, c1 - c0, r1 - r0))
    return np.ascontiguousarray(prep_values(a, srcNodata))


def _strips(rows, cols, bytesPerCell):
    step = max(1, STRIP_BYTES // max(1, cols * bytesPerCell))
    for r0 in range(0, rows, step):
        yield r0, min(rows, r0 + step)


def read_points(xyf):
    """Point coordinates from a .csv (x, y columns) or .shp file, as crk.py reads them."""
    import pandas as pd
    import geopandas as gpd
    ext = os.path.splitext(xyf)[1].lower()
    if ext == '.csv':
        xy = pd.read_csv(xyf)
    elif ext == '.shp':
        xy = gpd.read_file(xyf).get_coordinates()
    else:
        raise Exception('Source point file should have a .csv or .shp extension.')
    return np.array(xy)


def source_cells(rg, srcNodata, xy):
    """
    Unique raster rows and columns of the points, dropping points off the
    raster or on no data, as crk.py does. The raster is scanned in strips,
    so memory stays small.
    """
    with rio.open(rg) as src:
        rows, cols = rio.transform.rowcol(src.transform, xy[:, 0], xy[:, 1])
        H, W = src.height, src.width
    ci = np.array((rows, cols)).transpose().astype(np.int64)
    nPts = len(ci)
    ci = ci[(ci[:, 0] >= 0) & (ci[:, 0] < H) & (ci[:, 1] >= 0) & (ci[:, 1] < W)]
    vals = np.empty(len(ci), dtype=np.float32)
    for r0, r1 in _strips(H, W, 4):
        m = (ci[:, 0] >= r0) & (ci[:, 0] < r1)
        if m.any():
            a = read_window(rg, srcNodata, r0, r1, 0, W)
            vals[m] = a[ci[m, 0] - r0, ci[m, 1]]
    ci = ci[vals != -9999]
    if len(ci) == 0:
        raise Exception('No valid source points. This may be because none of your source '
                        'points overlap with your resistance grid.')
    if nPts - len(ci) > 0:
        print(f'Ignoring {nPts - len(ci)} source point(s) off the grid or with no data values.',
              flush=True)
    ci = np.unique(ci, axis=0)
    return ci[:, 0].copy(), ci[:, 1].copy()


# ---------------------------------------------------------------------------
# Planning
# ---------------------------------------------------------------------------

def window_need(winCells, srcW):
    """
    Least memory crk_windowed() needs for a block: the window (4 bytes a
    cell), its kernel surface (8) and float32 copy allowance (4), one
    tile buffer over the window (8), and one search (about 32 bytes a
    source window cell).
    """
    return 24 * winCells + 32 * srcW


def assign_tasks(costs, nTasks):
    """
    Deal blocks to tasks, largest first to the least loaded task
    (longest processing time rule). Returns lists of block ids, each in
    block order, and drops empty tasks.
    """
    load = np.zeros(nTasks)
    tasks = [[] for _ in range(nTasks)]
    for b in np.argsort(-np.asarray(costs, dtype=float), kind='stable'):
        t = int(np.argmin(load))
        tasks[t].append(int(b))
        load[t] += costs[b]
    return [sorted(t) for t in tasks if t]


def plan_crk_blocks(rows, cols, margin, shape, nTasks, availBytes):
    """
    Group sources into spatial blocks: start from about one block per
    task and split blocks in two until each block's window fits
    availBytes. Returns the blocks (source indices) and their windows.
    """
    n = len(rows)
    if margin < 0:
        srcW = shape[0] * shape[1]
    else:
        srcW = min(shape[0], 2 * margin + 1) * min(shape[1], 2 * margin + 1)
    cap = max(1, -(-n // max(1, nTasks)))
    todo = gd.kd_blocks(rows, cols, np.arange(n), cap)[::-1]
    blocks, wins = [], []
    while todo:
        b = todo.pop()
        w = gd._block_window(rows, cols, b, margin, shape)
        need = window_need((w[1] - w[0]) * (w[3] - w[2]), srcW)
        if need > availBytes:
            if len(b) == 1:
                raise MemoryError(f'One source needs about {need / 2**30 + OVERHEAD_GB:.2f} GB '
                                  f'per task, more than the task memory limit.')
            # Split in two and look at the halves next, keeping kd order
            todo.extend(gd.kd_blocks(rows, cols, b, -(-len(b) // 2))[::-1])
            continue
        blocks.append(b)
        wins.append(w)
    return blocks, np.array(wins, dtype=np.int64), srcW


# ---------------------------------------------------------------------------
# Plan file, partials and merge
# ---------------------------------------------------------------------------

def _stamp(path):
    st = os.stat(path)
    return [st.st_size, int(st.st_mtime)]


def write_plan(workdir, plan):
    os.makedirs(os.path.join(workdir, 'parts'), exist_ok=True)
    plan = dict(plan, version=PLAN_VERSION)
    tmp = os.path.join(workdir, 'plan.json.tmp')
    with open(tmp, 'w') as fh:
        json.dump(plan, fh)
    os.replace(tmp, os.path.join(workdir, 'plan.json'))


def read_plan(workdir, tool):
    with open(os.path.join(workdir, 'plan.json')) as fh:
        plan = json.load(fh)
    if plan.get('version') != PLAN_VERSION or plan.get('tool') != tool:
        raise Exception(f'{workdir} does not hold a {tool} plan from this version.')
    if _stamp(plan['resistance']) != plan['resistance_stamp']:
        raise Exception('The resistance grid has changed since the run was planned. '
                        'Plan the run again.')
    return plan


def part_path(workdir, b):
    return os.path.join(workdir, 'parts', f'block_{b:06d}.npz')


def save_part(workdir, b, arr, r0, c0):
    """Save a block's result cropped to its nonzero cells; written atomically."""
    nz = arr != 0
    if nz.any():
        rr = np.flatnonzero(nz.any(axis=1))
        cc = np.flatnonzero(nz.any(axis=0))
        arr = arr[rr[0]:rr[-1] + 1, cc[0]:cc[-1] + 1]
        r0, c0 = r0 + int(rr[0]), c0 + int(cc[0])
    else:
        arr = arr[:0, :0]
    tmp = part_path(workdir, b) + '.tmp'
    with open(tmp, 'wb') as fh:
        np.savez(fh, k=arr, off=np.array([r0, c0], dtype=np.int64))
    os.replace(tmp, part_path(workdir, b))


def missing_blocks(workdir, plan):
    return [b for b in range(len(plan['blocks'])) if not os.path.exists(part_path(workdir, b))]


def missing_report(workdir, plan):
    miss = set(missing_blocks(workdir, plan))
    tasks = [t for t, bs in enumerate(plan['tasks']) if miss.intersection(bs)]
    return miss, tasks


def sum_parts(workdir, plan, memGB=8, verbose=True):
    """
    Add all block partials, in block order, into a float64 raster-shaped
    array; on disk (a memory map in workdir) if it does not fit memGB.
    """
    H, W = plan['shape']
    if 8 * H * W <= memGB * 2**30 / 2:
        total = np.zeros((H, W))
    else:
        if verbose:
            print('Summing on disk; the surface does not fit the memory budget', flush=True)
        total = np.lib.format.open_memmap(os.path.join(workdir, 'sum_tmp.npy'), mode='w+',
                                          dtype=np.float64, shape=(H, W))
    nB = len(plan['blocks'])
    tic = time.perf_counter()
    step = max(1, -(-nB // 10))
    for b in range(nB):
        with np.load(part_path(workdir, b)) as z:
            k, (r0, c0) = z['k'], z['off']
        if k.size:
            total[r0:r0 + k.shape[0], c0:c0 + k.shape[1]] += k
        if verbose and ((b + 1) % step == 0 or b + 1 == nB):
            print(f'Merged {b + 1}/{nB} blocks, {time.perf_counter() - tic:.1f} s', flush=True)
    return total


def write_surface(total, ofile, profile, quantiles=True):
    """
    Write the float64 surface as crk.py does: float32 GeoTIFF (LZW, not
    tiled) and, optionally, quantiles of the values > 0 to a csv. Writes
    in row strips so the float32 copy never covers the whole raster.
    """
    import pandas as pd
    H, W = total.shape
    profile = dict(profile, tiled=False, compress='lzw')
    pos = []
    with rio.open(ofile, 'w', **profile) as dst:
        for r0, r1 in _strips(H, W, 12):
            a = total[r0:r1].astype('float32')
            if quantiles:
                pos.append(a[a > 0])
            dst.write(a, 1, window=Window(0, r0, W, r1 - r0))
    if quantiles:
        pos = np.concatenate(pos)
        q = np.arange(0, 1.01, 0.01)
        qDf = pd.DataFrame({'q': q, 'value': np.quantile(pos, q)})
        qDf.to_csv(ofile.replace('.tif', '_quantiles.csv'), index=False)
