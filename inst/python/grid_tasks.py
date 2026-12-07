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
    if ext in ('.csv', '.xy'):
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


def assign_tasks(costs, nTasks, keepEmpty=False):
    """
    Deal blocks to tasks, largest first to the least loaded task
    (longest processing time rule). Returns lists of block ids, each in
    block order; empty tasks are dropped unless keepEmpty.
    """
    load = np.zeros(nTasks)
    tasks = [[] for _ in range(nTasks)]
    for b in np.argsort(-np.asarray(costs, dtype=float), kind='stable'):
        t = int(np.argmin(load))
        tasks[t].append(int(b))
        load[t] += costs[b]
    return [sorted(t) for t in tasks if t or keepEmpty]


def source_window(margin, shape):
    """Cells in one source's search window."""
    if margin < 0:
        return shape[0] * shape[1]
    return min(shape[0], 2 * margin + 1) * min(shape[1], 2 * margin + 1)


def plan_crk_blocks(rows, cols, margin, shape, nTasks, availBytes):
    """
    Group sources into spatial blocks: start from about one block per
    task and split blocks in two until each block's window fits
    availBytes. Returns the blocks (source indices) and their windows.
    """
    srcW = source_window(margin, shape)
    blocks, wins = plan_blocks(rows, cols, margin, shape, nTasks, availBytes,
                               lambda b, w: window_need((w[1] - w[0]) * (w[3] - w[2]), srcW))
    return blocks, wins, srcW


def pair_need(rows, cols, b, w, srcW, nThreads):
    """
    Memory for a block of pair searches (target_distances_window()): the
    window (4 bytes a cell) and target map (8), each thread's search
    (about 32 bytes a source window cell), and the distances from the
    block's sources to the targets in the window (8 bytes each).
    """
    r0, r1, c0, c1 = w
    nT = int(np.count_nonzero((rows >= r0) & (rows < r1) & (cols >= c0) & (cols < c1)))
    return 12 * (r1 - r0) * (c1 - c0) + 32 * nThreads * srcW + 8 * len(b) * nT


def plan_pair_blocks(rows, cols, margin, shape, nTasks, nThreads, availBytes):
    """Blocks of sources for the pair searches, as plan_crk_blocks()."""
    srcW = source_window(margin, shape)
    blocks, wins = plan_blocks(rows, cols, margin, shape, nTasks, availBytes,
                               lambda b, w: pair_need(rows, cols, b, w, srcW, nThreads))
    return blocks, wins, srcW


def plan_blocks(rows, cols, margin, shape, nTasks, availBytes, needOf):
    """Split sources into kd blocks, about one per task, then split blocks
    in two until needOf(block, window) fits availBytes."""
    n = len(rows)
    cap = max(1, -(-n // max(1, nTasks)))
    todo = gd.kd_blocks(rows, cols, np.arange(n), cap)[::-1]
    blocks, wins = [], []
    while todo:
        b = todo.pop()
        w = gd._block_window(rows, cols, b, margin, shape)
        need = needOf(b, w)
        if need > availBytes:
            if len(b) == 1:
                raise MemoryError(f'One source needs about {need / 2**30 + OVERHEAD_GB:.2f} GB '
                                  f'per task, more than the task memory limit.')
            # Split in two and look at the halves next, keeping kd order
            todo.extend(gd.kd_blocks(rows, cols, b, -(-len(b) // 2))[::-1])
            continue
        blocks.append(b)
        wins.append(w)
    return blocks, np.array(wins, dtype=np.int64)


def corridor_need(W, nSources, chunk, nAll, nPairs):
    """
    Memory for a corridor block: the window (4 bytes a cell) and its
    counts (8), lcc_block()'s arrays with every window cell taken as
    valid, and the pair and source bookkeeping.
    """
    return 12 * W + gd.lcc_block_need(W, W, nSources, chunk) + 64 * nPairs + 40 * nAll


def plan_corridor_blocks(rows, cols, pairs, margin, shape, nTasks, availBytes):
    """
    Blocks for corridors, as lcc_grid() plans them: kd blocks of the
    sources in pairs, from about one block per task, halving the block
    size until every block fits availBytes. Each pair is owned by the
    earlier of its ends' blocks, and its partner lies in the owner's
    window. Returns a dict as gd.plan_lcc_blocks() does.
    """
    n = len(rows)
    active = np.unique(pairs)
    cap = max(1, -(-len(active) // max(1, nTasks)))
    while True:
        blocks = gd.kd_blocks(rows, cols, active, cap)
        blockOf = np.full(n, -1, dtype=np.int64)
        for k, b in enumerate(blocks):
            blockOf[b] = k
        own, oth, ownBlock, cross = gd.owned_pairs(blockOf, pairs)
        if cross.any():
            pk = np.unique(np.stack([ownBlock[cross], oth[cross]], axis=1), axis=0)
            nPartners = np.bincount(pk[:, 0], minlength=len(blocks))
        else:
            nPartners = np.zeros(len(blocks), dtype=np.int64)
        windows = np.array([gd._block_window(rows, cols, b, margin, shape) for b in blocks],
                           dtype=np.int64)
        W = (windows[:, 1] - windows[:, 0]) * (windows[:, 3] - windows[:, 2])
        needs = [corridor_need(int(W[k]), len(b), int(min(cap, nPartners[k])), n, len(pairs))
                 for k, b in enumerate(blocks)]
        need = max(needs)
        if need <= availBytes or cap == 1:
            break
        cap = (cap + 1) // 2
    if need > availBytes:
        raise MemoryError(f'Even one source per block needs about '
                          f'{need / 2**30 + OVERHEAD_GB:.2f} GB per task, more than the '
                          f'task memory limit.')
    nOwned = np.bincount(ownBlock, minlength=len(blocks))
    return dict(blocks=blocks, windows=windows, blockOf=blockOf, own=own, oth=oth,
                ownBlock=ownBlock, cross=cross, nPartners=nPartners, nOwned=nOwned,
                cap=cap, need=need)


# ---------------------------------------------------------------------------
# Plan file, partials and merge
# ---------------------------------------------------------------------------

def _stamp(path):
    st = os.stat(path)
    return [st.st_size, int(st.st_mtime)]


def write_plan(workdir, plan, name='plan.json'):
    os.makedirs(os.path.join(workdir, 'parts'), exist_ok=True)
    plan = dict(plan, version=PLAN_VERSION)
    tmp = os.path.join(workdir, name + '.tmp')
    with open(tmp, 'w') as fh:
        json.dump(plan, fh)
    os.replace(tmp, os.path.join(workdir, name))


def read_plan(workdir, tool, name='plan.json'):
    path = os.path.join(workdir, name)
    if not os.path.exists(path):
        raise Exception(f'{path} not found.')
    with open(path) as fh:
        plan = json.load(fh)
    if plan.get('version') != PLAN_VERSION or plan.get('tool') != tool:
        raise Exception(f'{workdir} does not hold a {tool} plan from this version.')
    if _stamp(plan['resistance']) != plan['resistance_stamp']:
        raise Exception('The resistance grid has changed since the run was planned. '
                        'Plan the run again.')
    return plan


def plan_profile(plan):
    """The output rasterio profile stored in a plan."""
    from rasterio.crs import CRS
    from affine import Affine
    profile = dict(plan['profile'])
    profile['crs'] = CRS.from_wkt(profile['crs'])
    profile['transform'] = Affine(*profile['transform'])
    return profile


def profile_for_plan(profile):
    """A rasterio profile in a form that can be stored in a plan."""
    return dict(profile, crs=profile['crs'].to_wkt(), transform=list(profile['transform'])[:6])


def task_index(task, nTasks):
    """The task to run: given, or SLURM_ARRAY_TASK_ID."""
    if task is None:
        env = os.environ.get('SLURM_ARRAY_TASK_ID')
        if env is None:
            raise Exception('Give --task, or run as a Slurm array job.')
        task = int(env)
    if not 0 <= task < nTasks:
        raise Exception(f'Task {task} is out of range; the plan has {nTasks} tasks.')
    return task


def part_path(workdir, b, kind='block'):
    return os.path.join(workdir, 'parts', f'{kind}_{b:06d}.npz')


def _save_atomic(path, **arrays):
    tmp = path + '.tmp'
    with open(tmp, 'wb') as fh:
        np.savez(fh, **arrays)
    os.replace(tmp, path)


def save_part(workdir, b, arr, r0, c0, kind='block'):
    """Save a block's result cropped to its nonzero cells; written atomically."""
    nz = arr != 0
    if nz.any():
        rr = np.flatnonzero(nz.any(axis=1))
        cc = np.flatnonzero(nz.any(axis=0))
        arr = arr[rr[0]:rr[-1] + 1, cc[0]:cc[-1] + 1]
        r0, c0 = r0 + int(rr[0]), c0 + int(cc[0])
    else:
        arr = arr[:0, :0]
    _save_atomic(part_path(workdir, b, kind), k=arr, off=np.array([r0, c0], dtype=np.int64))


def missing_report(workdir, tasks, nBlocks, kind='block'):
    """Blocks without a partial, and the tasks that hold them."""
    miss = {b for b in range(nBlocks) if not os.path.exists(part_path(workdir, b, kind))}
    return miss, [t for t, bs in enumerate(tasks) if miss.intersection(bs)]


def check_done(workdir, tasks, nBlocks, kind='block'):
    miss, tasks = missing_report(workdir, tasks, nBlocks, kind)
    if miss:
        raise Exception(f'{len(miss)} block(s) not finished; rerun task(s) '
                        f'{",".join(map(str, tasks))}.')


def sum_parts(workdir, shape, nBlocks, memGB=8, verbose=True, kind='block', dtype=np.float64):
    """
    Add all block partials, in block order, into a raster-shaped array;
    on disk (a memory map in workdir) if it does not fit memGB.
    """
    H, W = shape
    if np.dtype(dtype).itemsize * H * W <= memGB * 2**30 / 2:
        total = np.zeros((H, W), dtype=dtype)
    else:
        if verbose:
            print('Summing on disk; the surface does not fit the memory budget', flush=True)
        total = np.lib.format.open_memmap(os.path.join(workdir, 'sum_tmp.npy'), mode='w+',
                                          dtype=dtype, shape=(H, W))
    tic = time.perf_counter()
    step = max(1, -(-nBlocks // 10))
    for b in range(nBlocks):
        with np.load(part_path(workdir, b, kind)) as z:
            k, (r0, c0) = z['k'], z['off']
        if k.size:
            total[r0:r0 + k.shape[0], c0:c0 + k.shape[1]] += k
        if verbose and ((b + 1) % step == 0 or b + 1 == nBlocks):
            print(f'Merged {b + 1}/{nBlocks} blocks, {time.perf_counter() - tic:.1f} s',
                  flush=True)
    return total


def drop_sum(total):
    """Delete the on-disk sum, if sum_parts() made one."""
    if isinstance(total, np.memmap):
        fn = total.filename
        del total
        os.remove(fn)


def write_surface(total, ofile, profile, quantiles=True):
    """
    Write a surface as crk.py and lcc.py do: float32 GeoTIFF (LZW, not
    tiled) and, optionally, quantiles of the values > 0 to a csv. total
    is an array, or a function giving rows r0:r1. Writes in row strips
    so the float32 copy never covers the whole raster.
    """
    import pandas as pd
    get = total if callable(total) else (lambda r0, r1: total[r0:r1])
    H, W = profile['height'], profile['width']
    profile = dict(profile, tiled=False, compress='lzw')
    pos = []
    with rio.open(ofile, 'w', **profile) as dst:
        for r0, r1 in _strips(H, W, 12):
            a = get(r0, r1).astype('float32')
            if quantiles:
                pos.append(a[a > 0])
            dst.write(a, 1, window=Window(0, r0, W, r1 - r0))
    if quantiles:
        pos = np.concatenate(pos)
        q = np.arange(0, 1.01, 0.01)
        qDf = pd.DataFrame({'q': q, 'value': np.quantile(pos, q)})
        qDf.to_csv(ofile.replace('.tif', '_quantiles.csv'), index=False)


# ---------------------------------------------------------------------------
# lcc.py's smoothing
# ---------------------------------------------------------------------------

def gauss_kern(size, sizey=None):
    """lcc.py's normalized 2D Gaussian kernel (from UNICOR)."""
    size = int(size)
    if not sizey:
        sizey = size
    else:
        sizey = int(sizey)
    x, y = np.mgrid[-size:size + 1, -sizey:sizey + 1]
    g = np.exp(-(x**2 / float(size) + y**2 / float(sizey)))
    return g / g.sum(), g


def smoothed(counts, gRad, memGB=8):
    """
    lcc.py's output from corridor counts: counts as float32, convolved
    with gauss_kern(gRad) (mode 'same') unless gRad is 0. Returns a
    function giving output rows r0:r1. When the whole raster fits memGB
    it is convolved at once, exactly as lcc.py does; otherwise in row
    strips with gRad rows of overlap, which gives the same values up to
    rounding.
    """
    from scipy.signal import convolve
    if gRad == 0:
        return lambda r0, r1: counts[r0:r1].astype('float32')
    gnorm, _ = gauss_kern(gRad)
    H, W = counts.shape
    # float32 counts, float64 result and FFT work arrays
    if 96 * H * W <= memGB * 2**30:
        full = convolve(counts.astype('float32'), gnorm, mode='same')
        return lambda r0, r1: full[r0:r1]

    def strip(r0, r1):
        a0, a1 = max(0, r0 - gRad), min(H, r1 + gRad)
        out = convolve(counts[a0:a1].astype('float32'), gnorm, mode='same')
        return out[r0 - a0:r0 - a0 + (r1 - r0)]
    return strip
