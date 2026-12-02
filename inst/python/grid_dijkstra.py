# -*- coding: utf-8 -*-
"""
Cost distance by bounded Dijkstra run directly on the resistance grid.

An alternative to building a Networkit graph with cf.generate_edges()
and running nk.distance.SPSP(). No graph is built: a cell's neighbours
come from row/column arithmetic and each edge cost is computed when it
is needed. Sources are searched one at a time, only out to a distance
cutoff, using per-thread working arrays that are reused for every source.
Numba compiles the search and runs sources in parallel.

The conventions match cf.generate_edges() exactly, so distances are the
same as Networkit's to the last bit:
  - valid cells are those with resistance >= 1 (nodata is -9999 after
    cf.checkNoData); all other cells are impassable
  - 8 neighbours; diagonal moves are allowed even when both side cells
    are invalid
  - edge cost = float32 mean of the two cells' resistance, promoted to
    float64, times the cell size, times sqrt(2) on diagonals (in that
    order, as generate_edges computes it)
  - node ids number the valid cells in row-major order, the same as the
    idmap returned by generate_edges

Memory per thread is about 2 x (number of valid cells) x 8 bytes plus a
heap, instead of a (sources x cells) distance array.
"""

import numpy as np
import numba as nb
from numba import njit, prange

# Neighbour offsets: 4 cardinal, then 4 diagonal
_DR = np.array([0, 0, -1, 1, -1, -1, 1, 1], dtype=np.int64)
_DC = np.array([-1, 1, 0, 0, -1, 1, -1, 1], dtype=np.int64)
_SQRT2 = np.sqrt(2)

# Kernel shape codes (crk.py's tForm)
KERNEL_SHAPES = {'linear': 0, 'inverse': 1, 'inversesquare': 2, 'gaussian': 3}


#%%
# Grid setup
def grid_nodes(r):
    """
    Number the valid cells of a resistance grid.

    Parameters
    ----------
    r : 2d numpy array
        Resistance grid, float32, after cf.checkNoData and cf.checkRasterVals.

    Returns
    -------
    nodeMap : 2d int64 array
        Node id of each cell, -1 for invalid cells. nodeMap.ravel()
        can be indexed with flat cell ids in place of generate_edges' idmap.
    nodeids : 1d int64 array
        Flat cell id of each node (generate_edges' nodeids).
    """
    valid = r >= 1
    nodeMap = np.full(r.shape, -1, dtype=np.int64)
    nodeMap[valid] = np.arange(np.count_nonzero(valid), dtype=np.int64)
    nodeids = np.flatnonzero(valid)
    return nodeMap, nodeids


def _node_arrays(r, nodeMap):
    """Row, column and half resistance (float32) of each node."""
    valid = nodeMap >= 0
    rows, cols = np.nonzero(valid)
    # Halving is exact in binary floating point, so hu + hv in float32
    # equals generate_edges' float32 mean of the two cells.
    halfRes = (r[valid].astype(np.float32) * np.float32(0.5))
    return rows.astype(np.int64), cols.astype(np.int64), halfRes


#%%
# Binary min-heap on parallel arrays (distance, node), lazy deletion
@njit(inline='always')
def _heap_push(keys, vals, size, key, val):
    i = size
    keys[i] = key
    vals[i] = val
    while i > 0:
        parent = (i - 1) >> 1
        if keys[parent] <= keys[i]:
            break
        keys[parent], keys[i] = keys[i], keys[parent]
        vals[parent], vals[i] = vals[i], vals[parent]
        i = parent
    return size + 1


@njit(inline='always')
def _heap_pop(keys, vals, size):
    key = keys[0]
    val = vals[0]
    size -= 1
    keys[0] = keys[size]
    vals[0] = vals[size]
    i = 0
    while True:
        child = 2 * i + 1
        if child >= size:
            break
        if child + 1 < size and keys[child + 1] < keys[child]:
            child += 1
        if keys[i] <= keys[child]:
            break
        keys[child], keys[i] = keys[i], keys[child]
        vals[child], vals[i] = vals[i], vals[child]
        i = child
    return key, val, size


@njit(cache=True)
def _grow_float(a):
    b = np.empty(2 * a.shape[0], dtype=a.dtype)
    b[:a.shape[0]] = a
    return b


@njit(cache=True)
def _grow_int(a):
    b = np.empty(2 * a.shape[0], dtype=a.dtype)
    b[:a.shape[0]] = a
    return b


#%%
# Single-source search
@njit(cache=True)
def _search(src, nodeMap, nodeRows, nodeCols, halfRes, cellSize, maxDist,
            isTarget, nTargets, dist, heapK, heapV, touched):
    """
    Dijkstra from node src, out to maxDist (inclusive).

    dist must be all inf on entry. On return dist holds the final
    distance of every node in touched[:nTouched]; the caller reads them
    and then resets them to inf. Returns (nTouched, heapK, heapV,
    touched), the arrays being replaced when they had to grow.

    If nTargets > 0, the search stops as soon as the nTargets nodes
    flagged in isTarget are all settled. Only those nodes' distances are
    then final. Otherwise the heap is run until empty and every touched
    node is settled.
    """
    nRows, nCols = nodeMap.shape
    dist[src] = 0.0
    touched[0] = src
    nTouched = 1
    nFound = 0
    size = _heap_push(heapK, heapV, 0, 0.0, src)
    while size > 0:
        d, u, size = _heap_pop(heapK, heapV, size)
        if d > dist[u]:
            continue  # stale entry
        if nTargets > 0 and isTarget[u]:
            nFound += 1
            if nFound == nTargets:
                break
        r = nodeRows[u]
        c = nodeCols[u]
        hu = halfRes[u]
        for k in range(8):
            rr = r + _DR[k]
            cc = c + _DC[k]
            if rr < 0 or rr >= nRows or cc < 0 or cc >= nCols:
                continue
            v = nodeMap[rr, cc]
            if v < 0:
                continue
            # Same operations, in the same order, as generate_edges
            w = np.float64(hu + halfRes[v]) * cellSize
            if k >= 4:
                w = w * _SQRT2
            nd = d + w
            if nd > maxDist or nd >= dist[v]:
                continue
            if dist[v] == np.inf:
                if nTouched == touched.shape[0]:
                    touched = _grow_int(touched)
                touched[nTouched] = v
                nTouched += 1
            dist[v] = nd
            if size == heapK.shape[0]:
                heapK = _grow_float(heapK)
                heapV = _grow_int(heapV)
            size = _heap_push(heapK, heapV, size, nd, v)
    return nTouched, heapK, heapV, touched


#%%
# Cumulative resistant kernels
@njit(inline='always')
def _kernel(d, shape, dThreshold, kCut):
    """
    Kernel value at cost distance d, computed with the same operations
    as crk.py, including its cutoff tests. Returns 0 beyond the cutoff.
    """
    if shape == 0:  # linear
        k = 1 - (1 / dThreshold) * d
        if k < 0:
            k = 0.0
    elif shape == 1:  # inverse
        k = 1 / (d + 1)
        if k < kCut:
            k = 0.0
    elif shape == 2:  # inversesquare
        k = 1 / (d**2 + 1)
        if k < kCut:
            k = 0.0
    else:  # gaussian
        dispScale = dThreshold / 4
        k = np.exp(-1 * ((d**2) / (2 * (dispScale**2))))
        if k < kCut:
            k = 0.0
    return k


@njit(cache=True)
def _crk_thread(t, nThreads, nodeMap, nodeRows, nodeCols, halfRes, cellSize,
                maxDist, sources, shape, dThreshold, kCut, volConst, acc):
    """Kernels of sources t, t + nThreads, ... summed into acc."""
    dist = np.full(halfRes.shape[0], np.inf)
    heapK = np.empty(1024, dtype=np.float64)
    heapV = np.empty(1024, dtype=np.int64)
    touched = np.empty(1024, dtype=np.int64)
    noTargets = np.zeros(1, dtype=np.bool_)
    for s in range(t, sources.shape[0], nThreads):
        nTouched, heapK, heapV, touched = _search(
            sources[s], nodeMap, nodeRows, nodeCols, halfRes, cellSize,
            maxDist, noTargets, 0, dist, heapK, heapV, touched)
        for i in range(nTouched):
            v = touched[i]
            k = _kernel(dist[v], shape, dThreshold, kCut)
            if k > 0:
                acc[v] += k * volConst
            dist[v] = np.inf


@njit(parallel=True, cache=True)
def _crk(nodeMap, nodeRows, nodeCols, halfRes, cellSize, maxDist, sources,
         shape, dThreshold, kCut, volConst, nThreads):
    acc = np.zeros((nThreads, halfRes.shape[0]))
    for t in prange(nThreads):
        _crk_thread(t, nThreads, nodeMap, nodeRows, nodeCols, halfRes,
                    cellSize, maxDist, sources, shape, dThreshold, kCut,
                    volConst, acc[t])
    total = np.zeros(halfRes.shape[0])
    for t in range(nThreads):
        total += acc[t]
    return total


#%%
# Distances from sources to every node
@njit(cache=True)
def _dist_thread(t, nThreads, nodeMap, nodeRows, nodeCols, halfRes, cellSize,
                 maxDist, sources, out):
    dist = np.full(halfRes.shape[0], np.inf)
    heapK = np.empty(1024, dtype=np.float64)
    heapV = np.empty(1024, dtype=np.int64)
    touched = np.empty(1024, dtype=np.int64)
    noTargets = np.zeros(1, dtype=np.bool_)
    for s in range(t, sources.shape[0], nThreads):
        nTouched, heapK, heapV, touched = _search(
            sources[s], nodeMap, nodeRows, nodeCols, halfRes, cellSize,
            maxDist, noTargets, 0, dist, heapK, heapV, touched)
        for i in range(nTouched):
            v = touched[i]
            out[s, v] = dist[v]
            dist[v] = np.inf


@njit(parallel=True, cache=True)
def _dist(nodeMap, nodeRows, nodeCols, halfRes, cellSize, maxDist, sources,
          nThreads):
    out = np.full((sources.shape[0], halfRes.shape[0]), np.inf)
    for t in prange(nThreads):
        _dist_thread(t, nThreads, nodeMap, nodeRows, nodeCols, halfRes,
                     cellSize, maxDist, sources, out)
    return out


def cost_distance_grid(r, nodeMap, sources, cellSize, maxDist=np.inf, nThreads=1):
    """
    Cost distance from each source to every node, the grid counterpart
    of nk.distance.SPSP(nkG, sources).getDistances(asarray=True).

    Returns a (sources, nodes) float64 array. Nodes that are unreachable,
    or farther than maxDist, are inf (Networkit gives unreachable nodes
    the largest float64 instead).
    """
    nodeRows, nodeCols, halfRes = _node_arrays(r, nodeMap)
    sources = np.ascontiguousarray(sources, dtype=np.int64)
    if len(sources) == 0:
        return np.full((0, halfRes.shape[0]), np.inf)
    nThreads = _set_threads(nThreads, len(sources))
    return _dist(nodeMap, nodeRows, nodeCols, halfRes, float(cellSize),
                 float(maxDist), sources, nThreads)


#%%
# Distances between sources
@njit(cache=True)
def _matrix_thread(t, nThreads, nodeMap, nodeRows, nodeCols, halfRes, cellSize,
                   maxDist, sources, isTarget, out):
    dist = np.full(halfRes.shape[0], np.inf)
    heapK = np.empty(1024, dtype=np.float64)
    heapV = np.empty(1024, dtype=np.int64)
    touched = np.empty(1024, dtype=np.int64)
    nSources = sources.shape[0]
    for s in range(t, nSources, nThreads):
        nTouched, heapK, heapV, touched = _search(
            sources[s], nodeMap, nodeRows, nodeCols, halfRes, cellSize,
            maxDist, isTarget, nSources, dist, heapK, heapV, touched)
        # Targets are settled, or unreached (inf)
        for j in range(nSources):
            out[s, j] = dist[sources[j]]
        for i in range(nTouched):
            dist[touched[i]] = np.inf


@njit(parallel=True, cache=True)
def _matrix(nodeMap, nodeRows, nodeCols, halfRes, cellSize, maxDist, sources,
            isTarget, nThreads):
    out = np.full((sources.shape[0], sources.shape[0]), np.inf)
    for t in prange(nThreads):
        _matrix_thread(t, nThreads, nodeMap, nodeRows, nodeCols, halfRes,
                       cellSize, maxDist, sources, isTarget, out)
    return out


def cost_distance_matrix_grid(r, nodeMap, sources, cellSize, maxDist=np.inf, nThreads=1):
    """
    Cost distance between every pair of sources, the grid counterpart of
    nk.distance.SPSP(nkG, sources, sources).getDistances(asarray=True).

    Each search stops once all the sources are settled, or at maxDist.
    Pairs that are unreachable, or farther apart than maxDist, are inf.
    """
    nodeRows, nodeCols, halfRes = _node_arrays(r, nodeMap)
    sources = np.ascontiguousarray(sources, dtype=np.int64)
    if len(np.unique(sources)) != len(sources):
        raise ValueError('Sources should be unique.')
    if len(sources) == 0:
        return np.full((0, 0), np.inf)
    isTarget = np.zeros(halfRes.shape[0], dtype=np.bool_)
    isTarget[sources] = True
    nThreads = _set_threads(nThreads, len(sources))
    return _matrix(nodeMap, nodeRows, nodeCols, halfRes, float(cellSize),
                   float(maxDist), sources, isTarget, nThreads)


def _set_threads(nThreads, nSources):
    nThreads = max(1, min(int(nThreads), nb.config.NUMBA_NUM_THREADS))
    nb.set_num_threads(nThreads)
    return max(1, min(nThreads, nSources))


def crk_grid(r, nodeMap, sources, cellSize, dThreshold, tForm,
             tkv='no', kvol=1, nThreads=1):
    """
    Cumulative resistant kernel surface, as crk.py computes it.

    Parameters
    ----------
    r : 2d numpy array
        Resistance grid (float32), after cf.checkNoData and cf.checkRasterVals.
    nodeMap : 2d int64 array
        From grid_nodes(r).
    sources : list or array of int
        Node ids of the (unique) source cells.
    cellSize : float
        Cell width in map units.
    dThreshold : float
        Distance threshold in cost distance units.
    tForm : str
        Kernel shape: linear, inverse, inversesquare or gaussian.
    tkv : str
        'yes' to apply the kernel volume transform.
    kvol : float
        Kernel volume, used when tkv is 'yes'.
    nThreads : int
        Number of threads.

    Returns
    -------
    ksum : 1d float64 array
        Summed kernel value of each node (zero where no kernel reaches).
    """
    if tForm not in KERNEL_SHAPES:
        raise ValueError('Kernel shape should be one of ' + ', '.join(KERNEL_SHAPES))
    shape = KERNEL_SHAPES[tForm]
    dThreshold = float(dThreshold)
    # Kernel cutoff value and the matching search radius. The radius has
    # a small margin; crk.py's own cutoff test is then applied exactly in
    # _kernel(), so cells just past the radius would have contributed 0.
    margin = 1 + 1e-9
    if shape == 0:
        kCut = 0.0
        maxDist = dThreshold * margin
    elif shape == 1:
        kCut = 1 / (dThreshold + 1)
        maxDist = dThreshold * margin
    elif shape == 2:
        # crk.py compares 1/(d**2 + 1) to 1/(dThreshold + 1), so the
        # inversesquare kernel reaches d = sqrt(dThreshold)
        kCut = 1 / (dThreshold + 1)
        maxDist = np.sqrt(dThreshold) * margin
    else:
        dispScale = dThreshold / 4
        kCut = float(np.exp(-1 * ((dThreshold**2) / (2 * (dispScale**2)))))
        maxDist = dThreshold * margin
    volConst = 1.0
    if tkv == 'yes':
        volConst = float(kvol * 3 / (np.pi * dThreshold**2))

    nodeRows, nodeCols, halfRes = _node_arrays(r, nodeMap)
    sources = np.ascontiguousarray(sources, dtype=np.int64)
    if len(sources) == 0:
        return np.zeros(halfRes.shape[0])
    nThreads = _set_threads(nThreads, len(sources))
    return _crk(nodeMap, nodeRows, nodeCols, halfRes, float(cellSize),
                float(maxDist), sources, shape, dThreshold, float(kCut),
                volConst, nThreads)
