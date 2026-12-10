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

Least cost corridors (lcc_grid) and kernels (crk_windowed) use a
windowed form of the search that works on raster windows rather than
node ids: sources are split into blocks of nearby points and each
block's distances or kernels are kept only on a window around it, sized
so that peak memory fits a budget.
"""

import time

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
# 4-ary min-heap on parallel arrays (distance, node), lazy deletion.
# Dijkstra's final distances do not depend on the order in which equal
# keys leave the heap, so the heap's shape does not change results.
@njit(inline='always')
def _heap_push(keys, vals, size, key, val):
    i = size
    while i > 0:
        parent = (i - 1) >> 2
        if keys[parent] <= key:
            break
        keys[i] = keys[parent]
        vals[i] = vals[parent]
        i = parent
    keys[i] = key
    vals[i] = val
    return size + 1


@njit(inline='always')
def _heap_pop(keys, vals, size):
    key = keys[0]
    val = vals[0]
    size -= 1
    lastK = keys[size]
    lastV = vals[size]
    i = 0
    while True:
        child = 4 * i + 1
        if child >= size:
            break
        m = child
        mk = keys[child]
        end = min(child + 4, size)
        for j in range(child + 1, end):
            if keys[j] < mk:
                m = j
                mk = keys[j]
        if lastK <= mk:
            break
        keys[i] = mk
        vals[i] = vals[m]
        i = m
    keys[i] = lastK
    vals[i] = lastV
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
            isTarget, nTargets, dist, heapK, heapV, touched, h, pBound):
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

    If pBound is finite, nodes with distance + h > pBound are not
    entered (pruning; h has one value per node).
    """
    seeds = np.empty(1, dtype=np.int64)
    seeds[0] = src
    return _search_seeds(seeds, nodeMap, nodeRows, nodeCols, halfRes, cellSize, maxDist,
                         isTarget, nTargets, dist, heapK, heapV, touched, h, pBound)


@njit(cache=True)
def _search_seeds(seeds, nodeMap, nodeRows, nodeCols, halfRes, cellSize, maxDist,
                  isTarget, nTargets, dist, heapK, heapV, touched, h, pBound):
    """
    Dijkstra from all the (unique) nodes in seeds at once, each at
    distance 0, so each node gets its distance to the nearest seed.
    Otherwise as _search().
    """
    nRows, nCols = nodeMap.shape
    prune = pBound < np.inf
    nTouched = 0
    size = 0
    for s in seeds:
        dist[s] = 0.0
        if nTouched == touched.shape[0]:
            touched = _grow_int(touched)
        touched[nTouched] = s
        nTouched += 1
        if size == heapK.shape[0]:
            heapK = _grow_float(heapK)
            heapV = _grow_int(heapV)
        size = _heap_push(heapK, heapV, size, 0.0, s)
    nFound = 0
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
        edge = r == 0 or r == nRows - 1 or c == 0 or c == nCols - 1
        for k in range(8):
            rr = r + _DR[k]
            cc = c + _DC[k]
            if edge and (rr < 0 or rr >= nRows or cc < 0 or cc >= nCols):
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
            if prune and nd + h[v] > pBound:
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
    noH = np.zeros(1)
    for s in range(t, sources.shape[0], nThreads):
        nTouched, heapK, heapV, touched = _search(
            sources[s], nodeMap, nodeRows, nodeCols, halfRes, cellSize,
            maxDist, noTargets, 0, dist, heapK, heapV, touched, noH, np.inf)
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
    noH = np.zeros(1)
    for s in range(t, sources.shape[0], nThreads):
        nTouched, heapK, heapV, touched = _search(
            sources[s], nodeMap, nodeRows, nodeCols, halfRes, cellSize,
            maxDist, noTargets, 0, dist, heapK, heapV, touched, noH, np.inf)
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


class SeedSearch:
    """
    Repeated searches on one grid from groups of cells (seeds), each
    giving every node its cost distance to the nearest seed: the same
    as the minimum over the seeds of cost_distance_grid(), with one
    search. Work arrays are kept between searches.
    """

    def __init__(self, r, cellSize):
        r = np.ascontiguousarray(r, dtype=np.float32)
        self.nodeMap, self.nodeids = grid_nodes(r)
        self.nodeRows, self.nodeCols, self.halfRes = _node_arrays(r, self.nodeMap)
        self.cellSize = float(cellSize)
        n = self.halfRes.shape[0]
        self.dist = np.full(n, np.inf)
        self.isTarget = np.zeros(n, dtype=np.bool_)
        self.heapK = np.empty(1024, dtype=np.float64)
        self.heapV = np.empty(1024, dtype=np.int64)
        self.touched = np.empty(1024, dtype=np.int64)
        self._noH = np.zeros(1)

    def nodes(self, rows, cols):
        """Node ids of the valid cells among rows, cols (others dropped)."""
        n = self.nodeMap[rows, cols]
        return np.ascontiguousarray(n[n >= 0], dtype=np.int64)

    def _run(self, seeds, maxDist, nTargets):
        nT, self.heapK, self.heapV, self.touched = _search_seeds(
            np.ascontiguousarray(seeds, dtype=np.int64), self.nodeMap, self.nodeRows,
            self.nodeCols, self.halfRes, self.cellSize, float(maxDist), self.isTarget,
            nTargets, self.dist, self.heapK, self.heapV, self.touched, self._noH, np.inf)
        nodes = self.touched[:nT].copy()
        d = self.dist[nodes]
        self.dist[nodes] = np.inf
        return nodes, d

    def distances(self, seeds, maxDist=np.inf):
        """Nodes within maxDist (inclusive) of the nearest seed, and
        their distances."""
        return self._run(seeds, maxDist, 0)

    def nearest(self, seeds, targets):
        """Least cost distance from the seeds to the nearest target
        (inf if none is reachable). Stops when the first target is
        settled."""
        targets = np.asarray(targets, dtype=np.int64)
        self.isTarget[targets] = True
        try:
            nodes, d = self._run(seeds, np.inf, 1)
        finally:
            self.isTarget[targets] = False
        reached = np.isin(nodes, targets)
        return float(d[reached].min()) if reached.any() else np.inf


#%%
# Distances between sources
@njit(cache=True)
def _matrix_thread(t, nThreads, nodeMap, nodeRows, nodeCols, halfRes, cellSize,
                   maxDist, sources, isTarget, out):
    dist = np.full(halfRes.shape[0], np.inf)
    heapK = np.empty(1024, dtype=np.float64)
    heapV = np.empty(1024, dtype=np.int64)
    touched = np.empty(1024, dtype=np.int64)
    noH = np.zeros(1)
    nSources = sources.shape[0]
    for s in range(t, nSources, nThreads):
        nTouched, heapK, heapV, touched = _search(
            sources[s], nodeMap, nodeRows, nodeCols, halfRes, cellSize,
            maxDist, isTarget, nSources, dist, heapK, heapV, touched, noH, np.inf)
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


def _kernel_params(tForm, dThreshold, tkv, kvol):
    """
    Kernel shape code, threshold, cutoff value, search radius and volume
    constant for crk.py's kernel settings.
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
    return shape, dThreshold, float(kCut), float(maxDist), volConst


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
    shape, dThreshold, kCut, maxDist, volConst = _kernel_params(tForm, dThreshold,
                                                               tkv, kvol)
    nodeRows, nodeCols, halfRes = _node_arrays(r, nodeMap)
    sources = np.ascontiguousarray(sources, dtype=np.int64)
    if len(sources) == 0:
        return np.zeros(halfRes.shape[0])
    nThreads = _set_threads(nThreads, len(sources))
    return _crk(nodeMap, nodeRows, nodeCols, halfRes, float(cellSize),
                float(maxDist), sources, shape, dThreshold, float(kCut),
                volConst, nThreads)


#%%
# Windowed search: lcc in blocks of nearby sources
#
# Searches here run on a window of the raster. Edge costs are computed
# exactly as on the full raster, so distances are the same for every
# cell whose shortest path stays inside the window. Block distances
# (window_distances) are stored per valid cell of the window; the source
# to source matrix (_wsearch) keeps a dense window per thread, with cell
# v of a window with nCols columns at row v // nCols, column v % nCols.
@njit(cache=True)
def _wsearch(sr, sc, rw, cellSize, maxDist, tMap, tr0, tc0, nTargets,
             dist, heapK, heapV, touched):
    """
    Dijkstra from window cell (sr, sc), out to maxDist (inclusive).

    dist (window cells, flat) must be inf where the search may reach.
    Returns (nTouched, heapK, heapV, touched) as _search() does.

    Early stop: if nTargets > 0, the search stops once nTargets cells
    with tMap[tr0 + row, tc0 + col] >= 0 are settled.
    """
    nRows, nCols = rw.shape
    half = np.float32(0.5)
    src = sr * nCols + sc
    dist[src] = 0.0
    touched[0] = src
    nTouched = 1
    nFound = 0
    size = _heap_push(heapK, heapV, 0, 0.0, src)
    while size > 0:
        d, u, size = _heap_pop(heapK, heapV, size)
        if d > dist[u]:
            continue  # stale entry
        r = u // nCols
        c = u - r * nCols
        if nTargets > 0 and tMap[tr0 + r, tc0 + c] >= 0:
            nFound += 1
            if nFound == nTargets:
                break
        # Halving is exact, so hu + hv is generate_edges' float32 mean
        hu = rw[r, c] * half
        edge = r == 0 or r == nRows - 1 or c == 0 or c == nCols - 1
        for k in range(8):
            rr = r + _DR[k]
            cc = c + _DC[k]
            if edge and (rr < 0 or rr >= nRows or cc < 0 or cc >= nCols):
                continue
            rv = rw[rr, cc]
            if not rv >= 1:
                continue
            w = np.float64(hu + rv * half) * cellSize
            if k >= 4:
                w = w * _SQRT2
            nd = d + w
            v = rr * nCols + cc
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


class Window:
    """
    A window of the raster, rows r0:r1 and columns c0:c1, with its valid
    cells numbered row by row (nodes). Block distances are stored per
    node, so nodata cells in the window take no memory.
    """
    def __init__(self, r, r0, r1, c0, c1):
        self.r0, self.r1, self.c0, self.c1 = r0, r1, c0, c1
        rw = r[r0:r1, c0:c1]
        self.nodeMap, _ = grid_nodes(rw)
        self.nodeRows, self.nodeCols, self.halfRes = _node_arrays(rw, self.nodeMap)
        # First node of each window row (nodes are numbered row by row)
        self.rowStart = np.searchsorted(self.nodeRows, np.arange(r1 - r0 + 1))
        self.nNodes = len(self.halfRes)

    def nodes(self, rows, cols):
        """Node ids of raster cells (rows, cols), -1 if invalid or outside."""
        rows = np.asarray(rows) - self.r0
        cols = np.asarray(cols) - self.c0
        inside = ((rows >= 0) & (rows < self.r1 - self.r0) &
                  (cols >= 0) & (cols < self.c1 - self.c0))
        out = np.full(rows.shape, -1, dtype=np.int64)
        out[inside] = self.nodeMap[rows[inside], cols[inside]]
        return out


@njit(cache=True)
def _wdist_thread(t, nThreads, nodeMap, nodeRows, nodeCols, halfRes, cellSize,
                  maxDist, sources, h, pBounds, out, edges, boxes):
    heapK = np.empty(1024, dtype=np.float64)
    heapV = np.empty(1024, dtype=np.int64)
    touched = np.empty(1024, dtype=np.int64)
    noTargets = np.zeros(1, dtype=np.bool_)
    for s in range(t, sources.shape[0], nThreads):
        # The output row is the search's distance array, filled with inf
        # here so that each thread first touches its own rows
        out[s, :] = np.inf
        nTouched, heapK, heapV, touched = _search(
            sources[s], nodeMap, nodeRows, nodeCols, halfRes, cellSize,
            maxDist, noTargets, 0, out[s], heapK, heapV, touched, h, pBounds[s])
        if boxes.shape[0] > 0:
            # The nodes the search reached are the ones it touched
            _level_boxes(out[s], touched, nTouched, nodeRows, nodeCols, edges, boxes[s])


@njit(parallel=True, cache=True)
def _wdist(nodeMap, nodeRows, nodeCols, halfRes, cellSize, maxDist, sources,
           h, pBounds, nThreads, edges, withBoxes):
    out = np.empty((sources.shape[0], halfRes.shape[0]))
    boxes = np.empty((sources.shape[0] if withBoxes else 0, edges.shape[0], 4), dtype=np.int64)
    for t in prange(nThreads):
        _wdist_thread(t, nThreads, nodeMap, nodeRows, nodeCols, halfRes,
                      cellSize, maxDist, sources, h, pBounds, out, edges, boxes)
    return out, boxes


def window_distances(win, sources, cellSize, maxDist, h=None, pBounds=None,
                     nThreads=1, edges=None):
    """
    Cost distance from sources (node ids of Window win) to every node of
    the window. Returns a (sources, window nodes) float64 array, inf
    where unreached or beyond maxDist.

    With h (one value per window node) and pBounds (one per source), a
    source's search does not enter nodes where distance + h > its bound
    (pruning).

    With level edges, also returns each search's reach boxes, as
    _reach_boxes(D, win.nodeRows, win.nodeCols, edges) gives them.
    """
    sources = np.ascontiguousarray(sources, dtype=np.int64)
    if h is None:
        h = np.zeros(1)
        pBounds = np.full(len(sources), np.inf)
    pBounds = np.ascontiguousarray(pBounds, dtype=np.float64)
    nThreads = _set_threads(nThreads, max(len(sources), 1))
    E = np.array([np.inf]) if edges is None else np.ascontiguousarray(edges, dtype=np.float64)
    D, boxes = _wdist(win.nodeMap, win.nodeRows, win.nodeCols, win.halfRes,
                      float(cellSize), float(maxDist), sources, h, pBounds, nThreads,
                      E, edges is not None)
    return D if edges is None else (D, boxes)


@njit(cache=True)
def _wmatrix_thread(t, nThreads, r, fromR, fromC, srcR, srcC, cellSize, maxDist,
                    margin, srcMap, out):
    nRows, nCols = r.shape
    n = srcR.shape[0]
    if margin < 0:
        wh, ww = nRows, nCols
    else:
        wh = min(nRows, 2 * margin + 1)
        ww = min(nCols, 2 * margin + 1)
    dist = np.full(wh * ww, np.inf)
    heapK = np.empty(1024, dtype=np.float64)
    heapV = np.empty(1024, dtype=np.int64)
    touched = np.empty(1024, dtype=np.int64)
    for s in range(t, fromR.shape[0], nThreads):
        if margin < 0:
            r0, r1, c0, c1 = 0, nRows, 0, nCols
        else:
            r0 = max(0, fromR[s] - margin)
            r1 = min(nRows, fromR[s] + margin + 1)
            c0 = max(0, fromC[s] - margin)
            c1 = min(nCols, fromC[s] + margin + 1)
        rw = r[r0:r1, c0:c1]
        wc = c1 - c0
        nIn = 0
        for j in range(n):
            if srcR[j] >= r0 and srcR[j] < r1 and srcC[j] >= c0 and srcC[j] < c1:
                nIn += 1
        nTouched, heapK, heapV, touched = _wsearch(
            fromR[s] - r0, fromC[s] - c0, rw, cellSize, maxDist, srcMap, r0, c0,
            nIn, dist, heapK, heapV, touched)
        # Targets are settled, or unreached (inf)
        for j in range(n):
            if srcR[j] >= r0 and srcR[j] < r1 and srcC[j] >= c0 and srcC[j] < c1:
                out[s, j] = dist[(srcR[j] - r0) * wc + srcC[j] - c0]
        for i in range(nTouched):
            dist[touched[i]] = np.inf


@njit(parallel=True, cache=True)
def _wmatrix(r, fromR, fromC, srcR, srcC, cellSize, maxDist, margin, srcMap, nThreads):
    out = np.full((fromR.shape[0], srcR.shape[0]), np.inf)
    for t in prange(nThreads):
        _wmatrix_thread(t, nThreads, r, fromR, fromC, srcR, srcC, cellSize, maxDist,
                        margin, srcMap, out)
    return out


def _margin(maxDist, cellSize):
    """Window margin in cells for a search bound; -1 means the whole raster.
    Resistance >= 1, so a path costs at least its straight-line length."""
    if not np.isfinite(maxDist):
        return -1
    return int(np.ceil(maxDist / cellSize)) + 1


def cost_distance_matrix_window(r, srcRows, srcCols, cellSize, maxDist=np.inf,
                                nThreads=1):
    """
    Cost distance between every pair of sources, given as raster rows and
    columns. Gives the same values as cost_distance_matrix_grid(), but
    each search keeps only a window of maxDist around its source, so no
    full-raster arrays are made. Pairs farther apart than maxDist, or
    unreachable, are inf.
    """
    return target_distances_window(r, srcRows, srcCols, srcRows, srcCols, cellSize,
                                   maxDist, nThreads)


def target_distances_window(r, fromRows, fromCols, tgtRows, tgtCols, cellSize,
                            maxDist=np.inf, nThreads=1):
    """
    Cost distance from each of the sources (fromRows, fromCols) to each
    target (tgtRows, tgtCols), as cost_distance_matrix_window() computes
    it: each search runs on the window of maxDist around its source,
    clipped to r. Returns a (sources, targets) array, inf where farther
    than maxDist, unreachable or outside the source's window.

    r may be a window of a larger raster, if every source's window
    clipped to the raster lies inside it; distances are then the same.
    """
    fromR = np.ascontiguousarray(fromRows, dtype=np.int64)
    fromC = np.ascontiguousarray(fromCols, dtype=np.int64)
    srcR = np.ascontiguousarray(tgtRows, dtype=np.int64)
    srcC = np.ascontiguousarray(tgtCols, dtype=np.int64)
    n = len(srcR)
    if len(fromR) == 0 or n == 0:
        return np.full((len(fromR), n), np.inf)
    srcMap = np.full(r.shape, -1, dtype=np.int64)
    srcMap[srcR, srcC] = np.arange(n)
    if np.count_nonzero(srcMap >= 0) != n:
        raise ValueError('Targets should be unique.')
    nThreads = _set_threads(nThreads, len(fromR))
    return _wmatrix(np.ascontiguousarray(r, dtype=np.float32), fromR, fromC, srcR, srcC,
                    float(cellSize), float(maxDist), _margin(maxDist, cellSize),
                    srcMap, nThreads)


def lcc_pairs(dmat, dThreshold):
    """
    Source pairs for corridors, as lcc.py's threshold step and
    cf.sourceTargetPairs() pick them: (i, j) with i < j where either
    direction's distance is > 0 and <= dThreshold (any finite distance
    when dThreshold <= 0). Returns an (n, 2) int64 array sorted by i, j.
    """
    if dThreshold > 0:
        ok = (dmat > 0) & (dmat <= dThreshold)
    else:
        ok = (dmat > 0) & np.isfinite(dmat)
    ok = ok | ok.T
    return np.argwhere(np.triu(ok, 1)).astype(np.int64)


# Largest block-by-target distance array a pair search block may make
# (if the block has more sources than threads)
PAIR_MATRIX_BYTES = 2**28


def source_window(margin, shape):
    """Cells in one source's search window."""
    if margin < 0:
        return shape[0] * shape[1]
    return min(shape[0], 2 * margin + 1) * min(shape[1], 2 * margin + 1)


def pair_need(rows, cols, b, w, srcW, nThreads):
    """
    Memory for a block of pair searches (block_pairs()): the window
    (4 bytes a cell) and target map (8), each thread's search (about 32
    bytes a source window cell), and the distances from the block's
    sources to the targets in the window (8 bytes each).
    """
    r0, r1, c0, c1 = w
    nT = int(np.count_nonzero((rows >= r0) & (rows < r1) & (cols >= c0) & (cols < c1)))
    return 12 * (r1 - r0) * (c1 - c0) + 32 * nThreads * srcW + 8 * len(b) * nT


def split_blocks(rows, cols, idx, cap, margin, shape, availBytes, needOf):
    """
    Split sources idx into kd blocks of at most cap, then split blocks in
    two until needOf(block, window) fits availBytes. Returns the blocks
    (in kd order), their windows and needs; a single source that doesn't
    fit is kept, so callers check the needs.
    """
    todo = kd_blocks(rows, cols, idx, cap)[::-1]
    blocks, wins, needs = [], [], []
    while todo:
        b = todo.pop()
        w = _block_window(rows, cols, b, margin, shape)
        need = needOf(b, w)
        if need > availBytes and len(b) > 1:
            # Look at the halves next, keeping kd order
            todo.extend(kd_blocks(rows, cols, b, -(-len(b) // 2))[::-1])
            continue
        blocks.append(b)
        wins.append(w)
        needs.append(need)
    return blocks, np.array(wins, dtype=np.int64).reshape(-1, 4), np.array(needs, dtype=float)


def block_pairs(win, r0, c0, rows, cols, b, cellSize, dThreshold, nThreads=1):
    """
    Pairs found by searching from block b's sources on win, a window of
    the raster with top left cell (r0, c0) that holds each of their
    search windows: (i, j), i < j, where j is in the window and
    0 < d(i -> j) <= dThreshold (any finite distance if dThreshold <= 0),
    as lcc_pairs() picks them. Returns the pairs (sorted, unique) and the
    number of targets in the window.
    """
    rows = np.asarray(rows, dtype=np.int64)
    cols = np.asarray(cols, dtype=np.int64)
    b = np.asarray(b, dtype=np.int64)
    h, w = win.shape
    tgt = np.flatnonzero((rows >= r0) & (rows < r0 + h) & (cols >= c0) & (cols < c0 + w))
    maxDist = dThreshold if dThreshold > 0 else np.inf
    D = target_distances_window(win, rows[b] - r0, cols[b] - c0, rows[tgt] - r0,
                                cols[tgt] - c0, cellSize, maxDist, nThreads)
    if dThreshold > 0:
        ok = (D > 0) & (D <= dThreshold)
    else:
        ok = (D > 0) & np.isfinite(D)
    del D
    ii, jj = np.nonzero(ok)
    gi, gj = b[ii], tgt[jj]
    pr = np.unique(np.column_stack([np.minimum(gi, gj), np.maximum(gi, gj)]), axis=0)
    return pr.astype(np.int64).reshape(-1, 2), len(tgt)


def lcc_pairs_window(r, srcRows, srcCols, cellSize, dThreshold, memGB=8, nThreads=1,
                     verbose=True):
    """
    Source pairs for corridors, the same as
    lcc_pairs(cost_distance_matrix_window(...), dThreshold), without the
    sources x sources matrix.

    Sources are searched in kd blocks of nearby sources. Each block reads
    the window that holds its sources' search windows, and keeps
    distances only to the sources inside it. Blocks are split until each
    fits the memory left from memGB after the raster, and until its
    distance array is at most PAIR_MATRIX_BYTES (unless it has no more
    sources than threads). Returns an (n, 2) int64 array sorted by i, j.
    The pairs themselves (16 bytes each, twice while they are combined)
    are outside the budget.
    """
    tic = time.perf_counter()
    rows = np.asarray(srcRows, dtype=np.int64)
    cols = np.asarray(srcCols, dtype=np.int64)
    n = len(rows)
    if n == 0:
        return np.zeros((0, 2), dtype=np.int64)
    r = np.ascontiguousarray(r, dtype=np.float32)
    shape = r.shape
    margin = _margin(dThreshold if dThreshold > 0 else np.inf, cellSize)
    srcW = source_window(margin, shape)
    nThreads = max(1, int(nThreads))
    fixed = r.nbytes + 64 * n
    avail = memGB * 2**30 - fixed
    if avail <= 0:
        raise MemoryError(f'The raster alone needs {fixed / 2**30:.2f} GB, more than the '
                          f'{memGB} GB budget.')

    def needOf(b, w):
        r0, r1, c0, c1 = w
        nT = int(np.count_nonzero((rows >= r0) & (rows < r1) & (cols >= c0) & (cols < c1)))
        if len(b) > nThreads and 8 * len(b) * nT > PAIR_MATRIX_BYTES:
            return np.inf
        return pair_need(rows, cols, b, w, srcW, nThreads)

    blocks, wins, needs = split_blocks(rows, cols, np.arange(n), n, margin, shape, avail,
                                       needOf)
    if needs.max() > avail:
        raise MemoryError(f'Even one source per pair search block needs '
                          f'{(needs.max() + fixed) / 2**30:.2f} GB, more than the '
                          f'{memGB} GB budget.')
    if verbose:
        maxW = int(((wins[:, 1] - wins[:, 0]) * (wins[:, 3] - wins[:, 2])).max())
        print(f'Pair searches: {len(blocks)} block(s) of up to {max(map(len, blocks))} '
              f'sources; largest window {maxW:,} cells', flush=True)
    found = []
    for b, (r0, r1, c0, c1) in zip(blocks, wins):
        pr, _ = block_pairs(r[r0:r1, c0:c1], r0, c0, rows, cols, b, cellSize, dThreshold,
                            nThreads)
        found.append(pr)
    pairs = np.unique(np.concatenate(found), axis=0).reshape(-1, 2).astype(np.int64)
    if verbose:
        print(f'Pair searches took {time.perf_counter() - tic:.1f} s', flush=True)
    return pairs


def cross_pair_dist(dThreshold, cellSize):
    """
    Threshold and search bound for cross-group pairs (see
    lcc_cross_pairs_window()): (thr, maxDist), with maxDist past thr by
    the rounding bound between the two directions of a path; both inf
    without a threshold.

    lcc_pairs_window() keeps a pair when either direction's distance is
    within dThreshold. Edge costs are symmetric, so the two directions
    differ only by rounding: at most about 2 x (path edges) x 2^-53
    relative, and a path costs at least cellSize an edge.
    """
    thr = dThreshold if dThreshold > 0 else np.inf
    if not np.isfinite(thr):
        return thr, np.inf
    eps = max(1e-12, 4 * (thr / cellSize + 2) * 2.0**-53)
    return thr, thr * (1 + eps)


def cross_block_pairs(win, r0, c0, rows, cols, b, cross, cellSize, dThreshold, nThreads=1):
    """
    Searches from block b's sources (all in rows[:cross]) to the sources
    rows[cross:] inside win, a window of the raster with top left cell
    (r0, c0) holding each search window of cross_pair_dist()'s maxDist.
    Returns (pairs, near, number of targets): pairs (i, j) with
    0 < d(i -> j) <= dThreshold, and near ones, past dThreshold but
    within maxDist, for check_near_pairs().
    """
    rows = np.asarray(rows, dtype=np.int64)
    cols = np.asarray(cols, dtype=np.int64)
    b = np.asarray(b, dtype=np.int64)
    thr, maxDist = cross_pair_dist(dThreshold, cellSize)
    h, w = win.shape
    tgt = np.flatnonzero((np.arange(len(rows)) >= cross) & (rows >= r0) & (rows < r0 + h) &
                         (cols >= c0) & (cols < c0 + w))
    none = np.zeros((0, 2), dtype=np.int64)
    if len(tgt) == 0 or len(b) == 0:
        return none, none, 0
    D = target_distances_window(win, rows[b] - r0, cols[b] - c0, rows[tgt] - r0,
                                cols[tgt] - c0, cellSize, maxDist, nThreads)
    fin = np.isfinite(D)
    ii, jj = np.nonzero((D > 0) & (D <= thr) & fin)
    pairs = np.column_stack([b[ii], tgt[jj]]).astype(np.int64)
    ii, jj = np.nonzero((D > thr) & fin)
    near = np.column_stack([b[ii], tgt[jj]]).astype(np.int64)
    return pairs, near, len(tgt)


def check_near_pairs(readWindow, shape, rows, cols, near, cellSize, dThreshold, nThreads=1):
    """
    The near pairs (i, j) of cross_block_pairs() that are within
    dThreshold from j's end, searched on the window of dThreshold around
    j (readWindow(r0, r1, c0, c1) gives that part of the raster).
    """
    near = np.asarray(near, dtype=np.int64).reshape(-1, 2)
    keep = np.zeros(len(near), dtype=bool)
    thr, _ = cross_pair_dist(dThreshold, cellSize)
    margin = _margin(thr, cellSize)
    for j in np.unique(near[:, 1]):
        sel = np.flatnonzero(near[:, 1] == j)
        r0, r1, c0, c1 = _block_window(rows, cols, [j], margin, shape)
        a = near[sel, 0]
        inside = (rows[a] >= r0) & (rows[a] < r1) & (cols[a] >= c0) & (cols[a] < c1)
        if not inside.any():
            continue
        au, ai = np.unique(a[inside], return_inverse=True)
        D = target_distances_window(readWindow(r0, r1, c0, c1), rows[[j]] - r0,
                                    cols[[j]] - c0, rows[au] - r0, cols[au] - c0, cellSize,
                                    thr, nThreads)
        d = D[0, ai.ravel()]
        keep[sel[inside]] = (d > 0) & (d <= thr) & np.isfinite(d)
    return near[keep]


def lcc_cross_pairs_window(r, srcRows, srcCols, cross, cellSize, dThreshold, memGB=8,
                           nThreads=1, verbose=True):
    """
    The pairs of lcc_pairs_window() with one source in srcRows[:cross]
    and the other in srcRows[cross:], found by searching from the first
    group only (half the searches, for two lattices of similar size).

    A pair the first group finds past dThreshold but within the rounding
    bound of cross_pair_dist() is checked with a search from its other
    end (check_near_pairs()); one beyond the bound cannot be within
    dThreshold the other way. The pairs are therefore exactly those of
    lcc_pairs_window(), filtered to the two groups.
    """
    tic = time.perf_counter()
    rows = np.asarray(srcRows, dtype=np.int64)
    cols = np.asarray(srcCols, dtype=np.int64)
    n = len(rows)
    if cross <= 0 or cross >= n:
        return np.zeros((0, 2), dtype=np.int64)
    r = np.ascontiguousarray(r, dtype=np.float32)
    shape = r.shape
    _, maxDist = cross_pair_dist(dThreshold, cellSize)
    margin = _margin(maxDist, cellSize)
    srcW = source_window(margin, shape)
    nThreads = max(1, int(nThreads))
    fixed = r.nbytes + 64 * n
    avail = memGB * 2**30 - fixed
    if avail <= 0:
        raise MemoryError(f'The raster alone needs {fixed / 2**30:.2f} GB, more than the '
                          f'{memGB} GB budget.')

    def needOf(b, w):
        r0, r1, c0, c1 = w
        nT = int(np.count_nonzero((rows >= r0) & (rows < r1) & (cols >= c0) & (cols < c1)))
        if len(b) > nThreads and 8 * len(b) * nT > PAIR_MATRIX_BYTES:
            return np.inf
        return pair_need(rows, cols, b, w, srcW, nThreads)

    blocks, wins, needs = split_blocks(rows, cols, np.arange(cross), n, margin, shape, avail,
                                       needOf)
    if needs.max() > avail:
        raise MemoryError(f'Even one source per pair search block needs '
                          f'{(needs.max() + fixed) / 2**30:.2f} GB, more than the '
                          f'{memGB} GB budget.')
    found, near = [np.zeros((0, 2), dtype=np.int64)], [np.zeros((0, 2), dtype=np.int64)]
    for b, (r0, r1, c0, c1) in zip(blocks, wins):
        pr, nr, _ = cross_block_pairs(r[r0:r1, c0:c1], r0, c0, rows, cols, b, cross, cellSize,
                                      dThreshold, nThreads)
        found.append(pr)
        near.append(nr)
    near = np.concatenate(near)
    if len(near):
        found.append(check_near_pairs(lambda r0, r1, c0, c1: r[r0:r1, c0:c1], shape, rows,
                                      cols, near, cellSize, dThreshold, nThreads))
    pairs = np.unique(np.concatenate(found), axis=0).reshape(-1, 2).astype(np.int64)
    if verbose:
        print(f'Pair searches ({len(blocks)} block(s), {len(near)} pair(s) checked both ways) '
              f'took {time.perf_counter() - tic:.1f} s', flush=True)
    return pairs


@njit(parallel=True, cache=True)
def _row_min(D, rows):
    """Minimum over D[rows] for each column, without copying the rows."""
    out = np.full(D.shape[1], np.inf)
    for x in prange(D.shape[1]):
        m = np.inf
        for i in range(rows.shape[0]):
            v = D[rows[i], x]
            if v < m:
                m = v
        out[x] = m
    return out


# Number of distance levels in a search's reach boxes
BOX_LEVELS = 16


def box_edges(R):
    """Distance level edges for _reach_boxes(): BOX_LEVELS steps up to
    R, then inf (one level, inf, without a cutoff)."""
    if not np.isfinite(R):
        return np.array([np.inf])
    return np.r_[R * np.arange(1, BOX_LEVELS) / BOX_LEVELS, np.inf]


@njit(cache=True)
def _level_boxes(d, nodes, n, nodeRows, nodeCols, edges, out):
    """Reach boxes by level (see _reach_boxes) of distances d, looking at
    nodes[:n] (every node with finite d must be among them)."""
    nL = edges.shape[0]
    for l in range(nL):
        out[l, 0] = 2**62
        out[l, 1] = -1
        out[l, 2] = 2**62
        out[l, 3] = -1
    for i in range(n):
        v = nodes[i]
        if d[v] < np.inf:
            l = np.searchsorted(edges, d[v])
            rr = nodeRows[v]
            cc = nodeCols[v]
            if rr < out[l, 0]:
                out[l, 0] = rr
            if rr > out[l, 1]:
                out[l, 1] = rr
            if cc < out[l, 2]:
                out[l, 2] = cc
            if cc > out[l, 3]:
                out[l, 3] = cc
    # Each level's box holds the nodes of the levels below it
    for l in range(1, nL):
        out[l, 0] = min(out[l, 0], out[l - 1, 0])
        out[l, 1] = max(out[l, 1], out[l - 1, 1])
        out[l, 2] = min(out[l, 2], out[l - 1, 2])
        out[l, 3] = max(out[l, 3], out[l - 1, 3])


@njit(parallel=True, cache=True)
def _reach_boxes(D, nodeRows, nodeCols, edges):
    """Bounding boxes (first row, last row, first column, last column, in
    window cells) of the nodes each row of D reached within each distance
    level: out[i, l] holds every node with D[i] <= edges[l]. Last row -1
    if there are none."""
    n = D.shape[0]
    nL = edges.shape[0]
    out = np.empty((n, nL, 4), dtype=np.int64)
    for i in prange(n):
        d = D[i]
        for l in range(nL):
            out[i, l, 0] = 2**62
            out[i, l, 1] = -1
            out[i, l, 2] = 2**62
            out[i, l, 3] = -1
        for v in range(d.shape[0]):
            if d[v] < np.inf:
                l = np.searchsorted(edges, d[v])
                rr = nodeRows[v]
                cc = nodeCols[v]
                if rr < out[i, l, 0]:
                    out[i, l, 0] = rr
                if rr > out[i, l, 1]:
                    out[i, l, 1] = rr
                if cc < out[i, l, 2]:
                    out[i, l, 2] = cc
                if cc > out[i, l, 3]:
                    out[i, l, 3] = cc
        # Each level's box holds the nodes of the levels below it
        for l in range(1, nL):
            out[i, l, 0] = min(out[i, l, 0], out[i, l - 1, 0])
            out[i, l, 1] = max(out[i, l, 1], out[i, l - 1, 1])
            out[i, l, 2] = min(out[i, l, 2], out[i, l - 1, 2])
            out[i, l, 3] = max(out[i, l, 3], out[i, l - 1, 3])
    return out


def _pair_boxes(boxA, boxB, pa, pb, edges, bound):
    """Overlap of each pair's two reach boxes at the level holding the
    pair's distance bound (a node with DA + DB <= bound has DA <= bound
    and DB <= bound); last row -1 if the boxes do not overlap."""
    lv = np.minimum(np.searchsorted(edges, bound), len(edges) - 1)
    A, B = boxA[pa, lv], boxB[pb, lv]
    box = np.empty((len(pa), 4), dtype=np.int64)
    box[:, 0] = np.maximum(A[:, 0], B[:, 0])
    box[:, 1] = np.minimum(A[:, 1], B[:, 1])
    box[:, 2] = np.maximum(A[:, 2], B[:, 2])
    box[:, 3] = np.minimum(A[:, 3], B[:, 3])
    box[(box[:, 0] > box[:, 1]) | (box[:, 2] > box[:, 3]), 1] = -1
    return box


@njit(cache=True)
def _first_at_least(x, lo, hi, val):
    """First index in lo:hi with x >= val (x ascending there); hi if none."""
    while lo < hi:
        m = (lo + hi) // 2
        if x[m] < val:
            lo = m + 1
        else:
            hi = m
    return lo


@njit(parallel=True, cache=True)
def _lcp(DA, DB, pa, pb, box, rowStart, nodeCols):
    """Least cost path value of each pair: min over cells of DA + DB.
    Only cells in the pair's box (box[p]: first and last row and column,
    the overlap of the two searches' reach) can have a finite sum."""
    n = pa.shape[0]
    out = np.empty(n)
    for p in prange(n):
        a = DA[pa[p]]
        b = DB[pb[p]]
        m = np.inf
        for wr in range(box[p, 0], box[p, 1] + 1):
            s0, s1 = rowStart[wr], rowStart[wr + 1]
            v0 = _first_at_least(nodeCols, s0, s1, box[p, 2])
            v1 = _first_at_least(nodeCols, v0, s1, box[p, 3] + 1)
            for x in range(v0, v1):
                s = a[x] + b[x]
                if s < m:
                    m = s
        out[p] = m
    return out


@njit(parallel=True, cache=True)
def _count_corridors_w(DA, DB, pa, pb, thr, wp, counts, r0, c0, rowStart, nodeCols, box):
    """As _count_corridors, adding each pair's weight wp[p] instead of 1
    (float counts, for weighted lattice sources)."""
    for wr in prange(rowStart.shape[0] - 1):
        s0, s1 = rowStart[wr], rowStart[wr + 1]
        for p in range(pa.shape[0]):
            t = thr[p]
            if t == np.inf or wr < box[p, 0] or wr > box[p, 1]:
                continue
            a = DA[pa[p]]
            b = DB[pb[p]]
            v0 = _first_at_least(nodeCols, s0, s1, box[p, 2])
            v1 = _first_at_least(nodeCols, v0, s1, box[p, 3] + 1)
            for v in range(v0, v1):
                if a[v] + b[v] <= t:
                    counts[r0 + wr, c0 + nodeCols[v]] += wp[p]


@njit(parallel=True, cache=True)
def _count_corridors(DA, DB, pa, pb, thr, counts, r0, c0, rowStart, nodeCols, box):
    """Add 1 to counts (full raster) on each pair's corridor cells, the
    window nodes with DA + DB <= thr, looking only in the pair's box.
    Parallel over window rows, so no two threads write the same cell."""
    for wr in prange(rowStart.shape[0] - 1):
        s0, s1 = rowStart[wr], rowStart[wr + 1]
        for p in range(pa.shape[0]):
            t = thr[p]
            if t == np.inf or wr < box[p, 0] or wr > box[p, 1]:
                continue
            a = DA[pa[p]]
            b = DB[pb[p]]
            v0 = _first_at_least(nodeCols, s0, s1, box[p, 2])
            v1 = _first_at_least(nodeCols, v0, s1, box[p, 3] + 1)
            for v in range(v0, v1):
                if a[v] + b[v] <= t:
                    counts[r0 + wr, c0 + nodeCols[v]] += 1


def _corridors(DA, DB, pa, pb, corrTolerance, counts, win, wp=None, boxA=None, boxB=None,
               edges=None, L=None):
    """Corridor counts for pairs (DA row pa, DB row pb), as lcc.py
    computes them: cells with sum <= lcp + corrTolerance + 0.001. With
    pair weights wp, each pair adds its weight instead of 1.

    Only nodes reached by both searches can count, so each pair looks only
    at the overlap of its two searches' reach boxes (boxA and boxB,
    _reach_boxes() of DA and DB with level edges; computed if not given),
    with the same result: for its lcp, at the level holding L (an upper
    bound on the pair's lcp, such as DA at the partner's node; none means
    no bound); for its corridor, at the level holding its threshold.
    """
    if len(pa) == 0:
        return
    pa = np.ascontiguousarray(pa, dtype=np.int64)
    pb = np.ascontiguousarray(pb, dtype=np.int64)
    if edges is None:
        edges = np.array([np.inf])
    if boxA is None:
        boxA = _reach_boxes(DA, win.nodeRows, win.nodeCols, edges)
    if boxB is None:
        boxB = _reach_boxes(DB, win.nodeRows, win.nodeCols, edges)
    rowStart = np.ascontiguousarray(win.rowStart, dtype=np.int64)
    nodeCols = np.ascontiguousarray(win.nodeCols, dtype=np.int64)
    bound = np.full(len(pa), np.inf) if L is None else np.asarray(L, dtype=np.float64)
    lcp = _lcp(DA, DB, pa, pb, _pair_boxes(boxA, boxB, pa, pb, edges, bound), rowStart,
               nodeCols)
    # Same operations, in the same order, as lcc.py
    thr = lcp + float(corrTolerance) + 0.001
    box = _pair_boxes(boxA, boxB, pa, pb, edges, thr)
    if wp is None:
        _count_corridors(DA, DB, pa, pb, thr, counts, win.r0, win.c0, rowStart, nodeCols, box)
    else:
        _count_corridors_w(DA, DB, pa, pb, thr, np.ascontiguousarray(wp, dtype=np.float64),
                           counts, win.r0, win.c0, rowStart, nodeCols, box)


def kd_blocks(rows, cols, idx, cap):
    """
    Split points idx (with raster rows and cols) into spatial blocks of
    at most cap points, by recursive bisection across the longer side.
    Blocks come out in kd order, so neighbouring blocks are near each other.
    """
    if len(idx) <= cap:
        return [idx]
    ax = rows if np.ptp(rows[idx]) >= np.ptp(cols[idx]) else cols
    o = idx[np.argsort(ax[idx], kind='stable')]
    h = len(o) // 2
    return kd_blocks(rows, cols, o[:h], cap) + kd_blocks(rows, cols, o[h:], cap)


def _block_window(rows, cols, b, margin, shape):
    if margin < 0:
        return 0, shape[0], 0, shape[1]
    return (max(0, int(rows[b].min()) - margin), min(shape[0], int(rows[b].max()) + margin + 1),
            max(0, int(cols[b].min()) - margin), min(shape[1], int(cols[b].max()) + margin + 1))


def _count_dtype(n):
    """int32 for counts up to n if it holds them, else int64."""
    return np.int32 if n < 2**31 else np.int64


def lcc_radius(dThreshold, corrTolerance):
    """Farthest a corridor cell can be from either end of its pair
    (with a rounding margin); inf with no threshold."""
    if dThreshold > 0:
        return (dThreshold + corrTolerance + 0.001) * (1 + 1e-9)
    return np.inf


def lcc_block_need(W, V, nSources, chunk):
    """
    Bytes lcc_block() needs for a window of W cells with V valid cells,
    nSources block sources and partner chunks of up to chunk sources:
    the window node map (8 bytes a cell) and node arrays (20 bytes a
    node), then 8 bytes a node for each block source, each partner in a
    chunk and the pruning array.
    """
    return 8 * W + V * (20 + 8 * (nSources + chunk + (1 if chunk else 0)))


def owned_pairs(blockOf, pairs):
    """
    Each pair's owner end, partner end, owner block (the earlier of its
    ends' blocks) and whether the partner is in another block.
    """
    ba, bb = blockOf[pairs[:, 0]], blockOf[pairs[:, 1]]
    swap = ba > bb
    own = np.where(swap, pairs[:, 1], pairs[:, 0])
    oth = np.where(swap, pairs[:, 0], pairs[:, 1])
    return own, oth, np.minimum(ba, bb), ba != bb


def plan_lcc_blocks(valid, rows, cols, pairs, margin, availBytes, cap=None):
    """
    Choose blocks for lcc_grid(): the largest block size (halving from
    all sources in one block) whose peak memory fits availBytes, or the
    given cap.

    Each pair is owned by the earlier of its two ends' blocks; the other
    end is a partner. Returns a dict with the blocks, their windows, each
    pair's owner end, partner end and owner block, the block size cap and
    the estimated peak bytes.
    """
    n = len(rows)
    shape = valid.shape
    # Running count of valid cells, for the number of nodes in a window
    validCum = np.zeros((shape[0] + 1, shape[1] + 1), dtype=_count_dtype(valid.size))
    validCum[1:, 1:] = np.cumsum(np.cumsum(valid, axis=0), axis=1)
    active = np.unique(pairs)
    fixedCap = cap is not None
    if not fixedCap:
        cap = max(len(active), 1)
    while True:
        blocks = kd_blocks(rows, cols, active, cap)
        blockOf = np.full(n, -1, dtype=np.int64)
        for k, b in enumerate(blocks):
            blockOf[b] = k
        own, oth, ownBlock, cross = owned_pairs(blockOf, pairs)
        # Number of partner sources of each block
        if cross.any():
            pk = np.unique(np.stack([ownBlock[cross], oth[cross]], axis=1), axis=0)
            nPartners = np.bincount(pk[:, 0], minlength=len(blocks))
        else:
            nPartners = np.zeros(len(blocks), dtype=np.int64)
        windows = [_block_window(rows, cols, b, margin, shape) for b in blocks]
        need = 0
        for k, b in enumerate(blocks):
            r0, r1, c0, c1 = windows[k]
            W = (r1 - r0) * (c1 - c0)
            V = int(validCum[r1, c1] - validCum[r0, c1] - validCum[r1, c0] + validCum[r0, c0])
            need = max(need, lcc_block_need(W, V, len(b), min(cap, nPartners[k])))
        if fixedCap or need <= availBytes or cap == 1:
            break
        cap = (cap + 1) // 2
    return dict(blocks=blocks, windows=windows, blockOf=blockOf, own=own, oth=oth,
                ownBlock=ownBlock, cross=cross, nPartners=nPartners, cap=cap,
                need=need)


def lcc_block(win, srcRows, srcCols, b, own, oth, cross, blockOf, cap, cellSize, R,
              corrTolerance, counts, nThreads=1, weights=None):
    """
    Corridors of the pairs owned by one block, as lcc_grid() computes
    them, added to counts.

    win is the block's Window (its sources' bounding box plus R /
    cellSize cells, clipped to the raster); srcRows, srcCols and counts
    are in the coordinates of the array win was made from. b holds the
    block's sources; own, oth and cross give each owned pair's owner (in
    b), partner, and whether the partner is in another block; blockOf
    orders the partners. Partner searches run cap at a time. Returns the
    number of partner sources and of corridors. With per-source weights,
    each pair adds the product of its sources' weights (counts must then
    be float).
    """
    margin1 = 1 + 1e-9
    rowOf = np.full(len(srcRows), -1, dtype=np.int64)
    rowOf[b] = np.arange(len(b))
    bNode = win.nodes(srcRows[b], srcCols[b])
    edges = box_edges(R)
    Di, boxI = window_distances(win, bNode, cellSize, R, nThreads=nThreads, edges=edges)
    # Pairs with both ends in this block
    sel = ~cross
    nPairs = int(sel.sum())
    wp = None if weights is None else weights[own[sel]] * weights[oth[sel]]
    pa, pb = rowOf[own[sel]], rowOf[oth[sel]]
    # The pair's lcp is at most the owner's distance at the partner's node
    _corridors(Di, Di, pa, pb, corrTolerance, counts, win, wp, boxI, boxI, edges,
               Di[pa, bNode[pb]])
    # Pairs with a partner in a later block, partners taken in chunks
    sel = np.flatnonzero(cross)
    nPart = 0
    if len(sel):
        partners = np.unique(oth[sel])
        partners = partners[np.lexsort((partners, blockOf[partners]))]
        pNode = win.nodes(srcRows[partners], srcCols[partners])
        if np.any(pNode < 0):
            raise RuntimeError('A partner source lies outside its block window.')
        nodeOf = np.full(len(srcRows), -1, dtype=np.int64)
        nodeOf[partners] = pNode
        nPart = len(partners)
        for s0 in range(0, nPart, cap):
            chunk = partners[s0:s0 + cap]
            cRow = np.full(len(srcRows), -1, dtype=np.int64)
            cRow[chunk] = np.arange(len(chunk))
            ps = sel[cRow[oth[sel]] >= 0]
            pa, pb = rowOf[own[ps]], cRow[oth[ps]]
            # Pair distance from the owner's search; the pair's lcp is
            # at most this (it is the sum at the partner's own cell)
            L = Di[pa, nodeOf[oth[ps]]]
            Lmax = np.full(len(chunk), -np.inf)
            np.maximum.at(Lmax, pb, L)
            # A cell p on a shortest path from partner b to a corridor
            # cell x of pair (a, b) has d_b(p) + d_a(p) <= d_a(x) + d_b(x)
            # <= lcp + tolerance + 0.001, so b's search can skip cells
            # with d_b + min_a d_a beyond that (with a rounding margin).
            pBounds = (Lmax + corrTolerance + 0.001) * margin1
            h = _row_min(Di, np.ascontiguousarray(np.unique(pa)))
            Dj, boxJ = window_distances(win, pNode[s0:s0 + cap], cellSize, R, h=h,
                                        pBounds=pBounds, nThreads=nThreads, edges=edges)
            del h
            wp = None if weights is None else weights[own[ps]] * weights[oth[ps]]
            _corridors(Di, Dj, pa, pb, corrTolerance, counts, win, wp, boxI, boxJ, edges, L)
            nPairs += len(ps)
            del Dj
    return nPart, nPairs


def lcc_grid(r, srcRows, srcCols, pairs, cellSize, dThreshold, corrTolerance,
             memGB=8, nThreads=1, cap=None, verbose=True, weights=None):
    """
    Least cost corridor counts, as lcc.py computes them, in blocks of
    nearby sources so that peak memory stays within memGB.

    Parameters
    ----------
    r : 2d numpy array
        Resistance grid (float32), after cf.checkNoData and cf.checkRasterVals.
    srcRows, srcCols : 1d int arrays
        Raster row and column of each (unique) source.
    pairs : (n, 2) int array
        Source pairs (indices into srcRows), from lcc_pairs().
    cellSize : float
        Cell width in map units.
    dThreshold : float
        Distance threshold; <= 0 means no threshold.
    corrTolerance : float
        Corridor tolerance in cost distance units.
    memGB : float
        Memory budget in GB for the raster, the counts and the blocks.
    nThreads : int
        Number of threads.
    cap : int, optional
        Block size to use instead of the largest that fits memGB (for testing).
    weights : 1d float array, optional
        Weight of each source (lattice sources). Each pair then adds the
        product of its sources' weights instead of 1.

    Returns
    -------
    counts : 2d array, raster shaped
        Number of corridors that cross each cell (int64), or with weights
        the summed pair weights (float64).

    Notes
    -----
    Each block's distances are kept on a window: the block's bounding
    box plus R / cellSize cells, where R = dThreshold + corrTolerance +
    0.001 is the farthest a corridor cell can be from either end. Since
    resistance >= 1, a path costs at least its straight-line length, so
    every corridor cell, and every cell on a shortest path to one, lies
    inside the window. Searches from partner sources skip cells that
    cannot be on such a path (pruning). Results are identical to a
    single search over the full raster.
    """
    tic = time.perf_counter()
    srcRows = np.asarray(srcRows, dtype=np.int64)
    srcCols = np.asarray(srcCols, dtype=np.int64)
    pairs = np.asarray(pairs, dtype=np.int64).reshape(-1, 2)
    if weights is not None:
        weights = np.ascontiguousarray(weights, dtype=np.float64)
        if weights.shape != srcRows.shape:
            raise ValueError('weights should have one value per source.')
    # Weighted counts are float32: a cell gets a few hundred corridor
    # weights per lattice run (318 at most for the leopard example), so
    # rounding stays below 1e-4 relative.
    counts = np.zeros(r.shape, dtype=np.int64 if weights is None else np.float32)
    if len(pairs) == 0:
        return counts
    r = np.ascontiguousarray(r, dtype=np.float32)
    R = lcc_radius(dThreshold, corrTolerance)
    margin = _margin(R, cellSize)
    # Raster, counts, the pair bookkeeping and plan_lcc_blocks()'s running
    # count of valid cells
    fixed = (r.nbytes + counts.nbytes + pairs.nbytes * 4 +
             np.dtype(_count_dtype(r.size)).itemsize * (r.size + 1))
    avail = memGB * 2**30 - fixed
    if avail <= 0:
        raise MemoryError(f'The raster and corridor counts alone need '
                          f'{fixed / 2**30:.2f} GB, more than the {memGB} GB budget.')
    plan = plan_lcc_blocks(r >= 1, srcRows, srcCols, pairs, margin, avail, cap)
    if cap is None and plan['need'] > avail:
        raise MemoryError(f'Even one source per block needs '
                          f'{(plan["need"] + fixed) / 2**30:.2f} GB, more than the '
                          f'{memGB} GB budget.')
    blocks, windows = plan['blocks'], plan['windows']
    own, oth, ownBlock, cross = plan['own'], plan['oth'], plan['ownBlock'], plan['cross']
    cap = plan['cap']
    nBlocks = len(blocks)
    if verbose:
        maxW = max(windows, key=lambda w: (w[1] - w[0]) * (w[3] - w[2]))
        print(f'Corridors in {nBlocks} block(s) of up to {cap} sources; largest window '
              f'{maxW[1] - maxW[0]} x {maxW[3] - maxW[2]} cells; {int(plan["nPartners"].sum()):,} partner searches; '
              f'estimated peak {(plan["need"] + fixed) / 2**30:.3g} GB', flush=True)
    for k, b in enumerate(blocks):
        tb = time.perf_counter()
        win = Window(r, *windows[k])
        sk = ownBlock == k
        nPart, nPairs = lcc_block(win, srcRows, srcCols, b, own[sk], oth[sk], cross[sk],
                                  plan['blockOf'], cap, cellSize, R, corrTolerance,
                                  counts, nThreads, weights)
        if verbose:
            print(f'Block {k + 1}/{nBlocks}: {len(b)} sources, {nPart} partner sources, '
                  f'{nPairs:,} corridors, window {win.r1 - win.r0} x {win.c1 - win.c0}, '
                  f'{time.perf_counter() - tb:.1f} s', flush=True)
        del win
    if verbose:
        print(f'Corridors took {time.perf_counter() - tic:.1f} s', flush=True)
    return counts


#%%
# Windowed cumulative resistant kernels
#
# A source's kernel reaches only cells within its search radius, and
# since resistance >= 1 those cells, and every path to them, lie within
# radius / cellSize cells of the source. Each search therefore runs on
# that window of the raster. Sources are split into tiles of nearby
# points; tiles run in parallel, each summing its kernels into a buffer
# over the tile's window, and the buffers are then added to the surface
# in tile order, so no two threads write the same cell.
@njit(cache=True)
def _wcrk_tile(r, srcR, srcC, srcWt, idx, margin, cellSize, maxDist, shape,
               dThreshold, kCut, volConst, tr0, tc0, acc, dist):
    """Kernels of sources idx, each times its weight srcWt, summed into acc, the tile's window buffer
    with its top left cell at raster row tr0, column tc0. Returns the
    raster rows and columns (r0, r1, c0, c1) of the cells given a value,
    with r1 = 0 if none were."""
    nRows, nCols = r.shape
    br0, br1, bc0, bc1 = nRows, 0, nCols, 0
    heapK = np.empty(1024, dtype=np.float64)
    heapV = np.empty(1024, dtype=np.int64)
    touched = np.empty(1024, dtype=np.int64)
    noTargets = np.full((1, 1), -1, dtype=np.int64)
    for i in range(idx.shape[0]):
        s = idx[i]
        if margin < 0:
            r0, r1, c0, c1 = 0, nRows, 0, nCols
        else:
            r0 = max(0, srcR[s] - margin)
            r1 = min(nRows, srcR[s] + margin + 1)
            c0 = max(0, srcC[s] - margin)
            c1 = min(nCols, srcC[s] + margin + 1)
        rw = r[r0:r1, c0:c1]
        wc = c1 - c0
        nTouched, heapK, heapV, touched = _wsearch(
            srcR[s] - r0, srcC[s] - c0, rw, cellSize, maxDist, noTargets, 0, 0,
            0, dist, heapK, heapV, touched)
        for j in range(nTouched):
            v = touched[j]
            k = _kernel(dist[v], shape, dThreshold, kCut)
            if k > 0:
                q = v // wc
                gr = r0 + q
                gc = c0 + v - q * wc
                acc[gr - tr0, gc - tc0] += k * volConst * srcWt[s]
                br0 = min(br0, gr)
                br1 = max(br1, gr + 1)
                bc0 = min(bc0, gc)
                bc1 = max(bc1, gc + 1)
            dist[v] = np.inf
    return br0, br1, bc0, bc1


@njit(parallel=True, cache=True)
def _merge_tiles(total, bufs, tWin, boxes):
    """Add each tile's buffer to total over the cells its kernels reached
    (boxes), zeroing the buffer as it goes. Parallel over raster rows,
    with tiles added in order, so no two threads write the same cell and
    the sums do not depend on scheduling."""
    lo = total.shape[0]
    hi = 0
    for t in range(boxes.shape[0]):
        lo = min(lo, boxes[t, 0])
        hi = max(hi, boxes[t, 1])
    for gr in prange(lo, hi):
        for t in range(boxes.shape[0]):
            if gr < boxes[t, 0] or gr >= boxes[t, 1]:
                continue
            w = tWin[t, 3] - tWin[t, 2]
            base = (gr - tWin[t, 0]) * w - tWin[t, 2]
            for gc in range(boxes[t, 2], boxes[t, 3]):
                total[gr, gc] += bufs[t, base + gc]
                bufs[t, base + gc] = 0.0


@njit(parallel=True, cache=True)
def _wcrk_wave(r, srcR, srcC, srcWt, order, tStart, tWin, margin, cellSize, maxDist,
               shape, dThreshold, kCut, volConst, bufs, dists, boxes):
    """One tile per buffer: tile t has sources order[tStart[t]:tStart[t + 1]]
    and window tWin[t] (r0, r1, c0, c1). The cells its kernels reach go
    in boxes[t]."""
    for t in prange(tWin.shape[0]):
        h = tWin[t, 1] - tWin[t, 0]
        w = tWin[t, 3] - tWin[t, 2]
        acc = bufs[t, :h * w].reshape((h, w))
        b0, b1, b2, b3 = _wcrk_tile(r, srcR, srcC, srcWt, order[tStart[t]:tStart[t + 1]],
                                    margin, cellSize, maxDist, shape, dThreshold,
                                    kCut, volConst, tWin[t, 0], tWin[t, 2], acc,
                                    dists[t])
        boxes[t, 0] = b0
        boxes[t, 1] = b1
        boxes[t, 2] = b2
        boxes[t, 3] = b3


@njit(parallel=True, cache=True)
def _wcrk_private(r, srcR, srcC, srcWt, order, margin, cellSize, maxDist, shape,
                  dThreshold, kCut, volConst, nThreads, srcW):
    """Each thread sums the kernels of sources order[t::nThreads] into its
    own raster-sized buffer; the buffers are then added in thread order."""
    nRows, nCols = r.shape
    acc = np.zeros((nThreads, nRows, nCols))
    for t in prange(nThreads):
        dist = np.full(srcW, np.inf)
        _wcrk_tile(r, srcR, srcC, srcWt, order[t::nThreads], margin, cellSize, maxDist,
                   shape, dThreshold, kCut, volConst, 0, 0, acc[t], dist)
    total = np.zeros((nRows, nCols))
    for i in prange(nRows):
        for t in range(nThreads):
            total[i] += acc[t, i]
    return total


def plan_crk_tiles(rows, cols, margin, shape, nThreads, availBytes, cap=None):
    """
    Choose tiles for crk_windowed(): start from one tile per thread and
    halve the tile size until nThreads tiles' buffers fit availBytes; if
    single-source tiles still do not fit, run fewer tiles at a time.

    Returns a dict with the tiles (source indices), their windows, the
    tile size cap, the number of tiles run at a time (slots), the largest
    tile window and source window (cells) and the estimated peak bytes.
    """
    n = len(rows)
    if margin < 0:
        srcW = shape[0] * shape[1]
    else:
        srcW = min(shape[0], 2 * margin + 1) * min(shape[1], 2 * margin + 1)
    fixedCap = cap is not None
    if not fixedCap:
        cap = max(1, -(-n // max(1, nThreads)))
    idx = np.arange(n)
    while True:
        tiles = kd_blocks(rows, cols, idx, cap)
        wins = np.array([_block_window(rows, cols, b, margin, shape) for b in tiles],
                        dtype=np.int64)
        tileW = int(((wins[:, 1] - wins[:, 0]) * (wins[:, 3] - wins[:, 2])).max())
        slots = max(1, min(nThreads, len(tiles)))
        # A tile's buffer (8 bytes a cell), and a search's distances,
        # touched list and heap (about 32 bytes a source window cell)
        per = 8 * tileW + 32 * srcW
        if fixedCap or slots * per <= availBytes or cap == 1:
            break
        cap = (cap + 1) // 2
    while slots > 1 and slots * per > availBytes:
        slots -= 1
    return dict(tiles=tiles, windows=wins, cap=cap, slots=slots, tileW=tileW,
                srcW=srcW, need=slots * per)


def crk_windowed(r, srcRows, srcCols, cellSize, dThreshold, tForm, tkv='no',
                 kvol=1, memGB=8, nThreads=1, cap=None, verbose=True, weights=None):
    """
    Cumulative resistant kernel surface, as crk.py computes it, with each
    source searched on a window of its kernel radius, so that peak memory
    stays within memGB.

    Parameters
    ----------
    r : 2d numpy array
        Resistance grid (float32), after cf.checkNoData and cf.checkRasterVals.
    srcRows, srcCols : 1d int arrays
        Raster row and column of each (unique) source.
    cellSize, dThreshold, tForm, tkv, kvol, nThreads :
        As for crk_grid().
    memGB : float
        Memory budget in GB for the raster, the kernel surface and the
        tile buffers.
    cap : int, optional
        Tile size to use instead of the planned one (for testing).
    weights : 1d float array, optional
        Weight of each source (lattice sources); each kernel is multiplied
        by its source's weight. None gives every source weight 1, which
        leaves the result unchanged.

    Returns
    -------
    ksum : 2d float64 array, raster shaped
        Summed kernel value of each cell (zero where no kernel reaches).

    Notes
    -----
    When a raster-sized buffer per thread fits memGB, each thread sums
    its share of the sources into its own buffer. Otherwise sources are
    split into tiles of nearby points, run a few tiles at a time, each
    into a buffer over its window. Either way the sums are taken in a
    fixed order, so the result does not depend on how threads are
    scheduled. It can differ from crk_grid() in the last bits because
    the sums are taken in a different order.
    """
    tic = time.perf_counter()
    shape, dThreshold, kCut, maxDist, volConst = _kernel_params(tForm, dThreshold,
                                                               tkv, kvol)
    srcR = np.ascontiguousarray(srcRows, dtype=np.int64)
    srcC = np.ascontiguousarray(srcCols, dtype=np.int64)
    if len(srcR) == 0:
        return np.zeros(r.shape)
    if weights is None:
        srcWt = np.ones(len(srcR))
    else:
        srcWt = np.ascontiguousarray(weights, dtype=np.float64)
        if srcWt.shape != srcR.shape:
            raise ValueError('weights should have one value per source.')
    r = np.ascontiguousarray(r, dtype=np.float32)
    margin = _margin(maxDist, cellSize)
    # Raster, kernel surface (8 bytes a cell), and crk.py's float32 copy
    fixed = r.nbytes + 12 * r.size
    avail = memGB * 2**30 - fixed
    if avail <= 0:
        raise MemoryError(f'The raster and kernel surface alone need '
                          f'{fixed / 2**30:.2f} GB, more than the {memGB} GB budget.')
    nThreads = _set_threads(nThreads, len(srcR))
    # Fastest when it fits: a raster-sized buffer per thread, with sources
    # dealt out in turn so that threads get similar work
    srcW = r.size if margin < 0 else (min(r.shape[0], 2 * margin + 1) *
                                      min(r.shape[1], 2 * margin + 1))
    privNeed = nThreads * (8 * r.size + 32 * srcW)
    if cap is None and privNeed <= avail:
        if verbose:
            print(f'Kernels on {nThreads} thread(s), each with its own surface; search '
                  f'window up to {srcW:,} cells; estimated peak '
                  f'{(privNeed + fixed) / 2**30:.3g} GB', flush=True)
        order = np.concatenate(kd_blocks(srcR, srcC, np.arange(len(srcR)), 1)).astype(np.int64)
        total = _wcrk_private(r, srcR, srcC, srcWt, order, margin, float(cellSize), maxDist,
                              shape, dThreshold, kCut, volConst, nThreads, srcW)
        if verbose:
            print(f'Kernels took {time.perf_counter() - tic:.1f} s', flush=True)
        return total
    total = np.zeros(r.shape)
    plan = plan_crk_tiles(srcR, srcC, margin, r.shape, nThreads, avail, cap)
    if cap is None and plan['need'] > avail:
        raise MemoryError(f'Even one source at a time needs '
                          f'{(plan["need"] + fixed) / 2**30:.2f} GB, more than the '
                          f'{memGB} GB budget.')
    tiles, wins, slots = plan['tiles'], plan['windows'], plan['slots']
    nTiles = len(tiles)
    nWaves = -(-nTiles // slots)
    if verbose:
        print(f'Kernels in {nTiles} tile(s) of up to {plan["cap"]} sources, {slots} at a '
              f'time; search window up to {plan["srcW"]:,} cells; '
              f'estimated peak {(plan["need"] + fixed) / 2**30:.3g} GB', flush=True)
    bufs = np.zeros((slots, plan['tileW']))
    dists = np.full((slots, plan['srcW']), np.inf)
    step = max(1, -(-nWaves // 10))  # about 10 progress lines
    for wv, t0 in enumerate(range(0, nTiles, slots)):
        ts = list(range(t0, min(t0 + slots, nTiles)))
        order = np.concatenate([tiles[t] for t in ts]).astype(np.int64)
        tStart = np.zeros(len(ts) + 1, dtype=np.int64)
        tStart[1:] = np.cumsum([len(tiles[t]) for t in ts])
        tWin = np.ascontiguousarray(wins[ts])
        boxes = np.zeros((len(ts), 4), dtype=np.int64)
        _wcrk_wave(r, srcR, srcC, srcWt, order, tStart, tWin, margin, float(cellSize),
                   maxDist, shape, dThreshold, kCut, volConst, bufs, dists, boxes)
        # Add the tile buffers to the surface in tile order
        _merge_tiles(total, bufs, tWin, boxes)
        if verbose and nWaves > 1 and ((wv + 1) % step == 0 or wv + 1 == nWaves):
            print(f'{t0 + len(ts)}/{nTiles} tiles, {time.perf_counter() - tic:.1f} s',
                  flush=True)
    if verbose:
        print(f'Kernels took {time.perf_counter() - tic:.1f} s', flush=True)
    return total
