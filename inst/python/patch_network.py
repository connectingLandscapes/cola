# -*- coding: utf-8 -*-
"""
Patch network importance: probability of connectivity (PC) and the
importance of each patch and each corridor as the percent loss in PC
when it is removed (dPC; Saura & Pascual-Hortal 2007, Saura & Rubio 2010).

Patches are nodes with an attribute a_i (e.g. area). Corridors are links
with a probability p_l of movement along them. Several links may join the
same pair of patches. The probability between two patches, p*_ij, is the
largest product of link probabilities over any path (p*_ii = 1), and

    PCnum = sum_i sum_j a_i a_j p*_ij        (all ordered pairs)
    ECA   = sqrt(PCnum)                      (equivalent connected area)
    dPC_x = 100 * (PCnum - PCnum without x) / PCnum

For a patch k, dPC_k = dPCintra + dPCflux + dPCconnector:
    intra:     a_k^2, the patch's own habitat
    flux:      pairs with k at one end
    connector: pairs between other patches whose best paths go through k

The largest product path is the shortest path with link weights -log(p),
so every p*_ij comes from a Dijkstra search. Removing a patch or link
only changes the distances from a source to the nodes below it in that
source's shortest path tree, so each removal is recomputed only for those
nodes, starting from the unchanged distances of the rest. The results are
exact (ties included) without recomputing the whole network per removal.

@author: pj276
"""
import numpy as np
from numba import njit, prange

import grid_dijkstra as gd
from grid_dijkstra import _heap_push, _heap_pop


def link_probability(cost, tForm, dThreshold):
    """
    Probability of movement along links of the given cost distances, using
    crk's kernel shape and threshold (the kernel value, which is 1 at
    distance 0 and 0 beyond the threshold cutoff).
    """
    shape, dThreshold, kCut, _, _ = gd._kernel_params(tForm, dThreshold, 'no', 1)
    cost = np.asarray(cost, dtype=np.float64)
    return np.array([gd._kernel(c, shape, dThreshold, kCut) for c in cost],
                    dtype=np.float64)


@njit(cache=True)
def _removal_loss(s, members, a, indptr, adjN, adjW, adjL, dist, banNode,
                  banLink, inS, stamp, newd, heapK, heapV, bound):
    """
    Loss in sum_t a_s a_t p*_st over the nodes in members when banNode or
    banLink is removed. members are the nodes below the removed element in
    the shortest path tree from s; every other node keeps its distance.
    """
    for x in members:
        inS[x] = stamp
        newd[x] = np.inf
    h = 0
    # Best entry into each member from the unaffected nodes
    for x in members:
        best = np.inf
        for e in range(indptr[x], indptr[x + 1]):
            u = adjN[e]
            if inS[u] == stamp or u == banNode or adjL[e] == banLink:
                continue
            c = dist[u] + adjW[e]
            if c < best:
                best = c
        if best <= bound:
            newd[x] = best
            h = _heap_push(heapK, heapV, h, best, x)
    # Dijkstra within the members
    while h > 0:
        d, x, h = _heap_pop(heapK, heapV, h)
        if d > newd[x]:
            continue
        for e in range(indptr[x], indptr[x + 1]):
            u = adjN[e]
            if inS[u] != stamp or adjL[e] == banLink:
                continue
            c = d + adjW[e]
            if c < newd[u] and c <= bound:
                newd[u] = c
                h = _heap_push(heapK, heapV, h, c, u)
    loss = 0.0
    for x in members:
        loss += a[x] * (np.exp(-dist[x]) - np.exp(-newd[x]))
    return a[s] * loss


@njit(cache=True)
def _pc_thread(t, nThreads, a, indptr, adjN, adjW, adjL, bound, rowSum,
               nodeLoss, linkLoss):
    n = a.shape[0]
    nHeap = adjN.shape[0] + n + 1
    heapK = np.empty(nHeap)
    heapV = np.empty(nHeap, dtype=np.int64)
    dist = np.full(n, np.inf)
    par = np.full(n, -1, dtype=np.int64)
    plink = np.full(n, -1, dtype=np.int64)
    order = np.empty(n, dtype=np.int64)
    nChild = np.zeros(n + 1, dtype=np.int64)
    childList = np.empty(n, dtype=np.int64)
    fill = np.zeros(n, dtype=np.int64)
    pre = np.empty(n, dtype=np.int64)
    tin = np.zeros(n, dtype=np.int64)
    tout = np.zeros(n, dtype=np.int64)
    stack = np.empty(n, dtype=np.int64)
    inS = np.zeros(n, dtype=np.int64)
    newd = np.full(n, np.inf)
    stamp = 0
    for s in range(t, n, nThreads):
        # Shortest path tree from s
        dist[s] = 0.0
        h = _heap_push(heapK, heapV, 0, 0.0, s)
        nSet = 0
        while h > 0:
            d, x, h = _heap_pop(heapK, heapV, h)
            if d > dist[x]:
                continue
            order[nSet] = x
            nSet += 1
            for e in range(indptr[x], indptr[x + 1]):
                u = adjN[e]
                c = d + adjW[e]
                if c < dist[u] and c <= bound:
                    dist[u] = c
                    par[u] = x
                    plink[u] = adjL[e]
                    h = _heap_push(heapK, heapV, h, c, u)
        tot = 0.0
        for i in range(nSet):
            x = order[i]
            tot += a[x] * np.exp(-dist[x])
        rowSum[s] = a[s] * tot

        # Children of each node in the tree (CSR), then a preorder, so that
        # the nodes below v are pre[tin[v] + 1:tout[v]]
        for i in range(1, nSet):
            nChild[par[order[i]] + 1] += 1
        for i in range(n):
            nChild[i + 1] += nChild[i]
        for i in range(1, nSet):
            x = order[i]
            p = par[x]
            childList[nChild[p] + fill[p]] = x
            fill[p] += 1
        sp = 0
        k = 0
        stack[sp] = s
        sp += 1
        while sp > 0:
            sp -= 1
            x = stack[sp]
            tin[x] = k
            pre[k] = x
            k += 1
            for j in range(nChild[x], nChild[x + 1]):
                stack[sp] = childList[j]
                sp += 1
        # Preorder gives contiguous subtrees; the end of each subtree is
        # found from the subtree sizes (accumulated in reverse preorder)
        for i in range(nSet - 1, -1, -1):
            x = pre[i]
            size = 1
            for j in range(nChild[x], nChild[x + 1]):
                c = childList[j]
                size += tout[c] - tin[c]
            tout[x] = tin[x] + size

        # Removals that change distances from s
        for i in range(1, nSet):
            v = pre[i]
            # The link from v's parent: v and every node below it
            stamp += 1
            linkLoss[plink[v]] += _removal_loss(
                s, pre[tin[v]:tout[v]], a, indptr, adjN, adjW, adjL, dist,
                -1, plink[v], inS, stamp, newd, heapK, heapV, bound)
            # Patch v: the nodes below it (pairs with v itself are flux)
            if tout[v] - tin[v] > 1:
                stamp += 1
                nodeLoss[v] += _removal_loss(
                    s, pre[tin[v] + 1:tout[v]], a, indptr, adjN, adjW, adjL,
                    dist, v, -1, inS, stamp, newd, heapK, heapV, bound)

        # Reset
        for i in range(nSet):
            x = order[i]
            dist[x] = np.inf
            par[x] = -1
            plink[x] = -1
            fill[x] = 0
        nChild[:] = 0


@njit(parallel=True, cache=True)
def _pc(a, indptr, adjN, adjW, adjL, nLinks, bound, nThreads):
    n = a.shape[0]
    rowSum = np.zeros(n)
    nodeLoss = np.zeros((nThreads, n))
    linkLoss = np.zeros((nThreads, nLinks))
    for t in prange(nThreads):
        _pc_thread(t, nThreads, a, indptr, adjN, adjW, adjL, bound, rowSum,
                   nodeLoss[t], linkLoss[t])
    return rowSum, nodeLoss.sum(axis=0), linkLoss.sum(axis=0)


def _csr(n, u, v, w):
    """Undirected adjacency (both directions) with link ids."""
    lid = np.arange(len(u), dtype=np.int64)
    src = np.concatenate((u, v))
    dst = np.concatenate((v, u))
    ww = np.concatenate((w, w))
    ll = np.concatenate((lid, lid))
    order = np.argsort(src, kind='stable')
    indptr = np.zeros(n + 1, dtype=np.int64)
    np.add.at(indptr, src + 1, 1)
    indptr = np.cumsum(indptr)
    return indptr, dst[order], ww[order], ll[order]


def pc_importance(a, u, v, p, minP=1e-6, nThreads=1):
    """
    Probability of connectivity and the dPC importance of patches and links.

    Parameters
    ----------
    a : (n,) patch attributes (e.g. area), >= 0.
    u, v : (m,) patch indices (0..n-1) at the ends of each link.
    p : (m,) link probabilities in [0, 1]. Links with p = 0 carry nothing.
    minP : smallest path probability p*_ij counted (default 1e-6). 0 is exact.
        Pairs below it are left out of PC and of every removal, which
        changes each pair's term by less than a_i a_j minP and keeps the
        searches local on large networks.
    nThreads : threads for the per-source searches.

    Returns
    -------
    dict with
        pcnum : sum_i sum_j a_i a_j p*_ij
        eca : sqrt(pcnum), in the units of a
        dpc, intra, flux, connector : (n,) patch importance, in percent of pcnum
        link_dpc : (m,) link importance, in percent of pcnum
    """
    a = np.asarray(a, dtype=np.float64)
    u = np.asarray(u, dtype=np.int64)
    v = np.asarray(v, dtype=np.int64)
    p = np.asarray(p, dtype=np.float64)
    n, m = a.shape[0], u.shape[0]
    if np.any((p < 0) | (p > 1)):
        raise ValueError('Link probabilities should be between 0 and 1.')
    if np.any((u < 0) | (u >= n) | (v < 0) | (v >= n) | (u == v)):
        raise ValueError('Links should join two different patches.')
    use = p > 0
    ids = np.flatnonzero(use)
    with np.errstate(divide='ignore'):
        w = np.maximum(-np.log(p[use]), 0.0)
    indptr, adjN, adjW, adjL = _csr(n, u[use], v[use], w)
    nThreads = gd._set_threads(nThreads, max(n, 1))
    if not 0 <= minP < 1:
        raise ValueError('minP should be at least 0 and less than 1.')
    bound = -np.log(minP) if minP > 0 else np.inf
    rowSum, conn, lossUsed = _pc(a, indptr, adjN, adjW, adjL, len(ids),
                                 bound, nThreads)
    linkLoss = np.zeros(m)
    linkLoss[ids] = lossUsed
    pcnum = rowSum.sum()
    intra = a**2
    flux = 2 * (rowSum - intra)
    scale = 100 / pcnum if pcnum > 0 else 0.0
    return {'pcnum': pcnum, 'eca': np.sqrt(pcnum),
            'dpc': (intra + flux + conn) * scale, 'intra': intra * scale,
            'flux': flux * scale, 'connector': conn * scale,
            'link_dpc': linkLoss * scale}
