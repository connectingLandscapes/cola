# -*- coding: utf-8 -*-
"""
Check patch_network.pc_importance against a brute-force reference that
recomputes the whole network for every removed patch and link.

Run with pytest, or directly:
    python inst/python/tests/test_patch_network.py
"""
import heapq
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PYDIR = os.path.dirname(HERE)
sys.path.insert(0, PYDIR)

import patch_network as pn

RTOL = 1e-9


def ref_pcnum(a, u, v, p, banNode=-1, banLink=-1, minP=0.0):
    """
    sum_i sum_j a_i a_j p*_ij with max-product paths, by brute force,
    leaving out pairs with p*_ij < minP.
    """
    n = len(a)
    adj = [[] for _ in range(n)]
    for l, (x, y, q) in enumerate(zip(u, v, p)):
        if l == banLink or q <= 0 or x == banNode or y == banNode:
            continue
        adj[x].append((y, q))
        adj[y].append((x, q))
    tot = 0.0
    for s in range(n):
        if s == banNode:
            continue
        best = np.zeros(n)
        best[s] = 1.0
        heap = [(-1.0, s)]
        done = np.zeros(n, bool)
        while heap:
            negq, x = heapq.heappop(heap)
            if done[x]:
                continue
            done[x] = True
            for y, q in adj[x]:
                c = -negq * q
                if c > best[y]:
                    best[y] = c
                    heapq.heappush(heap, (-c, y))
        for t in range(n):
            if t != banNode and best[t] >= minP:
                tot += a[s] * a[t] * best[t]
    return tot


def ref_importance(a, u, v, p, minP=0.0):
    pc = ref_pcnum(a, u, v, p, minP=minP)
    dpc = np.array([100 * (pc - ref_pcnum(a, u, v, p, banNode=k, minP=minP)) / pc
                    for k in range(len(a))])
    ldpc = np.array([100 * (pc - ref_pcnum(a, u, v, p, banLink=l, minP=minP)) / pc
                     for l in range(len(u))])
    return pc, dpc, ldpc


def random_network(seed, n=25, m=50, ties=False):
    rng = np.random.default_rng(seed)
    a = rng.uniform(1, 100, n)
    u = rng.integers(0, n, m)
    v = rng.integers(0, n, m)
    keep = u != v
    u, v = u[keep], v[keep]
    if ties:
        # Probabilities from integer weights: many equal-length paths
        p = np.exp(-rng.integers(0, 4, len(u)).astype(float) * 0.5)
    else:
        p = rng.uniform(0.01, 1, len(u))
    # Some links that carry nothing, and duplicates of existing links
    p[rng.random(len(u)) < 0.1] = 0.0
    dup = rng.integers(0, len(u), 5)
    u = np.concatenate((u, u[dup]))
    v = np.concatenate((v, v[dup]))
    p = np.concatenate((p, p[dup] * rng.choice([1.0, 0.5], 5)))
    return a, u, v, p


CASES = [dict(seed=s, ties=t) for s in range(6) for t in (False, True)]


def check(a, u, v, p, nThreads=1, minP=0.0):
    pc, dpc, ldpc = ref_importance(a, u, v, p, minP=minP)
    res = pn.pc_importance(a, u, v, p, minP=minP, nThreads=nThreads)
    assert np.isclose(res['pcnum'], pc, rtol=RTOL), (res['pcnum'], pc)
    assert np.isclose(res['eca'], np.sqrt(pc), rtol=RTOL)
    assert np.allclose(res['dpc'], dpc, rtol=RTOL, atol=1e-9)
    assert np.allclose(res['link_dpc'], ldpc, rtol=RTOL, atol=1e-9)
    parts = res['intra'] + res['flux'] + res['connector']
    assert np.allclose(parts, res['dpc'], rtol=RTOL, atol=1e-12)
    assert np.all(res['connector'] >= -1e-9)
    return res


def test_pc_importance_matches_brute_force():
    for c in CASES:
        a, u, v, p = random_network(c['seed'], ties=c['ties'])
        check(a, u, v, p, nThreads=1 + c['seed'] % 3)


def test_pc_importance_min_probability():
    # Random probabilities, so no path probability sits exactly at minP
    for seed in range(6):
        a, u, v, p = random_network(seed)
        for minP in (1e-3, 0.05, 0.3):
            check(a, u, v, p, nThreads=2, minP=minP)


def test_pc_importance_special_cases():
    # A chain: the middle patch and both links are connectors
    a = np.array([10.0, 1.0, 10.0])
    u, v = np.array([0, 1]), np.array([1, 2])
    res = check(a, u, v, np.array([0.5, 0.5]))
    assert res['connector'][1] > 0 and res['connector'][0] == 0
    # Two parallel links with the same probability: each is redundant
    res = check(a[:2], np.array([0, 0]), np.array([1, 1]), np.array([0.3, 0.3]))
    assert np.allclose(res['link_dpc'], 0)
    # Probability 1 links, a link with probability 0, and an isolated patch
    a = np.array([5.0, 3.0, 2.0, 7.0])
    check(a, np.array([0, 1, 2]), np.array([1, 2, 0]), np.array([1.0, 1.0, 0.0]))
    # No links at all: only intra
    res = check(a, np.array([], int), np.array([], int), np.array([]))
    assert np.allclose(res['flux'], 0) and np.allclose(res['dpc'], res['intra'])


def test_link_probability_matches_kernel():
    cost = np.array([0.0, 10.0, 50.0, 99.0, 100.0, 150.0])
    assert np.allclose(pn.link_probability(cost, 'linear', 100),
                       np.maximum(1 - cost / 100, 0))
    g = pn.link_probability(cost, 'gaussian', 100)
    assert g[0] == 1 and g[-1] == 0 and np.all(np.diff(g) <= 0)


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
