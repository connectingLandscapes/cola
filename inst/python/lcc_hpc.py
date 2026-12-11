# -*- coding: utf-8 -*-
"""
Least cost corridors split into tasks for HPC clusters, with the grid
backend. Gives the same corridors as lcc.py.

Five steps, each a subcommand. The number of tasks is fixed when the
run is planned, so both job arrays can be submitted at once:

  plan             Read the points and the raster's metadata and group
                   sources into spatial blocks for the pair searches.
                   Writes WORKDIR/plan.json and WORKDIR/submit_slurm.sh,
                   which submits every step with Slurm dependencies.
  pairs            Run one pair search task: from each block's sources,
                   search a window of the distance threshold and keep
                   the pairs within it.
  plan-corridors   Gather the pairs (as lcc.py picks them) and group
                   sources into corridor blocks that fit the per-task
                   memory limit, dealt out to the same number of tasks.
  run              Run one corridor task: for each block, read only its
                   window, build the corridors of the pairs it owns and
                   save the counts.
  merge            Add the counts, smooth them as lcc.py does and write
                   the GeoTIFF.

Finished blocks are skipped, so any task can be rerun after a failure
or time limit.

Lattice mode (--habitat instead of --points) models a run with npoints
random points from weighted lattice sources, as lcc.py does in lattice
mode. The plan step reads the habitat raster in strips, measures the
real reach and picks the spacing. It then sets up --runs lattice runs,
each pairing the sources of two lattices with random origins (from
--seed); every run is its own set of blocks in the same job arrays.
The merge step averages the runs and reports how much the mean changed
from the first half of the runs to all of them, which estimates the
error of the average, slightly low (0.8 to 0.94 times the true error in
tests), so set --target about 20% below the error you can accept, e.g.
0.04 (the default) for 5%. lcc.py stops adding runs once that change is
below its target; here the number of runs is fixed in the plan, so if
the change is above --target, plan again with more runs. --runs 1 runs
a single lattice with all its pairs.

If some corridor tasks did not finish (a wall-clock limit, say), merge
--completed averages only the lattice runs whose blocks all finished,
reports how many, and gives the change from the first half of those runs
to all of them. Runs are independent, so this is the average of fewer
runs; rerunning the missing tasks and merging again gives the full one.

Example:
  python lcc_hpc.py plan --points pts.shp --resistance res.tif --workdir run1 \\
      --out lcc.tif --dist 100000 --radius 2 --tolerance 1000 --tasks 50 \\
      --task-mem 16 --threads 16
  bash run1/submit_slurm.sh
or by hand, with i = 0 .. tasks - 1:
  python lcc_hpc.py pairs run1 --task i
  python lcc_hpc.py plan-corridors run1
  python lcc_hpc.py run run1 --task i
  python lcc_hpc.py merge run1
Lattice mode, modelling 300 random points from a suitability raster:
  python lcc_hpc.py plan --habitat suit.tif --smin 50 --smax 100 --npoints 300 \\
      --resistance res.tif --workdir run1 --out lcc.tif --dist 100000 \\
      --tolerance 2000 --runs 16 --seed 1 --tasks 50
@author: pj276
"""

import argparse
import math
import os
import sys
import time

import numpy as np

import grid_dijkstra as gd
import grid_tasks as gt
import lattice_sources as ls

TOOL = 'lcc'
CORRIDORS = 'corridors.json'


def _runs_for_lattice(a, rg, srcNodata, profile):
    """The plan's runs in lattice mode: each with its sources, weights,
    the number of sources in its first lattice (None for a single
    lattice) and its scale."""
    H, W = profile['height'], profile['width']
    if a.runs < 1:
        raise Exception('--runs should be at least 1.')
    fraction = ls.LCC_SPACING if a.runs > 1 else ls.LCC_SPACING_SINGLE
    getW, s, reach = gt.plan_lattice(a, rg, srcNodata, profile, a.dist, fraction, 'corridors')
    N = a.npoints
    if a.runs == 1 or s == 1:
        origins = [((s // 2, s // 2), None)]
    else:
        origins = ls.run_origins(s, a.runs, a.seed)
    unique = sorted({o for pair in origins for o in pair if o is not None})
    cells, _, _ = ls.lattice_cells(getW, (H, W), s, unique)
    cellsOf = dict(zip(unique, cells))
    runs = []
    for oa, ob in origins:
        ra, ca, wa = cellsOf[oa]
        if ob is None:
            scale = N * (N - 1) / max(wa.sum(), 1e-300)**2
            runs.append(dict(rows=ra, cols=ca, weights=wa, cross=None, scale=scale,
                             origins=[list(oa)]))
        else:
            rb, cb, wb = cellsOf[ob]
            scale = N * (N - 1) / (2 * max(wa.sum(), 1e-300) * max(wb.sum(), 1e-300))
            runs.append(dict(rows=np.r_[ra, rb], cols=np.r_[ca, cb], weights=np.r_[wa, wb],
                             cross=len(ra), scale=scale, origins=[list(oa), list(ob)]))
    print(f'{len(runs)} lattice run(s) of {min(len(r["rows"]) for r in runs):,}-'
          f'{max(len(r["rows"]) for r in runs):,} sources; seed {a.seed}', flush=True)
    return runs, s, reach


def plan(a):
    tic = time.perf_counter()
    rg = os.path.abspath(a.resistance)
    profile, srcNodata = gt.raster_info(rg, a.crs)
    H, W = profile['height'], profile['width']
    cSize = profile['transform'][0]
    gt.check_source_args(a)
    avail = (a.task_mem - gt.OVERHEAD_GB) * 2**30
    if avail <= 0:
        raise MemoryError(f'The task memory limit must be more than {gt.OVERHEAD_GB} GB.')
    lattice = None
    if a.points is not None:
        rows, cols = gt.source_cells(rg, srcNodata, gt.read_points(a.points))
        print(f'Number of valid sources = {len(rows)}', flush=True)
        runs = [dict(rows=rows, cols=cols)]
    else:
        if a.seed is None:
            a.seed = int(np.random.default_rng().integers(0, 2**31))
        runs, s, reach = _runs_for_lattice(a, rg, srcNodata, profile)
        lattice = dict(spacing=s, reach=reach, seed=a.seed, n_runs=len(runs), target=a.target,
                       npoints=a.npoints)
    maxDist = a.dist if a.dist > 0 else np.inf
    margin = gd._margin(maxDist, cSize)
    blocks, wins, blockRun = [], [], []
    srcW = 0
    for k, run in enumerate(runs):
        if run.get('cross') is None:
            b, w, srcW = gt.plan_pair_blocks(run['rows'], run['cols'], margin, (H, W), a.tasks,
                                             a.threads, avail)
        else:
            # Two-lattice run: only pairs with one end in each lattice
            # count, so only the first lattice is searched
            # (gd.lcc_cross_pairs_window())
            mc = gd._margin(gd.cross_pair_dist(a.dist, cSize)[1], cSize)
            b, w, srcW = gt.plan_pair_blocks(run['rows'], run['cols'], mc, (H, W), a.tasks,
                                             a.threads, avail, n=run['cross'])
        blocks += b
        wins.append(w)
        blockRun += [k] * len(b)
    wins = np.concatenate(wins)
    tasks = gt.assign_tasks([len(b) for b in blocks], a.tasks, keepEmpty=True)
    pRuns = []
    for run in runs:
        d = dict(rows=run['rows'].tolist(), cols=run['cols'].tolist())
        if 'weights' in run:
            d.update(weights=run['weights'].tolist(), cross=run['cross'], scale=run['scale'],
                     origins=run['origins'])
        pRuns.append(d)
    p = dict(tool=TOOL, resistance=rg, resistance_stamp=gt._stamp(rg), src_nodata=srcNodata,
             profile=gt.profile_for_plan(profile), shape=[H, W], cell_size=cSize,
             dist=a.dist, radius=a.radius, tolerance=a.tolerance, out=os.path.abspath(a.out),
             n_tasks=a.tasks, threads=a.threads, task_mem=a.task_mem, runs=pRuns,
             lattice=lattice, blocks=[b.tolist() for b in blocks], block_run=blockRun,
             windows=wins.tolist(), tasks=tasks)
    gt.write_plan(a.workdir, p)
    winCells = (wins[:, 1] - wins[:, 0]) * (wins[:, 3] - wins[:, 2])
    print(f'Pair searches: {len(blocks)} block(s) in {a.tasks} task(s); search window up to '
          f'{srcW:,} cells; largest block window {winCells.max():,} cells', flush=True)
    write_slurm(a, p)
    print(f'Planning took {time.perf_counter() - tic:.1f} s', flush=True)


def write_slurm(a, p):
    wd = os.path.abspath(a.workdir)
    me = os.path.abspath(__file__)
    py = sys.executable
    logs = os.path.join(wd, 'logs')
    n = p['n_tasks']
    common = (f'--cpus-per-task={a.threads} --mem={int(math.ceil(a.task_mem))}G '
              f'--time=04:00:00')
    text = f"""#!/bin/bash
# Submits every step of the lcc run in {wd},
# each starting when the one before has finished.
# Check the partition, time limits and environment for your cluster,
# then run: bash {os.path.join(wd, 'submit_slurm.sh')}
# If a task fails, rerun it by hand (python {me} pairs|run {wd} --task i),
# then submit the remaining steps.
set -e
j1=$(sbatch --parsable --job-name=lcc_pairs --array=0-{n - 1} {common} \\
     --output={logs}/pairs_%a.log \\
     --wrap="{py} {me} pairs {wd} --threads {a.threads}")
j2=$(sbatch --parsable --job-name=lcc_plan --dependency=afterok:$j1 \\
     --mem={int(math.ceil(a.task_mem))}G --time=01:00:00 --output={logs}/plan_corridors.log \\
     --wrap="{py} {me} plan-corridors {wd}")
j3=$(sbatch --parsable --job-name=lcc_run --dependency=afterok:$j2 --array=0-{n - 1} {common} \\
     --output={logs}/run_%a.log \\
     --wrap="{py} {me} run {wd} --threads {a.threads}")
sbatch --job-name=lcc_merge --dependency=afterok:$j3 --mem={int(math.ceil(a.task_mem))}G \\
     --time=01:00:00 --output={logs}/merge.log \\
     --wrap="{py} {me} merge {wd} --mem {a.task_mem}"
"""
    os.makedirs(logs, exist_ok=True)
    with open(os.path.join(wd, 'submit_slurm.sh'), 'w', newline='\n') as fh:
        fh.write(text)


def _run_sources(p, k):
    run = p['runs'][k]
    return np.array(run['rows'], dtype=np.int64), np.array(run['cols'], dtype=np.int64)


def pairs(a):
    """Pairs (i, j), i < j, with 0 < d(i, j) <= dist from i's search, as
    lcc_pairs() picks them from cost_distance_matrix_window(). In
    two-lattice runs, searches from the first lattice to the second
    (gd.cross_block_pairs()); pairs just past the threshold are saved for
    plan-corridors to check from their other end."""
    tic = time.perf_counter()
    p = gt.read_plan(a.workdir, TOOL)
    task = gt.task_index(a.task, len(p['tasks']))
    nThreads = a.threads or p['threads']
    todo = [b for b in p['tasks'][task]
            if not os.path.exists(gt.part_path(a.workdir, b, 'pairs'))]
    print(f'Task {task}: {len(p["tasks"][task])} pair block(s), {len(todo)} to do', flush=True)
    src = {}
    for b in todo:
        k = p['block_run'][b]
        if k not in src:
            src[k] = _run_sources(p, k)
        rows, cols = src[k]
        r0, r1, c0, c1 = p['windows'][b]
        idx = np.array(p['blocks'][b], dtype=np.int64)
        win = gt.read_window(p['resistance'], p['src_nodata'], r0, r1, c0, c1)
        cross = p['runs'][k].get('cross')
        if cross is None:
            pr, nTgt = gd.block_pairs(win, r0, c0, rows, cols, idx, p['cell_size'], p['dist'],
                                      nThreads)
            near = np.zeros((0, 2), dtype=np.int64)
        else:
            pr, near, nTgt = gd.cross_block_pairs(win, r0, c0, rows, cols, idx, cross,
                                                  p['cell_size'], p['dist'], nThreads)
        del win
        gt._save_atomic(gt.part_path(a.workdir, b, 'pairs'), pairs=pr, near=near)
        print(f'Pair block {b}: {len(idx)} source(s), {nTgt} target(s), {len(pr):,} pairs, '
              f'window {r1 - r0} x {c1 - c0}, {time.perf_counter() - tic:.1f} s', flush=True)
    print(f'Task {task} took {time.perf_counter() - tic:.1f} s', flush=True)


def _pairs_path(workdir, k):
    return os.path.join(workdir, f'pairs_{k:04d}.npy')


def plan_corridors(a):
    tic = time.perf_counter()
    p = gt.read_plan(a.workdir, TOOL)
    gt.check_done(a.workdir, p['tasks'], len(p['blocks']), 'pairs')
    R = gd.lcc_radius(p['dist'], p['tolerance'])
    margin = gd._margin(R, p['cell_size'])
    avail = (p['task_mem'] - gt.OVERHEAD_GB) * 2**30
    srcW = gt.source_window(margin, p['shape'])
    blocks, windows, blockRun, cost, caps = [], [], [], [], []
    nPartners, need, nTotal = 0, 0, 0
    for k, run in enumerate(p['runs']):
        parts, near = [np.zeros((0, 2), dtype=np.int64)], [np.zeros((0, 2), dtype=np.int64)]
        for b in np.flatnonzero(np.array(p['block_run']) == k):
            with np.load(gt.part_path(a.workdir, int(b), 'pairs')) as z:
                parts.append(z['pairs'])
                if 'near' in z.files:
                    near.append(z['near'])
        near = np.concatenate(near).reshape(-1, 2)
        if len(near):
            # Pairs just past the threshold from the first lattice's
            # searches: check them from their other end
            rows, cols = _run_sources(p, k)
            parts.append(gd.check_near_pairs(
                lambda r0, r1, c0, c1: gt.read_window(p['resistance'], p['src_nodata'],
                                                      r0, r1, c0, c1),
                p['shape'], rows, cols, near, p['cell_size'], p['dist']))
        pr = np.concatenate(parts).reshape(-1, 2)
        # Sorted by i, then j, as lcc_pairs() gives them
        pr = np.unique(pr, axis=0).astype(np.int64)
        if run.get('cross') is not None:
            # Two-lattice run: only pairs with one end in each lattice
            pr = pr[(pr[:, 0] < run['cross']) != (pr[:, 1] < run['cross'])]
        np.save(_pairs_path(a.workdir, k), pr)
        caps.append(0)
        if len(pr) == 0:
            continue
        nTotal += len(pr)
        rows, cols = _run_sources(p, k)
        pl = gt.plan_corridor_blocks(rows, cols, pr, margin, p['shape'], p['n_tasks'], avail)
        W = (pl['windows'][:, 1] - pl['windows'][:, 0]) * (pl['windows'][:, 3] - pl['windows'][:, 2])
        # Searches from block sources and partners, and corridor counting
        # over the window for each pair
        cost += [(len(b) + int(pl['nPartners'][j])) * min(srcW, int(W[j])) + int(pl['nOwned'][j]) *
                 int(W[j]) for j, b in enumerate(pl['blocks'])]
        blocks += [b.tolist() for b in pl['blocks']]
        windows += pl['windows'].tolist()
        blockRun += [k] * len(pl['blocks'])
        caps[k] = int(pl['cap'])
        nPartners += int(pl['nPartners'].sum())
        need = max(need, pl['need'])
    if nTotal == 0:
        raise Exception('No source points are within the threshold distance. You may want to '
                        'increase the distance threshold.')
    print(f'Calculating {nTotal} corridors', flush=True)
    tasks = gt.assign_tasks(cost, p['n_tasks'], keepEmpty=True)
    c = dict(tool=TOOL, resistance=p['resistance'], resistance_stamp=p['resistance_stamp'],
             blocks=blocks, windows=windows, block_run=blockRun, caps=caps, tasks=tasks)
    gt.write_plan(a.workdir, c, CORRIDORS)
    Wc = np.array([(w[1] - w[0]) * (w[3] - w[2]) for w in windows])
    print(f'Corridors: {len(blocks)} block(s) of up to {max(caps)} sources in '
          f'{p["n_tasks"]} task(s); largest window {Wc.max():,} cells; '
          f'{nPartners:,} partner searches; estimated peak per task '
          f'{need / 2**30 + gt.OVERHEAD_GB:.3g} GB', flush=True)
    print(f'Planning corridors took {time.perf_counter() - tic:.1f} s', flush=True)


def _corridor_run(a, p, c, k):
    """Sources, weights, scale and owned pairs of run k, with the local
    index of each of its corridor blocks."""
    run = p['runs'][k]
    rows, cols = _run_sources(p, k)
    weights = np.array(run['weights']) if 'weights' in run else None
    pr = np.load(_pairs_path(a.workdir, k))
    mine = [j for j, r in enumerate(c['block_run']) if r == k]
    blocks = [np.array(c['blocks'][j], dtype=np.int64) for j in mine]
    blockOf = np.full(len(rows), -1, dtype=np.int64)
    for i, b in enumerate(blocks):
        blockOf[b] = i
    own, oth, ownBlock, cross = gd.owned_pairs(blockOf, pr)
    return dict(rows=rows, cols=cols, weights=weights, scale=run.get('scale', 1.0),
                blocks=blocks, local={j: i for i, j in enumerate(mine)}, blockOf=blockOf,
                own=own, oth=oth, ownBlock=ownBlock, cross=cross, cap=c['caps'][k])


def run(a):
    tic = time.perf_counter()
    p = gt.read_plan(a.workdir, TOOL)
    c = gt.read_plan(a.workdir, TOOL, CORRIDORS)
    task = gt.task_index(a.task, len(c['tasks']))
    nThreads = a.threads or p['threads']
    todo = [k for k in c['tasks'][task]
            if not os.path.exists(gt.part_path(a.workdir, k, 'corridors'))]
    print(f'Task {task}: {len(c["tasks"][task])} corridor block(s), {len(todo)} to do',
          flush=True)
    if not todo:
        return
    R = gd.lcc_radius(p['dist'], p['tolerance'])
    cache = {}
    for k in todo:
        tb = time.perf_counter()
        j = c['block_run'][k]
        if j not in cache:
            cache = {j: _corridor_run(a, p, c, j)}
        cr = cache[j]
        i = cr['local'][k]
        r0, r1, c0, c1 = c['windows'][k]
        rw = gt.read_window(p['resistance'], p['src_nodata'], r0, r1, c0, c1)
        win = gd.Window(rw, 0, r1 - r0, 0, c1 - c0)
        weighted = cr['weights'] is not None
        counts = np.zeros(rw.shape, dtype=np.float32 if weighted else np.int64)
        sk = cr['ownBlock'] == i
        nPart, nPairs = gd.lcc_block(win, cr['rows'] - r0, cr['cols'] - c0, cr['blocks'][i],
                                     cr['own'][sk], cr['oth'][sk], cr['cross'][sk],
                                     cr['blockOf'], cr['cap'], p['cell_size'], R,
                                     p['tolerance'], counts, nThreads, cr['weights'])
        del win, rw
        if weighted:
            counts *= cr['scale']
        elif counts.max(initial=0) >= 2**31:
            raise OverflowError('Corridor counts do not fit 32 bits.')
        else:
            counts = counts.astype(np.int32)
        gt.save_part(a.workdir, k, counts, r0, c0, 'corridors')
        print(f'Corridor block {k}: {len(cr["blocks"][i])} sources, {nPart} partner sources, '
              f'{nPairs:,} corridors, window {r1 - r0} x {c1 - c0}, '
              f'{time.perf_counter() - tb:.1f} s', flush=True)
    print(f'Task {task} took {time.perf_counter() - tic:.1f} s', flush=True)


def merge(a):
    tic = time.perf_counter()
    p = gt.read_plan(a.workdir, TOOL)
    c = gt.read_plan(a.workdir, TOOL, CORRIDORS)
    lat = p.get('lattice')
    nBlocks = len(c['blocks'])
    miss, missTasks = gt.missing_report(a.workdir, c['tasks'], nBlocks, 'corridors')
    if a.completed and (lat is None or lat['n_runs'] == 1):
        raise Exception('--completed needs lattice mode with more than one run.')
    if miss and not a.completed:
        hint = ('; or merge the runs that finished with --completed' if lat is not None and
                lat['n_runs'] > 1 else '')
        raise Exception(f'{len(miss)} block(s) not finished; rerun task(s) '
                        f'{",".join(map(str, missTasks))}{hint}.')
    if lat is None:
        counts = gt.sum_parts(a.workdir, p['shape'], len(c['blocks']), memGB=a.mem,
                              kind='corridors', dtype=np.int64)
        extra = []
    else:
        # Mean of the runs; with more than one run, also the mean of the
        # first half of them, for the change estimate. With --completed,
        # only the runs whose corridor blocks have all finished (a run
        # with no corridors has no blocks and counts as finished).
        nPlan = lat['n_runs']
        blockRun = np.array(c['block_run'], dtype=np.int64)
        unfinished = set(blockRun[sorted(miss)].tolist()) if miss else set()
        done = [k for k in range(nPlan) if k not in unfinished]
        if not done:
            raise Exception(f'No lattice run has finished; rerun task(s) '
                            f'{",".join(map(str, missTasks))}.')
        K = len(done)
        if K < nPlan:
            print(f'Merging the {K} of {nPlan} lattice runs that finished; rerun task(s) '
                  f'{",".join(map(str, missTasks))} and merge again for all of them',
                  flush=True)
        mem = a.mem / 2 if K > 1 else a.mem
        blocksOf = lambda runs: np.flatnonzero(np.isin(blockRun, runs)).tolist()
        counts = gt.sum_parts(a.workdir, p['shape'], nBlocks, memGB=mem, kind='corridors',
                              dtype=np.float64, blocks=blocksOf(done))
        counts /= K
        extra = []
        if K > 1:
            half = gt.sum_parts(a.workdir, p['shape'], nBlocks, memGB=mem, kind='corridors',
                                dtype=np.float64, blocks=blocksOf(done[:K // 2]),
                                name='half_tmp.npy')
            half /= K // 2
            band = int(np.ceil(lat['reach'] / p['cell_size']))
            delta = gt.change_strips(lambda r0, r1: counts[r0:r1], lambda r0, r1: half[r0:r1],
                                     p['shape'], band)
            extra = [half]
            if delta < lat['target']:
                print(f'Change from {K // 2} to {K} lattice runs: {100 * delta:.2f}% (target '
                      f'{100 * lat["target"]:.2f}%): converged', flush=True)
            else:
                more = ('finish the remaining runs and merge again, or ' if K < nPlan else '')
                print(f'Change from {K // 2} to {K} lattice runs: {100 * delta:.2f}%, above the '
                      f'{100 * lat["target"]:.2f}% target. The change estimates the error of '
                      f'the average; to reduce it, {more}plan again with --runs {2 * K} '
                      f'or use a finer spacing.', flush=True)
    out = a.out or p['out']
    gt.write_surface(gt.smoothed(counts, p['radius'], a.mem), out, gt.plan_profile(p),
                     quantiles=False)
    gt.drop_sum(counts)
    for x in extra:
        gt.drop_sum(x)
    print(f'Wrote {out}', flush=True)
    print(f'Merging took {time.perf_counter() - tic:.1f} s', flush=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    s = sub.add_parser('plan', help='plan the pair search tasks')
    s.add_argument('--points', help='source points, .csv or .xy (x, y) or .shp')
    gt.add_lattice_args(s)
    s.add_argument('--runs', type=int, default=16,
                   help='lattice mode: lattice runs to average (default 16); 1 for a single lattice')
    s.add_argument('--seed', type=int, help='lattice mode: seed for the lattice origins '
                   '(default: drawn at random and recorded in the plan)')
    s.add_argument('--target', type=float, default=0.04,
                   help='lattice mode: target for the change from half the runs to all '
                   '(default 0.04, for about 5%%); the change reads slightly low, so set this '
                   'about 20%% below the error you can accept')
    s.add_argument('--resistance', required=True, help='resistance grid')
    s.add_argument('--workdir', required=True, help='directory for the plan and partials')
    s.add_argument('--out', required=True, help='output GeoTIFF')
    s.add_argument('--dist', type=float, required=True,
                   help='distance threshold (cost units); 0 for none')
    s.add_argument('--radius', type=int, default=0, help='Gaussian smoother radius in cells')
    s.add_argument('--tolerance', type=int, default=0, help='corridor tolerance (cost units)')
    s.add_argument('--crs', default='None', help='CRS for grids without one, e.g. EPSG:5070')
    s.add_argument('--tasks', type=int, required=True, help='number of tasks in each array')
    s.add_argument('--task-mem', type=float, default=8, help='memory per task, GB')
    s.add_argument('--threads', type=int, default=1, help='threads per task')
    for name, hlp in (('pairs', 'run one pair search task'), ('run', 'run one corridor task')):
        s = sub.add_parser(name, help=hlp)
        s.add_argument('workdir')
        s.add_argument('--task', type=int, help='task index; default SLURM_ARRAY_TASK_ID')
        s.add_argument('--threads', type=int, help='threads; default from the plan')
    s = sub.add_parser('plan-corridors', help='gather pairs and plan the corridor tasks')
    s.add_argument('workdir')
    s = sub.add_parser('merge', help='merge corridor counts into the output')
    s.add_argument('workdir')
    s.add_argument('--out', help='output GeoTIFF; default from the plan')
    s.add_argument('--mem', type=float, default=8, help='memory budget, GB')
    s.add_argument('--completed', action='store_true',
                   help='lattice mode: average only the runs whose corridor blocks have all '
                   'finished, for a usable surface when some tasks did not')
    a = ap.parse_args(argv)
    {'plan': plan, 'pairs': pairs, 'plan-corridors': plan_corridors, 'run': run,
     'merge': merge}[a.cmd](a)


if __name__ == '__main__':
    main()
