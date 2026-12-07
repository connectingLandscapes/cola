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

TOOL = 'lcc'
CORRIDORS = 'corridors.json'


def _max_dist(p):
    return p['dist'] if p['dist'] > 0 else np.inf


def plan(a):
    tic = time.perf_counter()
    rg = os.path.abspath(a.resistance)
    profile, srcNodata = gt.raster_info(rg, a.crs)
    H, W = profile['height'], profile['width']
    cSize = profile['transform'][0]
    rows, cols = gt.source_cells(rg, srcNodata, gt.read_points(a.points))
    print(f'Number of valid sources = {len(rows)}', flush=True)
    avail = (a.task_mem - gt.OVERHEAD_GB) * 2**30
    if avail <= 0:
        raise MemoryError(f'The task memory limit must be more than {gt.OVERHEAD_GB} GB.')
    maxDist = a.dist if a.dist > 0 else np.inf
    margin = gd._margin(maxDist, cSize)
    blocks, wins, srcW = gt.plan_pair_blocks(rows, cols, margin, (H, W), a.tasks, a.threads,
                                             avail)
    tasks = gt.assign_tasks([len(b) for b in blocks], a.tasks, keepEmpty=True)
    p = dict(tool=TOOL, resistance=rg, resistance_stamp=gt._stamp(rg), src_nodata=srcNodata,
             profile=gt.profile_for_plan(profile), shape=[H, W], cell_size=cSize,
             dist=a.dist, radius=a.radius, tolerance=a.tolerance, out=os.path.abspath(a.out),
             n_tasks=a.tasks, threads=a.threads, task_mem=a.task_mem,
             rows=rows.tolist(), cols=cols.tolist(),
             blocks=[b.tolist() for b in blocks], windows=wins.tolist(), tasks=tasks)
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


def pairs(a):
    """Pairs (i, j), i < j, with 0 < d(i, j) <= dist from i's search, as
    lcc_pairs() picks them from cost_distance_matrix_window()."""
    tic = time.perf_counter()
    p = gt.read_plan(a.workdir, TOOL)
    task = gt.task_index(a.task, len(p['tasks']))
    rows, cols = np.array(p['rows'], dtype=np.int64), np.array(p['cols'], dtype=np.int64)
    nThreads = a.threads or p['threads']
    maxDist = _max_dist(p)
    todo = [b for b in p['tasks'][task]
            if not os.path.exists(gt.part_path(a.workdir, b, 'pairs'))]
    print(f'Task {task}: {len(p["tasks"][task])} pair block(s), {len(todo)} to do', flush=True)
    for b in todo:
        r0, r1, c0, c1 = p['windows'][b]
        idx = np.array(p['blocks'][b], dtype=np.int64)
        tgt = np.flatnonzero((rows >= r0) & (rows < r1) & (cols >= c0) & (cols < c1))
        win = gt.read_window(p['resistance'], p['src_nodata'], r0, r1, c0, c1)
        D = gd.target_distances_window(win, rows[idx] - r0, cols[idx] - c0, rows[tgt] - r0,
                                       cols[tgt] - c0, p['cell_size'], maxDist, nThreads)
        del win
        if p['dist'] > 0:
            ok = (D > 0) & (D <= p['dist'])
        else:
            ok = (D > 0) & np.isfinite(D)
        ii, jj = np.nonzero(ok)
        gi, gj = idx[ii], tgt[jj]
        pr = np.unique(np.column_stack([np.minimum(gi, gj), np.maximum(gi, gj)]), axis=0)
        gt._save_atomic(gt.part_path(a.workdir, b, 'pairs'), pairs=pr.astype(np.int64))
        print(f'Pair block {b}: {len(idx)} source(s), {len(tgt)} target(s), {len(pr):,} pairs, '
              f'window {r1 - r0} x {c1 - c0}, {time.perf_counter() - tic:.1f} s', flush=True)
    print(f'Task {task} took {time.perf_counter() - tic:.1f} s', flush=True)


def plan_corridors(a):
    tic = time.perf_counter()
    p = gt.read_plan(a.workdir, TOOL)
    gt.check_done(a.workdir, p['tasks'], len(p['blocks']), 'pairs')
    parts = []
    for b in range(len(p['blocks'])):
        with np.load(gt.part_path(a.workdir, b, 'pairs')) as z:
            parts.append(z['pairs'])
    pr = np.concatenate(parts).reshape(-1, 2)
    # Sorted by i, then j, as lcc_pairs() gives them
    pr = np.unique(pr, axis=0).astype(np.int64)
    if len(pr) == 0:
        raise Exception('No source points are within the threshold distance. You may want to '
                        'increase the distance threshold.')
    print(f'Calculating {len(pr)} corridors', flush=True)
    rows, cols = np.array(p['rows'], dtype=np.int64), np.array(p['cols'], dtype=np.int64)
    R = gd.lcc_radius(p['dist'], p['tolerance'])
    margin = gd._margin(R, p['cell_size'])
    avail = (p['task_mem'] - gt.OVERHEAD_GB) * 2**30
    pl = gt.plan_corridor_blocks(rows, cols, pr, margin, p['shape'], p['n_tasks'], avail)
    srcW = gt.source_window(margin, p['shape'])
    W = (pl['windows'][:, 1] - pl['windows'][:, 0]) * (pl['windows'][:, 3] - pl['windows'][:, 2])
    # Searches from block sources and partners, and corridor counting
    # over the window for each pair
    cost = [(len(b) + int(pl['nPartners'][k])) * min(srcW, int(W[k])) + int(pl['nOwned'][k]) *
            int(W[k]) for k, b in enumerate(pl['blocks'])]
    tasks = gt.assign_tasks(cost, p['n_tasks'], keepEmpty=True)
    np.save(os.path.join(a.workdir, 'pairs.npy'), pr)
    c = dict(tool=TOOL, resistance=p['resistance'], resistance_stamp=p['resistance_stamp'],
             blocks=[b.tolist() for b in pl['blocks']], windows=pl['windows'].tolist(),
             cap=int(pl['cap']), tasks=tasks)
    gt.write_plan(a.workdir, c, CORRIDORS)
    print(f'Corridors: {len(pl["blocks"])} block(s) of up to {pl["cap"]} sources in '
          f'{p["n_tasks"]} task(s); largest window {W.max():,} cells; '
          f'{int(pl["nPartners"].sum()):,} partner searches; estimated peak per task '
          f'{pl["need"] / 2**30 + gt.OVERHEAD_GB:.3g} GB', flush=True)
    print(f'Planning corridors took {time.perf_counter() - tic:.1f} s', flush=True)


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
    rows, cols = np.array(p['rows'], dtype=np.int64), np.array(p['cols'], dtype=np.int64)
    pr = np.load(os.path.join(a.workdir, 'pairs.npy'))
    blocks = [np.array(b, dtype=np.int64) for b in c['blocks']]
    blockOf = np.full(len(rows), -1, dtype=np.int64)
    for k, b in enumerate(blocks):
        blockOf[b] = k
    own, oth, ownBlock, cross = gd.owned_pairs(blockOf, pr)
    R = gd.lcc_radius(p['dist'], p['tolerance'])
    for k in todo:
        tb = time.perf_counter()
        r0, r1, c0, c1 = c['windows'][k]
        rw = gt.read_window(p['resistance'], p['src_nodata'], r0, r1, c0, c1)
        win = gd.Window(rw, 0, r1 - r0, 0, c1 - c0)
        counts = np.zeros(rw.shape, dtype=np.int64)
        sk = ownBlock == k
        nPart, nPairs = gd.lcc_block(win, rows - r0, cols - c0, blocks[k], own[sk], oth[sk],
                                     cross[sk], blockOf, c['cap'], p['cell_size'], R,
                                     p['tolerance'], counts, nThreads)
        del win, rw
        if counts.max(initial=0) >= 2**31:
            raise OverflowError('Corridor counts do not fit 32 bits.')
        gt.save_part(a.workdir, k, counts.astype(np.int32), r0, c0, 'corridors')
        print(f'Corridor block {k}: {len(blocks[k])} sources, {nPart} partner sources, '
              f'{nPairs:,} corridors, window {r1 - r0} x {c1 - c0}, '
              f'{time.perf_counter() - tb:.1f} s', flush=True)
    print(f'Task {task} took {time.perf_counter() - tic:.1f} s', flush=True)


def merge(a):
    tic = time.perf_counter()
    p = gt.read_plan(a.workdir, TOOL)
    c = gt.read_plan(a.workdir, TOOL, CORRIDORS)
    gt.check_done(a.workdir, c['tasks'], len(c['blocks']), 'corridors')
    counts = gt.sum_parts(a.workdir, p['shape'], len(c['blocks']), memGB=a.mem,
                          kind='corridors', dtype=np.int64)
    out = a.out or p['out']
    gt.write_surface(gt.smoothed(counts, p['radius'], a.mem), out, gt.plan_profile(p),
                     quantiles=False)
    gt.drop_sum(counts)
    print(f'Wrote {out}', flush=True)
    print(f'Merging took {time.perf_counter() - tic:.1f} s', flush=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    s = sub.add_parser('plan', help='plan the pair search tasks')
    s.add_argument('--points', required=True, help='source points, .csv or .xy (x, y) or .shp')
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
    a = ap.parse_args(argv)
    {'plan': plan, 'pairs': pairs, 'plan-corridors': plan_corridors, 'run': run,
     'merge': merge}[a.cmd](a)


if __name__ == '__main__':
    main()
