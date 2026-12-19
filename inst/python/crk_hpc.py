# -*- coding: utf-8 -*-
"""
Cumulative resistant kernels split into tasks for HPC clusters, with
the grid backend. Gives the same surface as crk.py.

Three steps, each a subcommand:

  plan   Read the points and the raster's metadata, group sources into
         spatial blocks whose windows fit the per-task memory limit, and
         deal the blocks out to tasks. Writes WORKDIR/plan.json and an
         example Slurm job array script, WORKDIR/submit_slurm.sh.
  run    Run one task: for each of its blocks, read only the block's
         window of the raster, compute the kernels and save a partial
         surface to WORKDIR/parts. Finished blocks are skipped, so a task
         can be rerun after a failure or time limit.
  merge  Add the partials in block order and write the surface and its
         quantiles csv as crk.py does.

Lattice mode (--habitat instead of --points) puts weighted sources on a
lattice instead, as crk.py does in lattice mode: the plan step reads the
habitat raster in strips, measures the real reach and picks the spacing,
and each task scales its kernels by npoints / (total lattice weight).

Example:
  python crk_hpc.py plan --points pts.shp --resistance res.tif --workdir run1 \\
      --dist 100000 --shape linear --tasks 50 --task-mem 16 --threads 16
  python crk_hpc.py run run1 --task 0 --threads 16      (one per task, or
      sbatch run1/submit_slurm.sh, which reads SLURM_ARRAY_TASK_ID)
  python crk_hpc.py merge run1 --out crk.tif --mem 16
Lattice mode, modelling 300 random points from a suitability raster:
  python crk_hpc.py plan --habitat suit.tif --smin 50 --smax 100 --npoints 300       --resistance res.tif --workdir run1 --dist 100000 --tasks 50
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

TOOL = 'crk'


def plan(a):
    tic = time.perf_counter()
    rg = os.path.abspath(a.resistance)
    profile, srcNodata = gt.raster_info(rg, a.crs)
    H, W = profile['height'], profile['width']
    cSize = profile['transform'][0]
    gt.check_source_args(a)
    weights, scale = None, 1.0
    if a.points is not None:
        rows, cols = gt.source_cells(rg, srcNodata, gt.read_points(a.points))
        print(f'Number of valid sources = {len(rows)}', flush=True)
    else:
        fraction = ls.CRK_SPACING_GAUSSIAN if a.shape == 'gaussian' else ls.CRK_SPACING
        getW, s, reach = gt.plan_lattice(a, rg, srcNodata, profile, a.dist, fraction, 'kernels')
        (rows, cols, weights), = ls.lattice_cells(getW, (H, W), s, [(s // 2, s // 2)])[0]
        if len(rows) == 0:
            raise Exception('No lattice sources fall on habitat. Use a finer spacing.')
        scale = a.npoints / weights.sum()
        print(f'Lattice of {len(rows):,} sources, total weight {weights.sum():,.2f}, '
              f'scale {scale:.6g}', flush=True)
    shape, dThreshold, kCut, maxDist, volConst = gd._kernel_params(a.shape, a.dist, a.tkv, a.kvol)
    margin = gd._margin(maxDist, cSize)
    avail = (a.task_mem - gt.OVERHEAD_GB) * 2**30
    if avail <= 0:
        raise MemoryError(f'The task memory limit must be more than {gt.OVERHEAD_GB} GB.')
    blocks, wins, srcW = gt.plan_crk_blocks(rows, cols, margin, (H, W), a.tasks, avail)
    tasks = gt.assign_tasks([len(b) for b in blocks], a.tasks)
    p = dict(tool=TOOL, resistance=rg, resistance_stamp=gt._stamp(rg), src_nodata=srcNodata,
             profile=gt.profile_for_plan(profile),
             shape=[H, W], cell_size=cSize, dist=a.dist, kernel=a.shape, tkv=a.tkv,
             kvol=a.kvol, task_mem=a.task_mem, rows=rows.tolist(), cols=cols.tolist(),
             blocks=[b.tolist() for b in blocks], windows=wins.tolist(), tasks=tasks)
    if weights is not None:
        p.update(weights=weights.tolist(), scale=scale)
    gt.write_plan(a.workdir, p)
    winCells = (wins[:, 1] - wins[:, 0]) * (wins[:, 3] - wins[:, 2])
    perTask = [sum(len(blocks[b]) for b in t) for t in tasks]
    print(f'{len(blocks)} block(s) in {len(tasks)} task(s); search window up to {srcW:,} cells; '
          f'largest block window {winCells.max():,} cells; '
          f'sources per task {min(perTask)}-{max(perTask)}', flush=True)
    if len(tasks) < a.tasks:
        print(f'Fewer blocks than the {a.tasks} tasks asked for; using {len(tasks)}.', flush=True)
    write_slurm(a, len(tasks))
    print(f'Planning took {time.perf_counter() - tic:.1f} s', flush=True)


def write_slurm(a, nTasks):
    wd = os.path.abspath(a.workdir)
    me = os.path.abspath(__file__)
    text = f"""#!/bin/bash
# Example Slurm job array for {wd}.
# Check the partition, time limit and environment for your cluster,
# then submit with: sbatch {os.path.join(wd, 'submit_slurm.sh')}
# After all tasks finish: python {me} merge {wd} --out OUTPUT.tif
#SBATCH --job-name=crk
#SBATCH --array=0-{nTasks - 1}
#SBATCH --cpus-per-task={a.threads}
#SBATCH --mem={int(math.ceil(a.task_mem))}G
#SBATCH --time=04:00:00
#SBATCH --output={os.path.join(wd, 'logs', 'task_%a.log')}

srun {sys.executable} {me} run {wd} --threads {a.threads}
"""
    os.makedirs(os.path.join(wd, 'logs'), exist_ok=True)
    with open(os.path.join(wd, 'submit_slurm.sh'), 'w', newline='\n') as fh:
        fh.write(text)


def run(a):
    tic = time.perf_counter()
    p = gt.read_plan(a.workdir, TOOL)
    task = gt.task_index(a.task, len(p['tasks']))
    rows, cols = np.array(p['rows'], dtype=np.int64), np.array(p['cols'], dtype=np.int64)
    memGB = p['task_mem'] - gt.OVERHEAD_GB
    weights = np.array(p['weights']) if 'weights' in p else None
    todo = [b for b in p['tasks'][task] if not os.path.exists(gt.part_path(a.workdir, b))]
    print(f'Task {task}: {len(p["tasks"][task])} block(s), {len(todo)} to do', flush=True)
    for b in todo:
        r0, r1, c0, c1 = p['windows'][b]
        idx = np.array(p['blocks'][b], dtype=np.int64)
        win = gt.read_window(p['resistance'], p['src_nodata'], r0, r1, c0, c1)
        ksum = gd.crk_windowed(win, rows[idx] - r0, cols[idx] - c0, p['cell_size'], p['dist'],
                               p['kernel'], tkv=p['tkv'], kvol=p['kvol'], memGB=memGB,
                               nThreads=a.threads, verbose=False,
                               weights=None if weights is None else weights[idx])
        del win
        if weights is not None:
            ksum *= p['scale']
        gt.save_part(a.workdir, b, ksum, r0, c0)
        print(f'Block {b}: {len(idx)} source(s), window {r1 - r0} x {c1 - c0}, '
              f'{time.perf_counter() - tic:.1f} s', flush=True)
    print(f'Task {task} took {time.perf_counter() - tic:.1f} s', flush=True)


def merge(a):
    tic = time.perf_counter()
    p = gt.read_plan(a.workdir, TOOL)
    gt.check_done(a.workdir, p['tasks'], len(p['blocks']))
    total = gt.sum_parts(a.workdir, p['shape'], len(p['blocks']), memGB=a.mem)
    gt.write_surface(total, a.out, gt.plan_profile(p))
    gt.drop_sum(total)
    print(f'Merging took {time.perf_counter() - tic:.1f} s', flush=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    s = sub.add_parser('plan', help='plan the tasks')
    s.add_argument('--points', help='source points, .csv (x, y) or .shp')
    gt.add_lattice_args(s)
    s.add_argument('--resistance', required=True, help='resistance grid')
    s.add_argument('--workdir', required=True, help='directory for the plan and partials')
    s.add_argument('--dist', type=float, required=True, help='distance threshold (cost units)')
    s.add_argument('--shape', default='linear', help='linear, gaussian, inverse or inversesquare')
    s.add_argument('--tkv', default='no', help='transform kernel volume, yes or no')
    s.add_argument('--kvol', type=float, default=1, help='kernel volume, used if --tkv yes')
    s.add_argument('--crs', default='None', help='CRS for grids without one, e.g. EPSG:5070')
    s.add_argument('--tasks', type=int, required=True, help='number of tasks')
    s.add_argument('--task-mem', type=float, default=8, help='memory per task, GB')
    s.add_argument('--threads', type=int, default=1, help='threads per task (Slurm script)')
    s = sub.add_parser('run', help='run one task')
    s.add_argument('workdir')
    s.add_argument('--task', type=int, help='task index; default SLURM_ARRAY_TASK_ID')
    s.add_argument('--threads', type=int, default=1)
    s = sub.add_parser('merge', help='merge partials into the output surface')
    s.add_argument('workdir')
    s.add_argument('--out', required=True, help='output GeoTIFF')
    s.add_argument('--mem', type=float, default=8, help='memory budget, GB')
    a = ap.parse_args(argv)
    {'plan': plan, 'run': run, 'merge': merge}[a.cmd](a)


if __name__ == '__main__':
    main()
