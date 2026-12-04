# -*- coding: utf-8 -*-
"""
Time crk.py, create_cdmat.py and lcc.py with the 'networkit' and 'grid'
cost distance backends, and check that their outputs agree.

Reports wall time and peak memory (resident set size, sampled) of each
run, and the script's own timing, which leaves out Python start-up and
imports (several seconds, the same for both backends).
The grid backend is run once untimed first so that Numba's compiled code
is cached; pass --no-warmup to include compilation in the timing.

Usage (defaults use the bundled sample data):
    python inst/python/tests/benchmark_grid_dijkstra.py
    python inst/python/tests/benchmark_grid_dijkstra.py --raster res.tif \
        --points pts.shp --maxdist 500000 --threads 4 --scripts crk lcc
    python inst/python/tests/benchmark_grid_dijkstra.py --scripts crk lcc --mem-gb 0.5
"""
import argparse
import os
import re
import subprocess
import sys
import tempfile
import threading
import time

import numpy as np
import pandas as pd
import psutil
import rasterio as rio

PYDIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SAMPLEDATA = os.path.join(os.path.dirname(PYDIR), 'sampledata')


def run(cmd):
    """
    Run a command; return (wall seconds, script seconds, peak RSS in MB of
    it and its children). Script seconds come from the '... took X seconds'
    line the scripts print, which leaves out Python start-up and imports.
    """
    proc = psutil.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                        text=True, cwd=PYDIR)
    peak = [0]

    def sample():
        while proc.poll() is None:
            try:
                procs = [proc] + proc.children(recursive=True)
                rss = sum(p.memory_info().rss for p in procs)
                peak[0] = max(peak[0], rss)
            except psutil.Error:
                pass
            time.sleep(0.05)

    tic = time.perf_counter()
    watcher = threading.Thread(target=sample, daemon=True)
    watcher.start()
    out, _ = proc.communicate()
    secs = time.perf_counter() - tic
    watcher.join()
    if proc.returncode != 0:
        raise RuntimeError(' '.join(cmd) + '\n' + out[-3000:])
    took = re.findall(r'took ([0-9.]+) seconds', out)
    inner = float(took[-1]) if took else float('nan')
    return secs, inner, peak[0] / 2**20


def script_args(name, a, ofile, backend):
    if name == 'crk':
        return ['crk.py', a.points, a.raster, ofile, a.maxdist, a.shape, 'no', 1,
                a.threads, 'None', backend, a.mem_gb]
    if name == 'cdmat':
        return ['create_cdmat.py', a.points, a.raster, ofile, a.maxdist,
                a.threads, 'None', backend]
    return ['lcc.py', a.points, a.raster, ofile, a.maxdist, 0, a.tolerance,
            a.threads, 'None', backend, a.mem_gb]


def read_output(path):
    if path.endswith('.csv'):
        return pd.read_csv(path, header=None).to_numpy()
    with rio.open(path) as src:
        return src.read(1)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--raster', default=os.path.join(SAMPLEDATA, 'Resistance_res375m.tif'))
    p.add_argument('--points', default=os.path.join(SAMPLEDATA, 'SourcePoints_50.shp'))
    p.add_argument('--maxdist', type=float, default=500000)
    p.add_argument('--tolerance', type=int, default=10000)
    p.add_argument('--shape', default='linear')
    p.add_argument('--threads', type=int, default=4)
    p.add_argument('--scripts', nargs='+', default=['crk', 'cdmat', 'lcc'],
                   choices=['crk', 'cdmat', 'lcc'])
    p.add_argument('--mem-gb', type=float, default=8,
                   help='memory budget for crk and lcc with the grid backend (GB)')
    p.add_argument('--no-warmup', action='store_true')
    a = p.parse_args()
    # The scripts run from inst/python, so make input paths absolute
    a.raster = os.path.abspath(a.raster)
    a.points = os.path.abspath(a.points)
    a.maxdist = format(a.maxdist, 'g') if a.maxdist != int(a.maxdist) else str(int(a.maxdist))

    print(f'raster {a.raster}\npoints {a.points}\nmaxdist {a.maxdist}, '
          f'threads {a.threads}\n')
    print(f'{"script":<7} {"backend":<10} {"wall s":>7} {"script s":>9} {"peak MB":>8}')
    with tempfile.TemporaryDirectory() as tmp:
        for name in a.scripts:
            ext = '.csv' if name == 'cdmat' else '.tif'
            if not a.no_warmup:
                warm = script_args(name, a, os.path.join(tmp, 'warm' + ext), 'grid')
                run([sys.executable, '-u'] + [str(x) for x in warm])
            res = {}
            for backend in ('networkit', 'grid'):
                ofile = os.path.join(tmp, name + '_' + backend + ext)
                args = script_args(name, a, ofile, backend)
                secs, inner, mb = run([sys.executable, '-u'] + [str(x) for x in args])
                res[backend] = (secs, inner, mb, read_output(ofile))
                print(f'{name:<7} {backend:<10} {secs:>7.1f} {inner:>9.1f} {mb:>8.0f}', flush=True)
            ref, got = res['networkit'][3], res['grid'][3]
            if np.array_equal(ref, got):
                agree = 'identical'
            else:
                scale = max(float(np.max(np.abs(ref))), 1e-300)
                agree = f'max abs diff {float(np.max(np.abs(got - ref))):.3g} (max value {scale:.3g})'
            nk_, gr = res['networkit'], res['grid']
            print(f'{"":<7} outputs {agree}; grid is {nk_[1] / gr[1]:.1f}x faster '
                  f'(script time), {nk_[0] / gr[0]:.1f}x (wall), '
                  f'{nk_[2] / gr[2]:.1f}x less peak memory\n', flush=True)


if __name__ == '__main__':
    main()
