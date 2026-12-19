# -*- coding: utf-8 -*-
"""
Created on Sun Jul 16 21:00:16 2023
Script to calculate pairwise cost distance corridors using Networkit.
Runs all source points at the same time with no initial distance
threshold. This can produce large arrays so isn't as memory
safe but is much faster than iterating through each source
point.
The optional 9th argument picks the cost distance backend:
'grid' (default) runs bounded Dijkstra directly on the raster
(grid_dijkstra.py); 'networkit' uses the original Networkit graph.
With 'grid', corridors are built in blocks of nearby source points,
each on a window of the raster, so that peak memory stays within the
optional 10th argument, a memory budget in GB (default 8).
@author: pj276
"""

#%%
# IMPORTS
import os
import sys
import osgeo
import cola_functions as cf
import lattice_sources as ls
import grid_dijkstra as gd
import networkit as nk
import rasterio as rio
#from rasterio.crs import CRS
import pandas as pd
import geopandas as gpd
import numpy as np
from pathlib import Path
#from scipy.ndimage import gaussian_filter
from scipy.signal import convolve
import time

def main() -> None:
    #%%
    # Start timer
    tic = time.perf_counter()

    # INPUTS
    # Path to file holding xy coordinates
    xyf = sys.argv[1] # 'C:/Users/pj276/Projects/CDPOP_arch/data/sabah_example1_1686679883/batchrun0mcrun0/XY200.csv'
    
    # Path to resistance grid
    rg = sys.argv[2] # 'C:/Users/pj276/Projects/UNICOR_arch/unicor/resist_sabah_example_pro.tif'

    # Output file path
    ofile = sys.argv[3] #r"C:/Users/pj276/Projects/UNICOR_arch/unicor/sabah_example_XY200_nik_crk.tif"

    # Distance threshold (in cost distance units)
    dThreshold = sys.argv[4] # 500000

    # Radius for gaussian smoother (in number of cells)
    # The size of the kernel on each side is 2*radius + 1
    # E.g. a radius of 2 gives a 5x5 cell kernel
    gRad = sys.argv[5] # 2

    # Amount to add to the least cost path (in cost distance units)
    # in order to generate a swath of low cost pixels,
    # termed the least cost corridor.
    # If 0, returns the least cost path.
    # If > 0, this amount is added to the least cost path
    # value so that all pixels with values <= to that value
    # will be returned. This results in a swath of pixels
    # instead of a single pixel wide path.
    corrTolerance = sys.argv[6] # 1000

    # Number of threads to use
    nThreads = sys.argv[7] # Default 1

    # User provided CRS if using ascii or other file without projection info
    # Provide as epsg or esri string e.g. "ESRI:102028"
    upCRS = sys.argv[8] # Default None

    # Cost distance backend (optional). 'grid' (default) runs bounded
    # Dijkstra directly on the raster; 'networkit' builds a graph and
    # runs Networkit SPSP. Both give the same corridors.
    backend = sys.argv[9] if len(sys.argv) > 9 else 'grid'
    if backend not in ('grid', 'networkit'):
        raise Exception('Backend should be grid or networkit.')

    # Memory budget in GB for the grid backend (optional)
    memGB = sys.argv[10] if len(sys.argv) > 10 else 8
    try:
        memGB = float(memGB)
    except ValueError:
        raise Exception('Memory budget must be a number (GB).')
    
    # Convert distance threshold to float or integer
    try:
        if cf.is_float(dThreshold):
            dThreshold = float(dThreshold)
        elif dThreshold.isdigit():
            dThreshold = int(dThreshold)
        else:
            float(dThreshold)
            int(dThreshold)
    except ValueError:
        print('Threshold value must be either a float or integer')
    
    # Source mode (optional): 'points' (default) reads source points from
    # the first argument; 'lattice' reads a habitat raster from the first
    # argument instead and puts weighted sources on a lattice, scaled to
    # the expected output of a run with nPoints random points drawn by
    # create_source_points.py with the same sMin, sMax and suitability flag.
    sourceMode = sys.argv[11] if len(sys.argv) > 11 else 'points'
    if sourceMode not in ('points', 'lattice'):
        raise Exception('Source mode should be points or lattice.')
    if sourceMode == 'lattice':
        if backend != 'grid':
            raise Exception('Lattice sources need the grid backend.')
        lattice = dict(sMin=float(sys.argv[12]), sMax=float(sys.argv[13]),
                       isSuit=sys.argv[14], nPoints=int(sys.argv[15]),
                       spacing=sys.argv[16] if len(sys.argv) > 16 else 'auto',
                       targetError=float(sys.argv[17]) if len(sys.argv) > 17 else 0.04,
                       maxShifts=int(sys.argv[18]) if len(sys.argv) > 18 else 64,
                       seed=int(sys.argv[19]) if len(sys.argv) > 19 and sys.argv[19] != 'None' else None,
                       maxHours=float(sys.argv[20]) if len(sys.argv) > 20 and sys.argv[20] != 'None' else None)

    # Convert gaussian smoother radius to integer
    try:
        gRad = int(gRad)
    except ValueError:
        print('Gaussian smoother radius must be integer.')

    # Corridor diameter to integer
    try:
        corrTolerance = int(corrTolerance)
    except ValueError:
        print('Corridor radius must be integer.')

    # Convert number of threads to integer
    try:
        nThreads = int(nThreads)
    except ValueError:
        print('Number of processors must be integer.')

    #%%
    # Set number of processors
    nk.setNumberOfThreads(nThreads)
    
    #%%
    # Read xy file to dataframe
    if sourceMode == 'lattice':
        pass
    elif Path(xyf).suffix == '.csv':
        xy = pd.read_csv(xyf)
    elif Path(xyf).suffix == '.xy':
        xy = pd.read_csv(xyf)
    elif Path(xyf).suffix == '.shp':
        xy = gpd.read_file(xyf)
        xy = xy.get_coordinates()
    else:
        raise Exception('Source point file should have a .csv or .shp extension.')
    
    #%%
    # Read grid to array
    # Assign crs if provided by user
    # Convert profile to single band if multi
    # Convert data and profile to float32
    r, profile = cf.read2flt32array(upCRS, rg)
    
    # Check no data value and convert to 
    # -9999 if necessary
    r, profile = cf.checkNoData(r, profile)
    
    # Check values between 0-1. If detected, this converts those values to
    # 1 and prints a message.
    r, profile = cf.checkRasterVals(r, profile)
    
    # Check cell size
    if profile['transform'][0] != np.abs(profile['transform'][4]):
        raise Exception('X and Y cell dimensions must be equal. Reformat resistance grid so that cell dimensions are the same in X and Y directions.')
        
    # Get cell size from profile
    cSize = profile['transform'][0]
    
    #%%
    if backend == 'grid':
        # The grid search works on raster windows directly; no graph
        # or node numbering is needed.
        print('Number of nodes: ' + str(np.count_nonzero(r >= 1)))
    else:
        # Create edges, nodeids, and mapping between old and new nodeids
        # from resistance grid
        edges, nodeids, idmap = cf.generate_edges(r, cSize)
        print('Generated edges')

        # Create graph (nodes only)
        nkG = nk.Graph(len(idmap), weighted=True)
        # Add edges to graph
        for i in edges:
            nkG.addEdge(i[0], i[1], w=i[2], addMissing=False, checkMultiEdge=False)
        print('Created graph')
        print('Number of nodes: ' + str(nkG.numberOfNodes()))
        print('Number of edges: ' + str(nkG.numberOfEdges()))
        del edges

    if sourceMode == 'lattice':
        # Habitat raster on the resistance grid, rescaled as the point sampler does
        hab, habProfile = cf.read2flt32array(upCRS, xyf)
        hab, habProfile = cf.checkNoData(hab, habProfile)
        if hab.shape != r.shape or habProfile['transform'] != profile['transform']:
            raise Exception('The habitat raster must have the same grid as the resistance raster.')
        w = ls.habitat_weights(ls.rescale_habitat(hab, lattice['sMin'], lattice['sMax'],
                                                  lattice['isSuit']), r)
        del hab
        rTyp = ls.typical_resistance(r, w)
        fraction = ls.LCC_SPACING if lattice['maxShifts'] > 1 else ls.LCC_SPACING_SINGLE
        reach = ls.measured_reach(r, w, cSize, dThreshold)
        s, suggested = ls.parse_spacing(lattice['spacing'], reach, cSize, fraction)
        ls.report('corridors', lattice['nPoints'], w, rTyp, dThreshold, reach, s, suggested, cSize,
                  fraction)

    #%%
    # Get sources as networkit node ids
    if sourceMode == 'points':
        with rio.open(rg) as src:
            # Convert xy coordinates to rows and columns using
            # the resistance grid as a reference.
            cinds = cf.cell_indices_from_coords(src, r, np.array(xy))
            # Raise an exception if there are no source points in the landscape
            if np.sum(np.isnan(cinds)) >= 1:
                raise Exception('Source points do not intersect resistance grid.')
            else:
                # Get number of points supplied by user
                nPts = len(cinds)
                # Check for points and remove any that are out of raster bounds
                # Apparently this can happen using cell_indices_from_coords
                # Outside outer dims
                if any(cinds[:,0] >= r.shape[0]):
                    cinds = cinds[cinds[:,0] < r.shape[0]]
                if any(cinds[:,1] >= r.shape[1]):
                    cinds = cinds[cinds[:,1] < r.shape[1]]
                # Outside inner dims
                if any(cinds[:,0] < 0):
                    cinds = cinds[cinds[:,0] >= 0]
                if any(cinds[:,1] < 0):
                    cinds = cinds[cinds[:,1] >= 0]
                # Check for individual points with no data
                checkND = r[np.array(cinds[:,0]),np.array(cinds[:,1])]
                if -9999 in checkND:
                    cinds = cinds[checkND != -9999,:]
                # If there are no points after removing no data vals,
                # exit script.
                if len(cinds) == 0:
                    raise Exception('No valid source points. This may be because none of your source points overlap with your resistance grid.')
                # Check if any points were removed
                if nPts - len(cinds) > 0:
                    print('Ignoring ' + str(nPts - len(cinds)) + " source point(s) with no data values.", flush=True)
                # Get unique indices
                cinds = np.unique(cinds,axis=0)
                if backend == 'grid':
                    # Raster rows and columns of the sources
                    srcRows = np.asarray(cinds[:,0], dtype=np.int64)
                    srcCols = np.asarray(cinds[:,1], dtype=np.int64)
                    sources = list(range(len(cinds)))
                else:
                    # Convert to list
                    sources = [(i[0]*r.shape[1])+i[1] for i in cinds]
                    # Convert to networkit nodeids
                    sources = [idmap[n] for n in sources]
                print("Number of valid sources = " + str(len(sources)), flush=True)

    #%%
    if sourceMode == 'lattice':
        # Weighted lattice sources, averaged over shifted lattices and
        # scaled to the expected surface of a run with nPoints random points
        # At each check of the change, the running mean (before smoothing)
        # is written to OUTPUT_checkpoint.tif, so an interrupted run keeps
        # its last averaged surface; it is removed once the output is written.
        ckFile = str(Path(ofile).with_name(Path(ofile).stem + '_checkpoint.tif'))
        ckProfile = profile.copy()
        ckProfile.update(dtype='float32', count=1)

        def checkpoint(mean, k, change):
            with rio.open(ckFile, 'w', **ckProfile) as dst:
                dst.write(mean.astype('float32'), 1)
                dst.update_tags(lattice_runs=k, change=f'{change:.6f}')
            print(f'  saved the mean of {k} runs to {ckFile}', flush=True)

        lccMean, nRuns, delta = ls.lcc_lattice(
            r, w, cSize, dThreshold, corrTolerance, lattice['nPoints'], s,
            targetError=lattice['targetError'], maxShifts=lattice['maxShifts'],
            seed=lattice['seed'], reach=reach, memGB=memGB, nThreads=nThreads,
            maxHours=lattice['maxHours'], checkpoint=checkpoint)
        dArr = lccMean.astype('float32', copy=False)
        del lccMean
    elif backend == 'grid':
        # Pairs within the threshold, as the networkit branch picks them.
        # Sources are searched in blocks of nearby sources, each search
        # on a window of dThreshold around its source, keeping only
        # distances to sources in the block's window (no sources x
        # sources matrix).
        reOrder = gd.lcc_pairs_window(r, srcRows, srcCols, cSize, dThreshold,
                                      memGB=memGB, nThreads=nThreads)
        if len(reOrder) == 0:
            raise Exception('No source points are within the threshold distance. You may want to increase the distance threshold.')
        print("Calculating " + str(len(reOrder)) + " corridors", flush=True)
        # Corridor counts, in blocks of nearby sources that fit memGB
        lccCounts = gd.lcc_grid(r, srcRows, srcCols, reOrder, cSize, dThreshold,
                                corrTolerance, memGB=memGB, nThreads=nThreads)
        dArr = lccCounts.astype('float32')
        del lccCounts
    else:
        # Calculate shortest path distance from each source to
        # every other source
        spspDist = nk.distance.SPSP(nkG, sources, sources)
        spspDist.run()
        ccList = spspDist.getDistances()

        #%%
        # Get nodes that are less than the threshold distance from the target node
        # (with no threshold, every reachable node; Networkit gives
        # unreachable nodes the max float 64 value)
        thList = []
        for lst in ccList:
            if dThreshold > 0:
                thList.append([i for i,j in enumerate(lst) if (j <= dThreshold) and (j > 0)])
            else:
                thList.append([i for i,j in enumerate(lst) if (j > 0) and (j < np.finfo(np.float64).max)])
        # Need to iterate through sublists to check if there are any point pairs
        # within the threshold distance.
        if np.max([len(i) for i in thList]) == 0:
            raise Exception('No source points are within the threshold distance. You may want to increase the distance threshold.')

        #%%
        # Get unique source target pairs
        reOrder = cf.sourceTargetPairs(list(range(len(thList))), thList)

        #%%
        # Calculate shortest path distance from each source to every
        # cell in the landscape (slightly different than above spsp calcs)
        spspDist = nk.distance.SPSP(nkG, sources)
        spspDist.run()
        ccArr = spspDist.getDistances(asarray=True)
        # Networkit gives inaccessible nodes the max float 64 value.
        # Set these to nan.
        ccArr[ccArr == np.finfo(np.float64).max] = np.nan

        #%%
        # Iterate through target nodes and calculate paths to nodes within the threshold distance
        # plus the tolerance
        print("Calculating " + str(len(reOrder)) + " corridors", flush=True)
        # Create zeros array to hold corridor sums
        lccSum = np.zeros((ccArr.shape[1],))
        # Iterate through source target pairs and calculate distances
        for i in reOrder:
            source = i[0]
            target = i[1]
            # Get conditional minimum transit cost
            lcc = ccArr[source,:]+ccArr[target,:]
            # Set any inf values to nan
            lcc[np.isinf(lcc)] = np.nan
            # Get least cost path value
            lcpVal = np.nanmin(lcc)
            # Convert to 0/1 corridor
            lcc = np.where(lcc <= lcpVal + corrTolerance + 0.001, 1, 0)
            lcc[np.isnan(lcc)] = 0
            lccSum = lcc + lccSum
        del ccList

        # Create 1D zeros array to hold lcc values
        dArr = np.zeros([r.shape[0]*r.shape[1]], 'float32')
        # Update with kernel values
        dArr[nodeids] = lccSum
        #del ccArr
        # Reshape into rectangular array
        dArr = dArr.reshape(r.shape[0],r.shape[1])

    #%%
    # Use gaussian filter to smooth least cost values
    # Sigma is standard deviation of the kernel
    # The size of the kernel on each side is 2*radius + 1
    # E.g. a radius of 2 gives a 5x5 cell kernel
    # If radius is 0, don't smooth
    # Use rule of thumb for setting sigma from here:
    # https://dsp.stackexchange.com/questions/10057/gaussian-blur-standard-deviation-radius-and-kernel-size
    # Updated to use original UNICOR implementation, also see here
    # https://code.activestate.com/recipes/576764-convolving-gaussian/
    def gauss_kern(size, sizey=None):
    	'''
    	Returns a normalized 2D gauss kernel array for convolutions
    	'''
    	size = int(size)
    	if not sizey:
    		sizey = size
    	else:
    		sizey = int(sizey)
    	x, y = np.mgrid[-size:size+1, -sizey:sizey+1]
    	g = np.exp(-(x**2/float(size) + y**2/float(sizey)))
    	return g / g.sum(), g
    if gRad == 0:
        lccSmooth = dArr
    else:
        #sigma = (gRad-1)/4
        #sigma = gRad/2
        # Sigma should be at least 1
        #sigma = np.max([1,sigma])
        gnorm,g = gauss_kern(gRad)
        lccSmooth = convolve(dArr, gnorm, mode='same')
        #lccSmooth = gaussian_filter(dArr, sigma=sigma, radius=gRad)

    #%% 
    # Add a dimension to the array (the rasterio profile expects
    # a dimension corresponding to number of bands)
    lccSmooth = np.expand_dims(lccSmooth, axis=0)
    
    # Write to file
    cf.arrayToGeoTiff(lccSmooth, ofile, profile)
    if sourceMode == 'lattice' and os.path.exists(ckFile):
        os.remove(ckFile)
    
    toc = time.perf_counter()
    print(f"Calculating least cost corridors took {toc - tic:0.4f} seconds", flush=True)

if __name__ == "__main__":
    main()
