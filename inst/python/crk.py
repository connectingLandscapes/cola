# -*- coding: utf-8 -*-
"""
Created on Thu Jul 13 14:47:06 2023
Script to implement cumulative resistant kernel mapping using Networkit.
Runs all source points at the same time with no initial distance
threshold. This can produce large arrays so isn't as memory
safe but is much faster than iterating through each source
point.
The optional 10th argument picks the cost distance backend:
'grid' (default) runs bounded Dijkstra directly on the raster
(grid_dijkstra.py), summing kernels without storing distance
arrays; 'networkit' uses the original Networkit graph and SPSP.
With 'grid', each source is searched only on a window of its kernel
radius, and sources run in tiles sized so that peak memory stays within
the optional 11th argument, a memory budget in GB (default 8).
@author: pj276
"""

#%%
# IMPORTS
import sys
import osgeo
import cola_functions as cf
import lattice_sources as ls
import grid_dijkstra as gd
import networkit as nk
import rasterio as rio
from rasterio.crs import CRS
import pandas as pd
import geopandas as gpd
import numpy as np
from pathlib import Path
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
    
    # Kernel shape transform. Can be either linear, gaussian, inverse, or inversesquare
    tForm = sys.argv[5] # linear
    
    # Should kernel volume be transformed? yes or no. Default is no.
    tkv = sys.argv[6]
    
    # Kernel volume. Ignored if tkv is no.
    # If tkv is yes, then use user input.
    kvol = sys.argv[7]
    
    # Number of threads to use. 
    nThreads = sys.argv[8] # Default 1.

    # User provided CRS if using ascii or other file without projection info
    # Provide as epsg or esri string e.g. "ESRI:102028"
    upCRS = sys.argv[9] # Default None

    # Cost distance backend (optional). 'grid' (default) runs bounded
    # Dijkstra directly on the raster; 'networkit' builds a graph and
    # runs Networkit SPSP. Both give the same kernels.
    backend = sys.argv[10] if len(sys.argv) > 10 else 'grid'
    if backend not in ('grid', 'networkit'):
        raise Exception('Backend should be grid or networkit.')

    # Source mode (optional): 'points' (default) reads source points from
    # the first argument; 'lattice' reads a habitat raster from the first
    # argument instead and puts weighted sources on a lattice, scaled to
    # the expected output of a run with nPoints random points drawn by
    # create_source_points.py with the same sMin, sMax and suitability flag.
    sourceMode = sys.argv[12] if len(sys.argv) > 12 else 'points'
    if sourceMode not in ('points', 'lattice'):
        raise Exception('Source mode should be points or lattice.')
    if sourceMode == 'lattice':
        if backend != 'grid':
            raise Exception('Lattice sources need the grid backend.')
        lattice = dict(sMin=float(sys.argv[13]), sMax=float(sys.argv[14]),
                       isSuit=sys.argv[15], nPoints=int(sys.argv[16]),
                       spacing=sys.argv[17] if len(sys.argv) > 17 else 'auto')

    # Memory budget in GB for the grid backend (optional)
    memGB = sys.argv[11] if len(sys.argv) > 11 else 8
    try:
        memGB = float(memGB)
    except ValueError:
        raise Exception('Memory budget must be a number (GB).')

    # Convert kernel volume to float or integer
    try:
        if cf.is_float(kvol):
            kvol = float(kvol)
        elif dThreshold.isdigit():
            kvol = int(kvol)
        else:
            float(kvol)
            int(kvol)
    except ValueError:
        print('Kernel volume value must be either a float or integer')
    
    # Convert threshold to float or integer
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
        fraction = ls.CRK_SPACING_GAUSSIAN if tForm == 'gaussian' else ls.CRK_SPACING
        reach = ls.measured_reach(r, w, cSize, dThreshold)
        s, suggested = ls.parse_spacing(lattice['spacing'], reach, cSize, fraction)
        ls.report('kernels', lattice['nPoints'], w, rTyp, dThreshold, reach, s, suggested, cSize,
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
                checkND = r[np.array(cinds[:,0], dtype=int),np.array(cinds[:,1], dtype=int)]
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


    if sourceMode == 'lattice':
        # Weighted lattice sources, scaled to the expected surface of a
        # run with nPoints random points
        ksum = ls.crk_lattice(r, w, cSize, dThreshold, tForm, lattice['nPoints'], s,
                              tkv=tkv, kvol=kvol, memGB=memGB, nThreads=nThreads)
        dArr = ksum.astype('float32')
        del ksum
    elif backend == 'grid':
        # Bounded Dijkstra on raster windows; kernels are summed as each
        # source is searched, so no distance array is stored
        ksum = gd.crk_windowed(r, srcRows, srcCols, cSize, dThreshold, tForm,
                               tkv=tkv, kvol=kvol, memGB=memGB, nThreads=nThreads)
        dArr = ksum.astype('float32')
        del ksum
    else:
        # Calculate shortest path distance from each source to every
        # cell in the landscape
        spspDist = nk.distance.SPSP(nkG, sources)
        spspDist.run()
        ccArr = spspDist.getDistances(asarray=True)
        # Networkit gives inaccessible nodes the max float 64 value.
        # Set these to nan.
        ccArr[ccArr == np.finfo(np.float64).max] = np.nan
    
        # Transform distances
        if tForm == 'linear':
            # Linear transform of distances
            ccArr = 1 - (1/dThreshold) * ccArr        
            # Convert negative values  to 0. (These are beyond the threshold)
            ccArr[ccArr < 0] = 0
            # Set nan to 0
            ccArr[np.isnan(ccArr)] = 0
        elif tForm == 'inverse':
            # Inverse transform of distances
            ccArr = 1/(ccArr + 1)
            # Convert values beyond the distance threshold to 0
            ccArr[ccArr < 1/(dThreshold + 1)] = 0
            # Set nan to 0
            ccArr[np.isnan(ccArr)] = 0
        elif tForm == 'inversesquare':
            # Inverse transform of distances
            ccArr = 1/(ccArr**2 + 1)
            # Convert values beyond the distance threshold to 0
            ccArr[ccArr < 1/(dThreshold + 1)] = 0
            # Set nan to 0
            ccArr[np.isnan(ccArr)] = 0
        elif tForm == 'gaussian':
            dispScale = dThreshold/4
            ccArr = np.exp(-1*((ccArr**2)/(2*(dispScale**2))))
            # Set values beyond the distance threshold to 0
            ccArr[ccArr < np.exp(-1*((dThreshold**2)/(2*(dispScale**2))))] = 0
            # Set nan to 0
            ccArr[np.isnan(ccArr)] = 0
    
        # Transform kernel volume?
        # From UNICOR help guide
        # When „const_kernel_vol‟ is False, then the „kernel_volume‟ parameter
        # is used on the transformed kernel resistant distance following
        # „kernal_volume‟ * 3/(math.pi*kernel  resistant distances^2).
        # When „const_kernel_vol‟ is True, then no volume transformation is applied.
        # **I think the UNICOR help on this might be reversed because this is the code
    	#	if const_kernal_vol:		
        #        vol_const = vol_constant * 3/(math.pi*edge_dist**2)
        #    else:
        #        vol_const = 1.
        if tkv == "yes":
            vol_const = kvol * 3/(np.pi*dThreshold**2)
            ccArr = ccArr*vol_const      

        # Multiply if kernel volume not 1
        #if kvol > 1:
        #    ccArr = ccArr*(kvol * 3/(np.pi*dThreshold**2))
        #elif kvol < 1:
        #    raise Exception('Kernel volume should be >= 1.')
    
        # Sum kernels
        ccArr = np.sum(ccArr, axis=0)
        # Create 1D zeros array to hold kernel values
        dArr = np.zeros([r.shape[0]*r.shape[1]], 'float32')
        # Update with kernel values
        dArr[nodeids] = ccArr
        del ccArr
        # Reshape into rectangular array
        dArr = dArr.reshape(r.shape[0],r.shape[1])

    # Calculate quantiles of values > 0 and write to csv
    qDf = np.quantile(dArr[dArr>0],np.arange(0,1.01,0.01))
    qDf = pd.DataFrame({'q': np.arange(0,1.01,0.01), 'value': qDf})
    # Write quantiles to csv
    qDf.to_csv(ofile.replace(".tif","_quantiles.csv"),index=False)
    
    # Smooth (not implemented yet)
    #from scipy.ndimage import gaussian_filter
    #dArr = gaussian_filter(dArr, sigma=1, radius=2)
    
    #%% 
    # Add a dimension to the array (the rasterio profile expects
    # a dimension corresponding to number of bands)
    dArr = np.expand_dims(dArr, axis=0)
    
    # Write crk to file
    cf.arrayToGeoTiff(dArr, ofile, profile)    
    
    toc = time.perf_counter()
    print(f"Calculating kernels took {toc - tic:0.4f} seconds", flush=True)

if __name__ == "__main__":
    main()
