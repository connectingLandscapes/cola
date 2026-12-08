# -*- coding: utf-8 -*-
"""
Created on Mon Jan 15 12:16:17 2024
Script to prioritize corridors based on resistant kernel
and least cost corridor output. The code works by finding:
corridor entry/exit points in patchs by
identifying patch cells that are adjacent to corridor cells,
grouping them, constraining the cost surface to be within
patches and corridors, calculating cost distance
corridors between groups of cells, taking the minimum across
these corridors, using the result to mask the original corridor
network, calculating stats on the corridor, and returing the
corridor as a raster and the stats as a point shapefile.

Cost distances use the grid Dijkstra backend (grid_dijkstra.py): each
group of edge cells is searched once from all its cells together, which
gives each cell its distance to the nearest cell of the group (the
minimum over per-cell searches). Searches for a pair of groups stop at
the least cost between them plus the tolerance, and the corridor
statistics and polygons are computed on the corridor's bounding box.

Patches and corridors are then treated as a network: patches are nodes
weighted by area (or crk sum) and each corridor is a link whose
probability is crk's kernel at the corridor's least cost. The importance
of each patch and corridor is the percent loss in the probability of
connectivity when it is removed (dPC; patch_network.py).
@author: pj276
"""
#%%
# IMPORTS
import sys
from scipy import ndimage as ndi
import numpy as np
import rasterio as rio
from affine import Affine
from skimage.segmentation import watershed
from skimage.morphology import binary_erosion
from skimage.measure import regionprops
from skimage.filters.rank import maximum
import cola_functions as cf
import grid_dijkstra as gd
import patch_network as pn
import pandas as pd
from rasterio.features import shapes
import geopandas as gpd
import time

def main() -> None:
    #%%
    # Start timer
    tic = time.perf_counter()

    # INPUTS
    # Original cost surface
    ocsFile = sys.argv[1]

    # Path to resistant kernel file (output of crk function)
    crkFile = sys.argv[2]

    # Path to least cost corridor file (output of lcc function)
    lccFile = sys.argv[3]

    # Output masked cost surface tiff (could be a temp file)
    maskedcsname = sys.argv[4]

    # Output corridor point shapefile name
    ocorrpoints = sys.argv[5]

    # Output corridor polygon shapefile name
    ocorrpoly = sys.argv[6]

    # Output high value patches shapefile name
    hvpatches = sys.argv[7]

    # Output high value patches tiff name
    opatchestiff = sys.argv[8]

    # Output sum of corridors tiff name
    osumcorr = sys.argv[9]

    # Quantile threshold for identifying high value patches from resistant kernel surface
    # Should be between 0 and 1.
    q = sys.argv[10] # 0.5
    q = float(q)

    # Corridor tolerance. Should be the same tolerance used in the lcc script
    corrTol = sys.argv[11] # 1000

    # Convert tolerance to float or integer
    try:
        if cf.is_floatpy3(corrTol):
            corrTol = float(corrTol)
        elif corrTol.isdigit():
            corrTol = int(corrTol)
        else:
            float(corrTol)
            int(corrTol)
    except ValueError:
        print('Tolerance value must be either a float or integer')

    # Network importance settings (optional). Without the kernel distance
    # threshold, the dPC columns are not computed.
    # Kernel distance threshold (cost units), as used for crk
    dThreshold = float(sys.argv[12]) if len(sys.argv) > 12 and sys.argv[12] != 'None' else None
    # Kernel shape, as used for crk: linear, inverse, inversesquare or gaussian
    tForm = sys.argv[13] if len(sys.argv) > 13 else 'linear'
    # Patch attribute: area (map units squared) or crk (sum of crk values)
    pAttr = sys.argv[14] if len(sys.argv) > 14 else 'area'
    if pAttr not in ('area', 'crk'):
        raise Exception('Patch attribute should be area or crk.')
    # Smallest path probability counted (default 1e-6; 0 is exact but slow above a few thousand patches)
    minP = float(sys.argv[15]) if len(sys.argv) > 15 else 1e-6
    # Number of threads for the network step
    nThreads = int(sys.argv[16]) if len(sys.argv) > 16 else 1
    # Minimum patch area (map units squared). Smaller patches are dropped
    # before corridors are matched to patches. Default 0 keeps every patch.
    minArea = float(sys.argv[17]) if len(sys.argv) > 17 else 0.0
    # Link distance (cost units) for corridor probabilities. Corridors can
    # chain several point-to-point corridors, so their cost from patch edge
    # to patch edge can exceed the kernel threshold. Default: the kernel
    # threshold.
    linkDist = dThreshold
    if len(sys.argv) > 18 and sys.argv[18] != 'None':
        linkDist = float(sys.argv[18])

    #%%
    # Footprint to get patch edge pixels
    fprint = np.ones([3,3]).astype('uint8')

    # Read in crk raster
    with rio.open(crkFile) as src:
        im = src.read(1)

    # Read in least cost corridors
    with rio.open(lccFile) as src:
        lcc = src.read(1)

    # Georeference of the cost surface (used for all outputs)
    with rio.open(ocsFile) as src:
        csTransform = src.transform
        csCrs = src.crs
    # The transform as shapely's affine_transform takes it
    csAffine = [csTransform.a, csTransform.b, csTransform.d, csTransform.e,
                csTransform.c, csTransform.f]

    # Create patches from high values of dispersal kernels
    hvP = im >= np.quantile(im[im>0],q)

    # Drop patches smaller than the minimum area. Their cells are treated
    # like any other non-patch cell, so corridors can pass through them.
    if minArea > 0:
        lab, nLab = ndi.label(hvP, structure=fprint)
        small = np.bincount(lab.ravel()) * abs(csTransform.a * csTransform.e) < minArea
        small[0] = False
        hvP &= ~small[lab]
        print(f'Dropped {int(small.sum())} of {nLab} patches smaller than {minArea:g} map units squared', flush=True)
        del lab

    # Convert corridors to 0-1, masking out corridors in patches
    lccB = ((lcc > 0) & ~hvP).astype('uint8')

    # Label discrete patches
    markers, npatch1 = ndi.label(hvP, structure=fprint)
    # Get patch attribute
    rprops = regionprops(markers, intensity_image=im)
    pLabels = [i.label for i in rprops]
    pAreas = [i.area for i in rprops]
    pMax = [i.intensity_max for i in rprops]
    pMean = [i.intensity_mean for i in rprops]
    ppCount = [i.num_pixels for i in rprops]
    ppSum = [i[0]*i[1] for i in zip(pMean,ppCount)]

    # Check if only one patch.
    if npatch1 <= 1:
        print('There is only one patch. You may want to change the threshold for creating patches.')
        sys.exit(0)
        #raise Exception('There is only one patch. You may want to change the threshold for creating patches.')

    # Convert patches to shapefile
    # Mask out zeros
    pmask = markers > 0
    # Set up dictionary to hold geometries
    results = (
    {'properties': {'raster_val': v}, 'geometry': s}
    for i, (s, v)
    in enumerate(
        shapes(markers, mask=pmask, transform=csTransform)))
    geoms = list(results)
    # Convert polygons to geodataframe
    patchShape = gpd.GeoDataFrame.from_features(geoms)
    # Use groupby function to convert to multipolygon
    patchShape = cf.groupby_multipoly(patchShape, by='raster_val')
    # Append crk sums to gdf
    ddf = pd.DataFrame({'crksums': ppSum, 'ind': patchShape.index})
    ddf = ddf.set_index('ind')
    patchShape = pd.concat([patchShape, ddf], axis=1)

    # Get moving window max over corridors
    mx = maximum(lccB, fprint)

    # Get patch edges
    hvPedges = (hvP & ~binary_erosion(hvP, fprint)).astype('uint8')

    # Get intersection of patch edges and moving window == 1
    # These are the target pixels
    tPix = mx*hvPedges
    del mx, hvPedges, lccB

    # Label discrete groups of corridor patch edge cells
    cpecells, npatch2 = ndi.label(tPix, structure=fprint)
    del tPix

    # Use watershed algorithm to determine which edge cells
    # are connected to edge cells in other patches
    # To do this, use edge cells as markers, flood them
    # through corridors and patches, then use patches
    # to mask out the result. Use the zone overlap
    # function on the masked result to determine which
    # groups of edge cells are connected by corridors.
    # This does allow groups of edge cells to be connected
    # to other groups of edge cells from the same patch
    # as long as the corridor is external to the patch.
    # Corridors that run from one edge of a patch, through
    # the patch, to another edge, are not included.
    # In the former case, we need to explicitly exclude
    # patch self connections via external corridors.

    # Create mask using positive values of corridors
    # and 0 values of high value patches, plus the edge cells
    wMask = ((lcc > 0) & ~hvP) | (cpecells > 0)

    # Use watershed algo to 'flood' least cost corridors
    # so that they're allocated to the closest edge cells
    # Can use euclidean distance to nearest patch
    # or the least cost corridor values.
    # Use negative of both so that high value areas
    # are flooded first
    labels = watershed(-lcc, cpecells, mask=wMask, connectivity=2)
    del wMask

    # Get pairs of edges cell groups connected by corridors
    ecc = cf.zoneAdjacency(labels)
    del labels
    # Reorder pairs so that largest valued id is on the right
    ecc = np.array([np.min(ecc,axis=1),np.max(ecc,axis=1)]).T
    # Filter again for unique pairs
    ecc = np.unique(ecc, axis=0)

    # Patch of each edge cell group (edge cells are patch cells, and a
    # group lies within one patch)
    edge = cpecells > 0
    groupPatch = np.zeros(npatch2 + 1, dtype=np.int64)
    groupPatch[cpecells[edge]] = markers[edge]

    # Add patch ids to array of edge pairs
    ecc = np.hstack((ecc, groupPatch[ecc[:, :2]]))

    # Delete edge pairs in the same patch
    ecc = ecc[ecc[:,2] != ecc[:,3],:]

    # Check if no connecting corridors
    if ecc.shape[0] == 0:
        print('There are no corridors connecting your patches.')
        sys.exit(0)
        #raise Exception('There are no corridors connecting your patches.')

    # Rows and columns of the cells of each edge cell group
    flat = np.flatnonzero(edge)
    del edge
    lab = cpecells.ravel()[flat]
    order = np.argsort(lab, kind='stable')
    flat, lab = flat[order], lab[order]
    starts = np.searchsorted(lab, np.arange(npatch2 + 2))
    gRows, gCols = np.divmod(flat, cpecells.shape[1])
    del flat, lab, order

    #%%
    # Read in original cost surface
    with rio.open(ocsFile) as src:
        profilecs = src.profile
        ocs = src.read(1)
    # Get cell size from profile
    cSize = profilecs['transform'][0]
    # Convert non-corridor, non-patch cells to no data
    ocs = np.where((lcc > 0) | hvP, ocs, -9999)
    # Write to file
    cf.arrayToGeoTiff(np.expand_dims(ocs, axis=0), maskedcsname, profilecs)

    # Cost distance searches on the masked cost surface
    search = gd.SeedSearch(ocs, cSize)
    print('Number of nodes: ' + str(search.halfRes.shape[0]), flush=True)
    nRows, nCols = ocs.shape
    nCells = ocs.size
    del ocs

    #%%
    # Loop through edge pairs and calculate corridors
    # plus stats
    # Empty array to hold running sum of binary corridors
    rsumCorr = np.zeros((nRows, nCols), dtype='int32')

    # Empty list to hold stats
    attList = []
    # Least cost of each corridor
    lcdList = []
    # Empty list to hold polygons
    polyList = []
    for pid, pp in enumerate(ecc):
        # Sources: the valid cells of each group of edge cells
        g1 = slice(starts[pp[0]], starts[pp[0] + 1])
        g2 = slice(starts[pp[1]], starts[pp[1] + 1])
        sources1 = search.nodes(gRows[g1], gCols[g1])
        sources2 = search.nodes(gRows[g2], gCols[g2])

        # Least cost between the groups. Corridor cells have
        # d1 + d2 < least cost + tolerance, so each search can stop
        # there (with a margin for float32 rounding).
        lcd = search.nearest(sources1, sources2)
        if not np.isfinite(lcd):
            raise Exception(f'Edge cell groups {pp[0]} and {pp[1]} are not connected.')
        lcdList.append(lcd)
        bound = (lcd + corrTol) * (1 + 1e-5) + 1e-3
        n1, d1 = search.distances(sources1, bound)
        n2, d2 = search.distances(sources2, bound)
        both, i1, i2 = np.intersect1d(n1, n2, assume_unique=True, return_indices=True)

        # Distance between sets of points (float32, as on the raster)
        dsp = d1[i1].astype('float32') + d2[i2].astype('float32')
        # Threshold
        thr = np.min(dsp[dsp > 0]) + corrTol
        keep = (dsp < thr) & (dsp > 0)
        both, dsp = both[keep], dsp[keep]

        # Bounding box of the corridor
        cr = search.nodeRows[both]
        cc = search.nodeCols[both]
        r0, r1, c0, c1 = cr.min(), cr.max() + 1, cc.min(), cc.max() + 1
        box = (slice(r0, r1), slice(c0, c1))
        boxOffset = Affine.translation(c0, r0)
        dspBox = np.zeros((r1 - r0, c1 - c0), dtype='float32')
        dspBox[cr - r0, cc - c0] = dsp

        # Minimum cost distance value between sets of points
        mcd = np.min(dspBox[dspBox>0])
        meancd = np.mean(dspBox[dspBox>0])

        # Mask out corridor where it overlaps with patches
        dspBox[hvP[box]] = 0

        # Get corridor strength values overlapping with corridor
        tCorr = np.where(dspBox > 0, lcc[box], 0)

        # Corridor props
        # Label discrete corridors with points (this still doesn't work very well)
        tCorrBinary = np.where(tCorr > 0, 1, 0)
        corrMarkers, ncorr1 = ndi.label(tCorrBinary, structure=fprint)
        cprops = regionprops(corrMarkers, intensity_image=tCorr)
        centrow, centcol = [i.centroid for i in cprops][np.argmax([i.num_pixels for i in cprops])]
        centx, centy = rio.transform.xy(csTransform, int(np.round(centrow + r0)),
                                        int(np.round(centcol + c0)))

        # Get max corridor strength value, and the mean over the
        # whole raster and sum
        tCorrMax = np.max(tCorr)
        tCorrSum = np.sum(tCorr, dtype=np.float64)
        tCorrMean = tCorrSum / nCells

        # Convert corridor to 0-1
        tCorr = (tCorr > 0).astype('uint8')

        # Convert to shapefile. Trace in the raster's pixel coordinates,
        # then apply its transform, which gives the same coordinates as
        # tracing on the whole raster.
        results = (
        {'properties': {'raster_val': v}, 'geometry': s}
        for i, (s, v)
        in enumerate(
            shapes(tCorr, mask=tCorr, transform=boxOffset)))
        geoms = list(results)
        corrShape = gpd.GeoDataFrame.from_features(geoms)
        corrShape = corrShape.set_geometry(corrShape.geometry.affine_transform(csAffine))
        corrShape['id'] = pid
        # Use groupby function to convert to multipolygon
        corrShape = cf.groupby_multipoly(corrShape, by='id')
        # Append to list
        polyList.append(corrShape)

        # Add to running sum
        rsumCorr[box] += tCorr

        # Get index of first patch label
        pl1 = pLabels.index(pp[2])
        pl2 = pLabels.index(pp[3])
        # Use index values to retrieve patch attributes
        # mean corridor xcoord, mean corridor ycoord, patch id 1, patch id 2, edge id 1, edge id 2, area patch 1, area patch 2, max patch 1, max patch 2, mean patch 1, mean patch 2
        # Add to list
        attList.append(np.array([centx,centy,pp[2],pp[3],pp[0],pp[1],pAreas[pl1],pAreas[pl2],pMax[pl1],pMax[pl2],pMean[pl1],pMean[pl2],ppSum[pl1],ppSum[pl2],mcd,meancd,tCorrMax,tCorrMean,tCorrSum]))

    # Combine attributes into single array
    attArray = np.vstack(attList)
    # Shapefile column names
    column_names = ['xco','yco','pid1','pid2','eid1','eid2','parea1','parea2','pmax1','pmax2','pmean1','pmean2','psum1','psum2','mincost','meancost','maxstrn','meanstrn','sumstrn']
    # Convert to dataframe
    cAttDf = pd.DataFrame(attArray, columns=column_names)
    # Add corridor quality metric
    cAttDf['cp1'] = cAttDf.psum1 * cAttDf.psum2 * cAttDf.sumstrn * 1/cAttDf.mincost
    # Add patch quality metric
    cAttDf['pp1'] = cAttDf.psum1 * cAttDf.psum2

    # Network importance of patches and corridors
    if dThreshold is not None:
        tic2 = time.perf_counter()
        labels = np.asarray(pLabels)
        if pAttr == 'area':
            attr = np.asarray(pAreas, dtype=np.float64) * cSize**2
        else:
            attr = np.asarray(ppSum, dtype=np.float64)
        # Network node of each patch label
        node = np.zeros(labels.max() + 1, dtype=np.int64)
        node[labels] = np.arange(len(labels))
        linkp = pn.link_probability(np.asarray(lcdList), tForm, linkDist)
        net = pn.pc_importance(attr, node[ecc[:, 2]], node[ecc[:, 3]], linkp,
                               minP=minP, nThreads=nThreads)
        cAttDf['linkp'] = linkp
        cAttDf['dPC'] = net['link_dpc']
        cAttDf['dPCrank'] = cAttDf['dPC'].rank(ascending=False, method='min').astype(int)
        pdf = pd.DataFrame({'attr': attr, 'dPC': net['dpc'],
                            'dPCintra': net['intra'], 'dPCflux': net['flux'],
                            'dPCconn': net['connector']}, index=labels)
        pdf['dPCrank'] = pdf['dPC'].rank(ascending=False, method='min').astype(int)
        print(f'Patch network: {len(labels)} patches, {len(linkp)} corridors '
              f'({int((linkp > 0).sum())} with probability > 0 at link distance {linkDist:g}), '
              f'PC numerator {net["pcnum"]:.6g}, equivalent connected '
              f'{pAttr} (ECA) {net["eca"]:.6g} of {attr.sum():.6g} '
              f'({100 * net["eca"] / attr.sum():.2f}%)', flush=True)
        print(f'Network importance took {time.perf_counter() - tic2:0.4f} seconds', flush=True)

    # Convert attributes to geodataframe of points
    gdf = gpd.GeoDataFrame(cAttDf, geometry=gpd.points_from_xy(cAttDf.xco, cAttDf.yco), crs=csCrs)
    # Save to file
    gdf.to_file(ocorrpoints)

    # Concatenate corridor polygons to a single geodataframe
    bigPoly = pd.concat(polyList)
    # Add attributes to polygons
    bigPoly = pd.concat([bigPoly, cAttDf], axis=1)
    # Set crs
    bigPoly.set_crs(csCrs, inplace=True)
    # Write corridor polygons to shapefile
    bigPoly.to_file(ocorrpoly)

    # Write high value patches to shapefile
    if dThreshold is not None:
        patchShape = patchShape.join(pdf)
    # Set crs
    patchShape.set_crs(csCrs, inplace=True)
    patchShape.to_file(hvpatches)

    # Write high value patches to tiff
    cf.arrayToGeoTiff(np.expand_dims(markers, axis=0), opatchestiff, profilecs)

    # Add a dimension to the array (the rasterio profile expects
    # a dimension corresponding to number of bands)
    rsumCorr = np.expand_dims(rsumCorr, axis=0)
    # Write sum of corridors to tiff
    cf.arrayToGeoTiff(rsumCorr, osumcorr, profilecs)

    toc = time.perf_counter()
    print(f"Prioritizing corridors and kernels took {toc - tic:0.4f} seconds", flush=True)

if __name__ == "__main__":
    main()
