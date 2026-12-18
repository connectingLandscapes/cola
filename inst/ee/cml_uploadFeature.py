# -*- coding: utf-8 -*-
"""
Created on Sun Jul 16 21:00:16 2023
Cinnects EE from command line
@author: ig299
"""

#%%
# IMPORTS
import ee
import sys
import geemap
#from geemap import geojson_to_ee, ee_to_geojson
import pandas as pd 
import geopandas as gpd
import json
from shapely.geometry import Point, box
import os
from pathlib import Path
import argparse
from sat_ts_fusion import eecolatools as ect


#%%

# =============================================================================
# 0. ARGUMENT PARSING
# =============================================================================

def parse_args():
    p = argparse.ArgumentParser(description='Download GEE files to Google Drive')
    # ── Core identifiers (shared across scripts) ──────────────────────────────
    p.add_argument('--ee_project',   type=str, default='geersprocessing')
    p.add_argument('--point_path',      type=str, required=True,
                   help = 'Path to the local point file. If there spaces "quote the whole path"')
    p.add_argument('--ee_layer',      type=str, required=True,
                   help='Path of the layer to create')
    p.add_argument('--presence_col', type=str, default='preabs',
                   help='Name of the column containing the 0/1 integer values of presence and absences'
                   'If not provided, preabs col will be created and all points filled with 1')
    p.add_argument('--number_abs', type=str, default='0',
                   help='Number of absences to simulate. Can be an integer or a % of the original presence'
                   ' e.g. 100 for ine hundred points or 100% for same amount in the points in the layer')
    p.add_argument('--abs_method',  type=str, required=False,
                   help='Method for creating absences: background, blocks, environmental'
                   'similarity')
    p.add_argument('--block_size',  type=int, required=False, default=10000,
                   help='Block size to create absences. Default 10km if not provided')

    return p.parse_args()

args = parse_args()

#%%
# =============================================================================
# 1. DERIVED PARAMETERS
# =============================================================================

# Path to file holding xy coordinates
project_name = args.ee_project # project name
shapefile_path = args.point_path # shapefile path
ee_layer = args.ee_layer # ee asset
number_abs = str(args.number_abs) # % of absences based of presences
presence_col = args.presence_col
abs_method = args.abs_method
block_size = args.block_size

# os.chdir('C:/cola/sessions/demo')
# project_name = 'gonzalezivan'
# shapefile_path = 'C:/cola/sessions/demo/points.shp'
# ee_layer = 'projects/gonzalezivan/assets/demo/er_points'
# number_abs = '100%'
# presence_col = 'preabs'
# abs_method = 'background'
# block_size = None


##  Function: Create folder if doesn't exists
def ensure_folder(path):
    """Create an Earth Engine folder if it doesn't exist."""
    try:
        ee.data.getAsset(path)
        print(f"Folder exists: {path}")
    except ee.EEException:
        ee.data.createAsset({"type": "FOLDER"}, path)
        print(f"Folder created: {path}")
#
#        
def remove_duplicates(data, grain_size):
    # Select one occurrence record per pixel at the chosen spatial resolution
    random_raster = ee.Image.random().reproject('EPSG:4326', None, grain_size)
    rand_point_vals = random_raster.sampleRegions(
        collection=ee.FeatureCollection(data), geometries=True
    )
    return rand_point_vals.distinct('random')
#
#
def explode_multipoints(geom):
    if geom.geom_type == 'MultiPoint':
        return list(geom.geoms)
    return [geom]


# import os
# os.chdir('N:/My Drive/git/cola/inst/ee')
# /home/shiny/.local/share/r-miniconda/envs/cola/bin/python /home/shiny/sat_ts_fusion/cml_uploadFeature.py gonzalezivan /home/shiny/test/anoa66sp.shp projects/gonzalezivan/assets/cola/anoa66sp
# C:/Users/ig299/AppData/Local/r-miniconda/envs/cola/python.exe "N:/My Drive/git/cola/inst/ee/cml_uploadFeature.py" gonzalezivan C:/Users/ig299/cola/ptsa.shp projects/gonzalezivan/assets/cola/aaupl20 20
# C:/Users/gonza/AppData/Local/r-miniconda/envs/cola/python.exe "N:/My Drive/git/cola/inst/ee/cml_uploadFeature.py" gonzalezivan C:/cola/anoa/anoa_test.shp projects/gonzalezivan/assets/cola/anoa66 20
def main() -> None:
    #%%

    # INPUTS
    # Path to file holding xy coordinates
    #project_name = sys.argv[1] # project name
    #shapefile_path = sys.argv[2] # shapefile path
    #ee_layer = sys.argv[3] # ee asset
    #percabs = int(sys.argv[4]) # % of absences based of presences
    # try:
    #     eelogpath = str(sys.argv[5]) # 
    #     if not os.path.isdir(eelogpath):
    #         Path(eelogpath).mkdir(parents=True, exist_ok=True)
    #     if not os.path.isdir(eelogpath):
    #         eelogpath = ""
    # except IndexError:
    #     eelogpath = ""
        
        
    # shapefile_path = '/home/shiny/test/anoa66.shp'
    # shapefile_path = 'C:/Users/ig299/cola/ptsa.shp'
    # shapefile_path = 'C:/cola/tiger40pts.shp'
    # eelogpath = 'C:/Users/ig299/cola/eelogpath'
    # project_name = 'gonzalezivan'
    # percabs = 0 60
    # ee_layer = 'projects/gonzalezivan/assets/cola2/tiger50'  
  
  # Convert distance threshold to float or integer
    try:
      ee.Initialize(project = project_name)
    except:
      ee.Authenticate()
      ee.Initialize(project = project_name)
    
    try:
      ee.Authenticate()
      ee.Initialize(project = project_name)
      print('\nEE initialized\n')
    except:
      print('\nERROR: no EE initialized\n')
      exit(1)
   
    ## Create folder if not existing
    ensure_folder( os.path.dirname(ee_layer) )


    # try:
    #     # Attempt to get asset information
    #     info = ee.data.getInfo(ee_layer)
    #     return info is None
    # except Exception as e:
    #     # Handle errors (e.g., asset doesn't exist)
    #     print(' Asset exists, error:')
    #     print(e)
    #     return False
  
    #%%
    #print('reading')
    # Read the shapefile into a GeoDataFrame
    gdf0 = gpd.read_file(shapefile_path)
    # type(gdf)
    if 'MultiPoint' in list(set(gdf0.geom_type)):
        print (' Exploding multipoint')
        # Convert MULTIPOINT to individual POINT features
        from shapely.geometry import MultiPoint
        #
        gdf0 = explode_multipoints(gdf0)
    #
    gdf = gdf0.explode(index_parts=False)
    #
    minx, miny, maxx, maxy = gdf.total_bounds
    #
    # Assign preabs column to 0 if not existing
    if presence_col not in gdf.columns:
        #gdf = gdf.assign(preabs=1)
        # type( gdf )
        gdf[presence_col] = 1 
        print (  f' Creating the missing presence/absence column. Creating "{presence_col}" column, assigning 1 to all features')
    # 
    #
    #%%
    if 'year' not in gdf.columns:
        #gdf = gdf.assign(preabs=1)
        print (  ' WARNING: "year" column not found. The script will not continue')
        print (  ' This isssue can cause problems and not reflect the reality.')
    else:
        # Create bounding box polygon
        extent_poly = box(minx, miny, maxx, maxy)
        gpdbox = gpd.GeoDataFrame(geometry=[extent_poly], crs=gdf.crs)
        #
        # Estimating how many absences
        if '%' in number_abs:
            try:
                numabs = float(number_abs.replace("%", ""))
                numabs  = int((float(numabs)/100)*gdf.size)
            except:
                print( 'No valid percentage. Skipping absences')
        else:
            try:
                numabs = int(number_abs)
            except:
                print( 'No valid number. Skipping absences')
        #            
        # Simulate abs
        if numabs != '0':
            # bounds = ee.Geometry.Rectangle(extents.values(["longitude_min", "latitude_min", "longitude_max", "latitude_max"]))
            # bounds = ee.Geometry.Rectangle([minx, miny, maxx, maxy])
            # refimage = ee.Image("USGS/SRTMGL1_003").clip(bounds)
            # extabs = refimage.sample(scale=30, numPixels=percabs, geometries=True)
            print (  f' Creating {str(numabs)} absences, assigning 0 to all new features in the "{presence_col}" column')
            print('Simulating using method:', abs_method)
            from shapely.geometry import Polygon
            pol = gpd.GeoSeries([Polygon([(minx, miny), (maxx, miny), (maxx, maxy), (minx, maxy)])])

            # x = 3, 4; y = -1, 1
            # s = gpd.GeoSeries([Polygon([(3, -1), (4, -1), (4, 1), (3, 1)])])
            if abs_method == 'background':
                extabs = pol.sample_points(size = numabs )
                abspts = gpd.GeoDataFrame(geometry=extabs, crs=gdf.crs).explode(index_parts=True)
                abspts[presence_col] = 0
                abspts['year'] = min(gdf['year'])
                print (  ' Assiging' + str(min(gdf['year']) ) +' as absences year')
                gdf = pd.concat([gdf, abspts], ignore_index=True)#.fillna('NA')
                # type(gdf)
                # abspts.plot()
                # gdf2.plot(c=gdf2['preabs']+1) 
            #
            elif abs_method == 'blocks':
                ee_data_raw = geemap.geopandas_to_ee(gdf)
                # block_size = 1000
                gdf2 = remove_duplicates(ee_data_raw, block_size)
                print('Original data size:', ee_data_raw.size().getInfo())
                print('Final data size:', gdf2.size().getInfo())
                gdf = gdf2
            #
            elif abs_method == 'environmental':
                2
                
            #
            new_name = shapefile_path.replace(".shp", "and" + str(numabs) + "simabs.shp")
            gdf.to_file( new_name )
            print (  f' Writing local file with absences: {new_name}')
        #    
        # Convert it into geo-json 
        json_df = json.loads(gdf.explode(index_parts=False).to_json())
        json_box = json.loads(gpdbox.explode(index_parts=False).to_json())
        #    
        # create a gee object with geemap
        # ee_object = geemap.geojson_to_ee(json_df) # old - no working
        ee_object = ee.FeatureCollection(json_df)
        #ee_object = geemap.shp_to_ee(shapefile_path)
        #ee_object = geemap.geopandas_to_ee(json_df)
        #ee_object = geemap.geopandas_to_ee(gdf)
        #ee_box = geemap.geojson_to_ee(json_box) # old - no working
        ee_box = ee.FeatureCollection(json_box)
        #
        #
        # upload this object to earthengine
        #asset = os.path.join(folder, asset_name)
        #
        #%%
        #create and launch the task
        task_config = {
            'collection': ee_object, 
            'description':'Uploading shapefile', # + ee_layer, #+ hapefile_path,
            'assetId': 'projects/gonzalezivan/assets/demo/er_points_abs_block' # ee_layer.replace('.shp', '')
        }
        #
        box_tax_config = {
            'collection': ee_box, 
            #'description':'Uploading box '+ee_layer,
            'description':'Uploading box',
            'assetId': ee_layer.replace('.shp', '')+'_box'
        }
        #
        try:
          task = ee.batch.Export.table.toAsset(**task_config)
          task.start()
          print(' ++ Points upload submitted: ', task)
          print(task_config)
          #if not eelogpath == "":
          #    ect.writeTask(task, eelogpath)
        except Exception as e:
          # Handle errors (e.g., asset doesn't exist)
          print(' ERROR, task not initialized: ')
          print(e)
          return False
        #
        try:
          taskbox = ee.batch.Export.table.toAsset(**box_tax_config)
          taskbox.start()
          print(' ++ Box upload submitted: ', taskbox)
          print(box_tax_config)
          #if not eelogpath == "":
          #    ect.writeTask(taskbox, eelogpath)
        except Exception as e:
          # Handle errors (e.g., asset doesn't exist)
          print(' ERROR, box task not initialized: ')
          print(e)
          return False
        
        # params2  = {
            #     'id': ee_layer.replace('.shp', 'Ingest'),
            #     'description':'testfromTableIng',
            #     'assetId': ee_layer.replace('.shp', '')
            # }
            # 
            # idx = ee.data.newTaskId()
            # ee.data.startTableIngestion(request_id = idx, params2, allow_overwrite=False)
            # manifest = {
            #   'name': 'projects/my-project/assets/asset-name',
            #   'tilesets': [
            #     {
            #       'sources': [
            #         {
            #           'uris': [
            #             'gs://my-bucket/filename.tif'
            #           ]
            #         }
            #       ]
            #     }
            #   ]
            # }
            # ee.data.startIngestion(None, manifest)
# End function

if __name__ == "__main__":
    main()
