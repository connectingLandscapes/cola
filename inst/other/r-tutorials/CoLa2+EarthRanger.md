CoLa2+EarthRanger Integration tutorial
================
<Ivan.Gonzalez@nau.edu>, <Patrick.Jantz@nau.edu>,
2026-11-22

# CoLa2+EarthRanger

This tutorial generates a species distribution model (SDM) using CoLa
new modules. You will use EarthRanger API (via ecoscope Python package)

### 1. Obtain points from EarthRanger

Access and download points from EarthRanger server, using ecoscope
Python package.

``` r
library(cola)
# (wd <- file.path(Sys.getenv('COLA_DATA_PATH'), sessionIDgen(folder = TRUE)))
(wd <- 'C:/cola/cola2')
```

    ## [1] "C:/cola/cola2"

``` r
dir.create(wd, showWarnings = FALSE)

erPoints <- file.path(wd, 'ERpoints.shp') # In UTM
erPointsLatLon <- file.path(wd, 'ERpoints_latLon.shp') # In Lat-Lon
erRaster <- file.path(wd, 'ERraster.tif')
```

``` r
# Run if file doesn't exists
if (!file.exists(erPoints)){
  ERpoints <- cola::earthRanger_py(
      server = 'https://twiga.pamdas.org', 
      username = 'IGonzalez', 
      pwd = 'temp12345',
      datefrom = '2025-12-15',
      dateto = '2025-12-31',
      subject = 'NAM_test',
      outshp = erPoints, 
      outshpll = erPointsLatLon, 
      outtif = erRaster,
      dokde = 1,
      spatresinmeters = 10000)
}
```

``` r
#  ==== CoLa START  ========================================
# 
#    CMD EarthRanger:
# C:/Users/gonza/AppData/Local/r-miniconda/envs/earthranger/python.exe C:/Users/gonza/AppData/Local/R/win-library/4.5/cola/ee/cml_connectER.py --server https://twiga.pamdas.org --username IGonzalez --pwd temp12345 --datefrom 2025-12-15 --dateto 2025-12-31 --subject NAM_test --outtif C:/cola/cola2/ERraster.tif --outshp C:/cola/cola2/ERpoints.shp --outshplatlon C:/cola/cola2/ERpoints_latLon.shp --dokde 1 --spatresinmeters 10000
# 
# ERR: C:\Users\gonza\AppData\Local\r-miniconda\envs\earthranger\lib\site-packages\google\api_core\_python_version_support.py:223: FutureWarning: You are using a non-supported Python version (3.10.21). Google will not post any further updates to google.api_core supporting this Python version. Please upgrade to the latest Python version, or at least Python 3.11, and then update google.api_core.
# ERR:   warnings.warn(message, FutureWarning)
# 
# ════════════════════════════════════════════════════════════
#   EarthRanger → CoLa  |  Live Data Integration
# ════════════════════════════════════════════════════════════
# 
# Connecting to EarthRanger: https://twiga.pamdas.org
# Pulling relocations  |  group: NAM_test  |  2025-12-15 → 2025-12-31
# Downloading Observations for subject_id=bca6ce9c-4f4d-4017-81d3-266c218b437e: 100%|██████████| 8/8 [00:03<00:00,  2.33it/s]
#   Retrieved 407 relocations.
#   Reprojecting to EPSG:32734
#   Source points → C:/cola/cola2/ERpoints.shp  (407 points)
#   Source points → C:/cola/cola2/ERpoints_latLon.shp  (407 points)
# 
# ════════════════════════════════════════════════════════════
#  Done. CoLa inputs ready:
#   Source points shapefile: C:/cola/cola2/ERpoints.shp
# Source lat-lon points shapefile: C:/cola/cola2/ERpoints_latLon.shp
#    Calculating KDE
#   Habitat suitability raster → C:/cola/cola2/ERraster.tif  (100×100 px at 10000 m)
# ════════════════════════════════════════════════════════════
# 
#  ==== CoLa END    ========================================
```

### 2. Plot the downlodaded layers

``` r
library(terra)
```

    ## terra 1.8.54

``` r
rastLayer <- rast( erRaster )
# plot(rastLayer, main = 'KDE')

vectLayer <- vect( erPoints )
dim(vectLayer)
```

    ## [1] 407   6

``` r
plot(vectLayer, main = 'Earth Ranger points')
```

![](CoLa2+EarthRanger_files/figure-gfm/earthrangerplot-1.png)<!-- -->

``` r
# Check year values
range(vectLayer$year)
```

    ## [1] 2025 2025

``` r
# table(vectLayer$year)
```

### 3. Start CoLa2

You need to set up an GEE account before using CoLa2. Then is necessary
to initialize your user account locally. Run the following R command to
obtain instructions. Place your GEE account/project name as argument for
`ee.Authenticate(YOUR_USER)`. This is required to run just once right
after CoLa2 installation and before the first attempt to connect GEE

``` r
cola::initialize_cola_ee(py = Sys.getenv("ER_PYTHON_PATH"))
```

    ## Run this 3 commands:

    ##   # 1. Start Python In your system (not R) console:

    ## C:/Users/gonza/AppData/Local/r-miniconda/envs/earthranger/python.exe

    ##   # 2. In Python, load ee module:

    ## import ee

    ##   # 3. In Python, initialize ee with your username. Then, finish the steps in your browser:

    ## ee.Authenticate()

The result should be `True` This should authenticate you inside CoLa-GEE
python streamflow.

### 4. Upload the layer to GEE

We dont’t have absences yet, so we will ask the script to simulate the
same amount of background points (spatial random so far) as the
downloaded from EarthRanger. The upload function will create also a
bound-box layer `{EE_LAYER}_box`

``` r
## Your username
project_name <- 'gonzalezivan'

## GEE path. Adjust to your GEE user or project
gee_folder <- 'projects/gonzalezivan/assets/demo'

## Asset to create in EE
ee_point_layer <- paste0(gee_folder,'/er_points')

## This script creates the following layer in GEE
ee_box_layer <- paste0(ee_point_layer, '_box')
```

``` r
## Upload the layer 
cola2Upl <- cola::localPoints2ee_py(
    ee_project = project_name,
    point_path = erPointsLatLon,
    ee_layer = ee_point_layer,
    presence_col = NULL, # We dont have one. CoLa2 creates 'preabs' automatically
    num_abs = nrow(vectLayer))
```

``` r
## 
##  ==== CoLa START  ======================================== 
## 
##    - CoLa2 Feature upload  - 
##   Uploading points as: projects/gonzalezivan/assets/demo/er_points 
## 
##   CMD Raster export: 
## C:/Users/gonza/AppData/Local/r-miniconda/envs/cola/python.exe C:/Users/gonza/AppData/Local/R/win-library/4.5/cola/ee/cml_uploadFeature.py --ee_project gonzalezivan --point_path C:/cola/cola2/ERpoints_latLon.shp --ee_layer projects/gonzalezivan/assets/demo/er_points --number_abs 407 --abs_method background
## 
##   Check the progress of the tasks in: 
##     https://code.earthengine.google.com/#
## 
##  
## EE initialized 
##  
## Folder exists: projects/gonzalezivan/assets/demo 
##  Creating the missing presence/absence column. Creating "preabs" column, assigning 1 to all features 
##  Creating 407 absences, assigning 0 to all new features in the "preabs" column 
##  Assiging2025 as absences year 
##  Writing file  
##  ++ Points upload submitted:  <Task VCWU33QFIYFE2DCFVDVDF2D7 Type.EXPORT_TABLE: Uploading shapefile (State.UNSUBMITTED)> 
## {'collection': <ee.featurecollection.FeatureCollection object at 0x00000207C7F04710>, 'description': 'Uploading shapefile', 'assetId': 'projects/gonzalezivan/assets/demo/er_points'} 
##  ++ Box upload submitted:  <Task E2SXKLNDW6JAGXILXA36J4JS Type.EXPORT_TABLE: Uploading box (State.UNSUBMITTED)> 
## {'collection': <ee.featurecollection.FeatureCollection object at 0x00000207C7F050A0>, 'description': 'Uploading box', 'assetId': 'projects/gonzalezivan/assets/demo/er_points_box'} 
##  ==== CoLa END    ========================================
```

You can visit: `https://code.earthengine.google.com/#` to check the
progress in the upload task. Usually takes few minutes.

### 5. Extract pixel values

Collect the imagery pixel values at the points locations. This
operations creates a table with `r` rows, and `b` columns, `r` x `b`.
`r` is number of records and `b` is number of bands. This task

``` r
model_name <- 'modelA'
species_name <- 'spA'

cola2Ext <- cola::sdm_extract_py(
  ee_project = project_name,
  gee_assets = gee_folder, # Saving results here
  occurrence_asset = ee_point_layer,
  species = species_name,
  model_id = model_name,
  batch_size = 5000, 
  batch_year = min(range(vectLayer$year)),
  working_dir = wd, # Local folder 
  max_concurrent = 5, # Number of tiles to be executed simultaneously
  column_train = "preabs", # Column with 0 / 1
  predictor_source = "modis" # 
  )
```

    ## 
    ## 
    ##  ==== CoLa START  ======================================== 
    ## 
    ##    - CoLa2 Covariates + points extract - 
    ##   Creating GEE results in: 
    ##   [GEE_ASSETS]/[SPECIES]_SDM_[SOURCE]_[SCALE]m_exports_[MODEL-ID] 
    ##  projects/gonzalezivan/assets/demo/spA_SDM_modis_250m_exports_modelA
    ##   The assets will be named as: SDM_MODIS_[SPECIES]_[YEAR]_b01 
    ##  The local log file is saved here: [WORKING_DIR]/completed_batches_[SPECIES]_[SOURCE]_[SCALE]m_[MODEL_ID].txt 
    ##        C:/cola/cola2/completed_batches_spA_modis_250m_modelA.txt 
    ## 
    ##  CMD SDM extraction ( single ): 
    ## 
    ##  C:/Users/gonza/AppData/Local/r-miniconda/envs/cola/python.exe C:/Users/gonza/AppData/Local/R/win-library/4.5/cola/ee/sat_ts_fusion/fusion/sdm_extraction.py --ee_project gonzalezivan --species spA --model_id modelA --working_dir C:/cola/cola2 --run_mode single --batch_year 2025 --batch_num 1 --batch_size 5000 --max_concurrent 5 --occurrence_asset projects/gonzalezivan/assets/demo/er_points --column_train preabs --gee_assets projects/gonzalezivan/assets/demo --predictor_source modis --gap_years 2 
    ## 
    ## 
    ##   Check the progress of the tasks in: 
    ##     https://code.earthengine.google.com/#
    ## 
    ## Folder exists: projects/gonzalezivan/assets/demo 
    ## Species:          spA 
    ## Model ID:         modelA 
    ## Source / scale:   modis / 250 m 
    ## Export folder:    projects/gonzalezivan/assets/demo/spA_SDM_modis_250m_exports_modelA 
    ## Response column:  preabs 
    ## Log file:         C:/cola/cola2\completed_batches_spA_modis_250m_modelA.txt 
    ## Coverage OK: 814 points, years 2025-2025 within modis 2001-2025 
    ##   Exists:  projects/gonzalezivan/assets/demo/spA_SDM_modis_250m_exports_modelA 
    ##  
    ## Single-batch: year=2025, batch=1 
    ## Points: 814 
    ## Cost estimate 
    ## ------------- 
    ## Stage               EECU-h                 range     tasks   wall-clock 
    ## extraction             8.6              4.3-12.9         1        1 min 
    ## TOTAL                  8.6              4.3-12.9         1        1 min 
    ## Share of monthly batch quota: community 5.7%, contributor 0.9%, partner 0.0% 
    ## Task started: SDM_MODIS_spA_2025_b01 
    ## 18:01 -- 1 running... 
    ## FAIL SDM_MODIS_spA_2025_b01: Cannot overwrite asset 'projects/gonzalezivan/assets/demo/spA_SDM_modis_250m_exports_modelA/SDM_MODIS_spA_2025_b01'. 
    ## All tasks complete. 
    ## Rows written: 814/814 
    ##  ==== CoLa END    ========================================

``` r
##  ==== CoLa START  ======================================== 
## 
##    - CoLa2 Covariates + points extract - 
##   Creating GEE results in: 
##   [GEE_ASSETS]/[SPECIES]_SDM_[SOURCE]_[SCALE]m_exports_[MODEL-ID] 
##  projects/gonzalezivan/assets/demo/spA_SDM_modis_250m_exports_modelA
##   The assets will be named as: SDM_MODIS_[SPECIES]_[YEAR]_b01 
##  The local log file is saved here: [WORKING_DIR]/completed_batches_[SPECIES]_[SOURCE]_[SCALE]m_[MODEL_ID].txt 
##        C:/cola/cola2/completed_batches_spA_modis_250m_modelA.txt 
## 
##  CMD SDM extraction ( single ): 
## 
##  C:/Users/gonza/AppData/Local/r-miniconda/envs/cola/python.exe C:/Users/gonza/AppData/Local/R/win-library/4.5/cola/ee/sat_ts_fusion/fusion/sdm_extraction.py --ee_project gonzalezivan --species spA --model_id modelA --working_dir C:/cola/cola2 --run_mode single --batch_year 2025 --batch_num 1 --batch_size 5000 --max_concurrent 5 --occurrence_asset projects/gonzalezivan/assets/demo/er_points --column_train preabs --gee_assets projects/gonzalezivan/assets/demo --predictor_source modis --gap_years 2 
## 
## 
##   Check the progress of the tasks in: 
##     https://code.earthengine.google.com/#
## 
## Folder exists: projects/gonzalezivan/assets/demo 
## Species:          spA 
## Model ID:         modelA 
## Source / scale:   modis / 250 m 
## Export folder:    projects/gonzalezivan/assets/demo/spA_SDM_modis_250m_exports_modelA 
## Response column:  preabs 
## Log file:         C:/cola/cola2\completed_batches_spA_modis_250m_modelA.txt 
## Coverage OK: 814 points, years 2025-2025 within modis 2001-2025 
##   Exists:  projects/gonzalezivan/assets/demo/spA_SDM_modis_250m_exports_modelA 
##  
## Single-batch: year=2025, batch=1 
## Points: 814 
## Cost estimate 
## ------------- 
## Stage               EECU-h                 range     tasks   wall-clock 
## extraction             8.6              4.3-12.9         1        1 min 
## TOTAL                  8.6              4.3-12.9         1        1 min 
## Share of monthly batch quota: community 5.7%, contributor 0.9%, partner 0.0% 
## Task started: SDM_MODIS_spA_2025_b01 
## 16:24 -- 1 running... 
## FAIL SDM_MODIS_spA_2025_b01: Cannot overwrite asset 'projects/gonzalezivan/assets/demo/spA_SDM_modis_250m_exports_modelA/SDM_MODIS_spA_2025_b01'. 
## All tasks complete. 
## Rows written: 814/814 
##  ==== CoLa END    ========================================
```

### 6. Train the model

Train the model by identifying which variables separates better the
presences (1) and absences (0) in your dataset.

``` r
cola2Fit <- cola::sdm_model_fitting_py(
  ee_project = project_name,
  gee_assets = gee_folder, # Saving results here
  species = species_name,
  model_id = model_name,
  modex = 'binary',
  target_col = "preabs", # Column with 0 / 1 
  predictor_source = "modis",
  working_dir = wd, # Local folder 
  local_csv = file.path(wd, 'ee_training_modelA_spA.csv'),
  imp_thresh = 0.2,
  categorical_threshold = 10,
  )
```

``` r
## 
## 
##  ==== CoLa START  ======================================== 
## 
##    - CoLa2 Model fitting - 
##    Creating local results in [WORKING_DIR] - C:/cola/cola2 
##    Files are:  modelA_rf_final.pkl, modelA_selected_features.csv, modelA_rf_sizing.csv,  modelA_rf_summary.csv 
## 
##  Creating GEE results in [GEE_ASSETS] - projects/gonzalezivan/assets/demo 
##   Assets are:  modelA_RF_classifier, modelA_RF_classifier_strings, modelA_selected_features 
## 
## 
##   CMD SDM model fitting: 
## C:/Users/gonza/AppData/Local/r-miniconda/envs/cola/python.exe C:/Users/gonza/AppData/Local/R/win-library/4.5/cola/ee/sat_ts_fusion/fusion/sdm_model_fitting.py --ee_project gonzalezivan --species spA --model_id modelA --mode binary --target_col preabs --gee_assets projects/gonzalezivan/assets/demo --working_dir C:/cola/cola2 --local_csv C:/cola/cola2/ee_training_modelA_spA.csv --predictor_source modis --imp_thresh 0.2 --categorical_threshold 10
## 
##   Check the progress of the tasks in: 
##     https://code.earthengine.google.com/#
## 
## ============================================================ 
## SDM RF MODEL FITTING PIPELINE 
## Species: SPA | Model ID: modelA | Mode: BINARY 
## Training assets: projects/gonzalezivan/assets/demo/spA_SDM_modis_250m_exports_modelA 
## Working dir:     C:\cola\cola2 
## GEE classifier:  projects/gonzalezivan/assets/demo/modelA_RF_classifier 
## ============================================================ 
##  
## STEP 1: Loading data 
## ---------------------------------------- 
## Loading from EE assets: projects/gonzalezivan/assets/demo/spA_SDM_modis_250m_exports_modelA 
## Found 1 batch assets in projects/gonzalezivan/assets/demo/spA_SDM_modis_250m_exports_modelA 
##   [1/1] SDM_MODIS_spA_2025_b01... 814 rows 
##  
## Merged: 814 rows x 177 columns 
## Saved: C:\cola\cola2\ee_training_modelA_spA.csv 
## Features before cleaning: 172 
## Presences: 407 (50.0%) | Absences: 407 
## Dropping 1 all-sentinel columns 
## Replacing 4305 sentinels and 0 NAs with fill values 
## Removing 26 near-zero variance features 
## Features after cleaning: 145 
## Categorical: 1 | Continuous: 144 
##  
## STEP 2: Full model baseline 
## ---------------------------------------- 
## Full ORSS: 0.9519 | Target (95%): 0.9043 | Size: 2.3 MB 
##  
## STEP 3: Variable selection 
## ---------------------------------------- 
##  
## --- Iteration 1: trying 20 MRMR features --- 
## ERR:   0%|          | 0/144 [00:00<?, ?it/s]  2%|▏         | 3/144 [00:00<00:08, 17.13it/s]  3%|▎         | 5/144 [00:00<00:09, 14.01it/s]  5%|▍         | 7/144 [00:00<00:10, 13.01it/s]  6%|▋         | 9/144 [00:00<00:10, 12.82it/s]  8%|▊         | 11/144 [00:00<00:10, 12.69it/s]  9%|▉         | 13/144 [00:00<00:10, 12.57it/s] 10%|█         | 15/144 [00:01<00:10, 12.50it/s] 12%|█▏        | 17/144 [00:01<00:10, 12.26it/s] 13%|█▎        | 19/144 [00:01<00:09, 12.52it/s] 15%|█▍        | 21/144 [00:01<00:09, 12.74it/s] 16%|█▌        | 23/144 [00:01<00:09, 12.61it/s] 17%|█▋        | 25/144 [00:01<00:09, 12.76it/s] 19%|█▉        | 27/144 [00:02<00:09, 12.48it/s] 20%|██        | 29/144 [00:02<00:08, 13.18it/s] 22%|██▏       | 31/144 [00:02<00:08, 13.80it/s] 23%|██▎       | 33/144 [00:02<00:07, 14.29it/s] 24%|██▍       | 35/144 [00:02<00:07, 14.84it/s] 26%|██▌       | 37/144 [00:02<00:06, 15.43it/s] 27%|██▋       | 39/144 [00:02<00:06, 15.10it/s] 28%|██▊       | 41/144 [00:03<00:06, 15.22it/s] 30%|██▉       | 43/144 [00:03<00:08, 12.19it/s] 31%|███▏      | 45/144 [00:03<00:07, 13.40it/s] 33%|███▎      | 47/144 [00:03<00:06, 13.93it/s] 34%|███▍      | 49/144 [00:03<00:06, 14.69it/s] 35%|███▌      | 51/144 [00:03<00:06, 15.27it/s] 37%|███▋      | 53/144 [00:03<00:05, 15.36it/s] 38%|███▊      | 55/144 [00:03<00:05, 15.75it/s] 40%|███▉      | 57/144 [00:04<00:05, 15.49it/s] 41%|████      | 59/144 [00:04<00:05, 16.22it/s] 42%|████▏     | 61/144 [00:04<00:05, 16.60it/s] 44%|████▍     | 63/144 [00:04<00:04, 16.61it/s] 45%|████▌     | 65/144 [00:04<00:04, 17.05it/s] 47%|████▋     | 67/144 [00:04<00:04, 17.30it/s] 48%|████▊     | 69/144 [00:04<00:04, 16.89it/s] 49%|████▉     | 71/144 [00:04<00:04, 16.99it/s] 51%|█████     | 73/144 [00:05<00:04, 17.16it/s] 52%|█████▏    | 75/144 [00:05<00:03, 17.36it/s] 53%|█████▎    | 77/144 [00:05<00:03, 17.33it/s] 55%|█████▍    | 79/144 [00:05<00:03, 17.55it/s] 56%|█████▋    | 81/144 [00:05<00:03, 18.03it/s] 58%|█████▊    | 83/144 [00:05<00:03, 17.76it/s] 59%|█████▉    | 85/144 [00:05<00:03, 18.01it/s] 60%|██████    | 87/144 [00:05<00:03, 18.25it/s] 62%|██████▏   | 89/144 [00:05<00:02, 18.46it/s] 63%|██████▎   | 91/144 [00:06<00:02, 18.22it/s] 65%|██████▌   | 94/144 [00:06<00:02, 19.11it/s] 67%|██████▋   | 96/144 [00:06<00:02, 19.05it/s] 69%|██████▉   | 99/144 [00:06<00:02, 19.65it/s] 71%|███████   | 102/144 [00:06<00:02, 20.96it/s] 73%|███████▎  | 105/144 [00:06<00:01, 21.54it/s] 75%|███████▌  | 108/144 [00:06<00:01, 20.41it/s] 77%|███████▋  | 111/144 [00:06<00:01, 21.79it/s] 79%|███████▉  | 114/144 [00:07<00:01, 21.81it/s] 81%|████████▏ | 117/144 [00:07<00:01, 23.07it/s] 83%|████████▎ | 120/144 [00:07<00:00, 24.75it/s] 85%|████████▌ | 123/144 [00:07<00:00, 25.01it/s] 88%|████████▊ | 126/144 [00:07<00:00, 25.68it/s] 90%|████████▉ | 129/144 [00:07<00:00, 26.29it/s] 92%|█████████▏| 132/144 [00:07<00:00, 26.96it/s] 94%|█████████▍| 135/144 [00:07<00:00, 27.05it/s] 96%|█████████▌| 138/144 [00:08<00:00, 12.61it/s] 98%|█████████▊| 141/144 [00:13<00:01,  1.65it/s] 99%|█████████▉| 143/144 [00:16<00:00,  1.24it/s]100%|██████████| 144/144 [00:16<00:00,  8.51it/s] 
##   Scale filter excluded 18 redundant variables: 
##     NDVI_amp_10km (r=0.903 with NDVI_amp_5km) 
##     pop_density_10km (r=0.821 with NDVI_p75_10km) 
##     EVI_amp_10km (r=0.804 with NDVI_amp_5km) 
##     chili_10km (r=0.902 with chili_5km) 
##     NDVI_p50_10km (r=0.918 with NDVI_p75_10km) 
##     bio15_10km (r=0.853 with NDVI_amp_5km) 
##     bio15_1km (r=0.884 with bio15_5km) 
##     bio15_250m (r=0.849 with bio15_5km) 
##     slope_10km (r=0.897 with lcluc_wet_short_5km) 
##     bio10_5km (r=0.840 with chili_5km) 
##     ... and 8 more 
## Selected: ['NDVI_amp_5km', 'EVI_p75_1km', 'NDVI_p75_10km', 'lcluc_trees_1km', 'lcluc_trees_10km', 'EVI_p75_10km', 'NDVI_amp_1km', 'chili_5km', 'bio15_5km', 'lcluc_terra_ht_5km', 'EVI_p50_10km', 'lcluc_wet_short_5km', 'slope_5km', 'lcluc_wet_ht_10km', 'mtpi_250m', 'NDVI_p75_1km', 'EVI_amp_5km', 'lcluc_wet_short_pct_1km', 'bio10_1km', 'bio08_5km'] 
## ORSS: 0.9459 (target: 0.9043) 
## OK: Meets target 
##  
## Permutation importance (top 20): 
##                 feature  importance  importance_pct 
##           NDVI_p75_10km    0.008885        0.339582 
##      lcluc_terra_ht_5km    0.003778        0.144373 
##     lcluc_wet_short_5km    0.002306        0.088131 
##            NDVI_amp_1km    0.001924        0.073514 
##            NDVI_amp_5km    0.001842        0.070385 
##               slope_5km    0.001526        0.058340 
##               mtpi_250m    0.001487        0.056831 
##            EVI_p50_10km    0.001343        0.051331 
##       lcluc_wet_ht_10km    0.001187        0.045381 
##             EVI_amp_5km    0.000887        0.033904 
## lcluc_wet_short_pct_1km    0.000524        0.020027 
##            NDVI_p75_1km    0.000424        0.016188 
##             EVI_p75_1km    0.000053        0.002013 
##               bio15_5km   -0.000202        0.000000 
##            EVI_p75_10km   -0.000288        0.000000 
##         lcluc_trees_1km   -0.000661        0.000000 
##               bio10_1km   -0.000705        0.000000 
##               bio08_5km   -0.000772        0.000000 
##        lcluc_trees_10km   -0.001011        0.000000 
##               chili_5km   -0.003472        0.000000 
##   Importance threshold: 20% of mean (7.692%) = 1.538% 
##  
## Removing 8 low importance features: 
##   EVI_p75_1km: 0.201% 
##   lcluc_trees_1km: 0.000% 
##   lcluc_trees_10km: 0.000% 
##   EVI_p75_10km: 0.000% 
##   chili_5km: 0.000% 
##   bio15_5km: 0.000% 
##   bio10_1km: 0.000% 
##   bio08_5km: 0.000% 
## ORSS after removal: 0.9260 
## OK: Still meets target 
##  
## Testing 1 categorical features: 
##   Baseline ORSS: 0.9260 
##   bio05_250m: ORSS = 0.9363 (+0.0104) OK added 
##  
##   Added 1 categorical features: ['bio05_250m'] 
##  
## ============================================================ 
## VARIABLE SELECTION COMPLETE 
## ============================================================ 
## Selected 13 features (12 continuous, 1 categorical): 
##    #  Type  Dir        r  Feature 
##   --  ----  ---  -------  ------------------------------ 
##    1. [cont]    -  -0.363  NDVI_amp_5km 
##    2. [cont]    -  -0.285  NDVI_p75_10km 
##    3. [cont]    -  -0.295  NDVI_amp_1km 
##    4. [cont]    -  -0.207  lcluc_terra_ht_5km 
##    5. [cont]    -  -0.326  EVI_p50_10km 
##    6. [cont]    +  +0.285  lcluc_wet_short_5km 
##    7. [cont]    +  +0.234  slope_5km 
##    8. [cont]    -  -0.185  lcluc_wet_ht_10km 
##    9. [cont]    +  +0.079  mtpi_250m 
##   10. [cont]    -  -0.195  NDVI_p75_1km 
##   11. [cont]    -  -0.207  EVI_amp_5km 
##   12. [cont]    +  +0.198  lcluc_wet_short_pct_1km 
##   13. [cat]    -    N/A   bio05_250m 
##  
## ORSS: 0.9363 | Full: 0.9519 | Retention: 98.4% 
##  
## STEP 4: Model sizing 
## ---------------------------------------- 
## Trees:  50, node:   5 -> ORSS: 0.9268, Size:   0.5MB OK 
## Trees:  50, node:  10 -> ORSS: 0.9056, Size:   0.3MB OK 
## Trees:  50, node:  20 -> ORSS: 0.9023, Size:   0.2MB FAIL 
## Trees:  50, node:  50 -> ORSS: 0.8518, Size:   0.1MB FAIL 
## Trees: 100, node:   5 -> ORSS: 0.9305, Size:   0.9MB OK 
## Trees: 100, node:  10 -> ORSS: 0.9014, Size:   0.6MB FAIL 
## Trees: 100, node:  20 -> ORSS: 0.8875, Size:   0.3MB FAIL 
## Trees: 100, node:  50 -> ORSS: 0.9072, Size:   0.2MB OK 
## Trees: 150, node:   5 -> ORSS: 0.9296, Size:   1.4MB OK 
## Trees: 150, node:  10 -> ORSS: 0.8986, Size:   0.8MB FAIL 
## Trees: 150, node:  20 -> ORSS: 0.8861, Size:   0.5MB FAIL 
## Trees: 150, node:  50 -> ORSS: 0.8593, Size:   0.2MB FAIL 
## Trees: 200, node:   5 -> ORSS: 0.9341, Size:   1.8MB OK 
## Trees: 200, node:  10 -> ORSS: 0.9008, Size:   1.1MB FAIL 
## Trees: 200, node:  20 -> ORSS: 0.8922, Size:   0.7MB FAIL 
## Trees: 200, node:  50 -> ORSS: 0.8651, Size:   0.3MB FAIL 
## Trees: 300, node:   5 -> ORSS: 0.9363, Size:   2.7MB OK 
## Trees: 300, node:  10 -> ORSS: 0.9174, Size:   1.7MB OK 
## Trees: 300, node:  20 -> ORSS: 0.8923, Size:   1.0MB FAIL 
## Trees: 300, node:  50 -> ORSS: 0.8659, Size:   0.5MB FAIL 
##  
## OK: Optimal: 300 trees, node 5, ORSS 0.9363, 2.7 MB 
##  
## STEP 5: Final model 
## ---------------------------------------- 
## Final ORSS: 0.9363 | Size: 2.7 MB 
##   Threshold:   0.452 
##   Sensitivity: 0.912 
##   Specificity: 0.747 
##   Accuracy:    0.829 
##   ORSS:        0.936  <- primary 
##   TSS:         0.658 
##   AUC:         0.899 
##   SEDI:        0.816 
##  
## STEP 6: Saving outputs 
## ---------------------------------------- 
## Model:    C:\cola\cola2\modelA_rf_final.pkl 
## Features: C:\cola\cola2\modelA_selected_features.csv 
## Sizing:   C:\cola\cola2\modelA_rf_sizing.csv 
## Summary:  C:\cola\cola2\modelA_rf_summary.csv 
##  
## STEP 7: GEE export 
## ---------------------------------------- 
##   Classifier: projects/gonzalezivan/assets/demo/modelA_RF_classifier 
##   Strings:    projects/gonzalezivan/assets/demo/modelA_RF_classifier_strings 
##   Features:   projects/gonzalezivan/assets/demo/modelA_selected_features 
##   Classifier export started 
##   Strings export started 
##   Features export started 
##   Waiting for the exports to finish... 
##   OK   modelA_RF_classifier 
##   OK   modelA_RF_strings 
##   OK   modelA_selected_features 
##  
## ============================================================ 
## PIPELINE COMPLETE 
## ============================================================ 
## Species:       spA 
## Model ID:      modelA 
## Features:      13 (12 cont, 1 cat) 
## Full ORSS:   0.9519 
## Final ORSS:  0.9363 (98.4% retention) 
## Trees:         300 | Node size: 5 | Size: 2.7 MB 
##  
## Local outputs: 
##   C:\cola\cola2\modelA_rf_final.pkl 
##   C:\cola\cola2\modelA_selected_features.csv 
##   C:\cola\cola2\modelA_rf_summary.csv 
##  
## GEE outputs: 
##   projects/gonzalezivan/assets/demo/modelA_RF_classifier 
##   projects/gonzalezivan/assets/demo/modelA_RF_classifier_strings 
##   projects/gonzalezivan/assets/demo/modelA_selected_features 
##  
## Detailed metrics: 
##   Threshold:   0.452 
##   Sensitivity: 0.912 
##   Specificity: 0.747 
##   Accuracy:    0.829 
##   ORSS:        0.936  <- primary 
##   TSS:         0.658 
##   AUC:         0.899 
##   SEDI:        0.816 
##  ==== CoLa END    ========================================
```

### 7. Predict

Predict wall-to-wall on a specific year

``` r
target_year <- 2025

cola2Pred <- cola::sdm_prediction_py(
  ee_project = project_name,
  species = species_name,
  model_id = model_name,
  gee_assets = gee_folder, # Saving results here
  range_asset = paste0(ee_point_layer, '_box'),
  target_year = target_year,
  gee_plot_code = TRUE
)
```

    ## 
    ## 
    ##  ==== CoLa START  ======================================== 
    ## 
    ##    - CoLa2 model prediction  - 
    ##     Creating GEE results in: [GEE_ASSETS]/[MODEL_ID]_prediction_[TARGET_YEAR]
    ##   projects/gonzalezivan/assets/demo/modelA_prediction_2025 
    ## 
    ##   CMD sdm model prediction: 
    ## C:/Users/gonza/AppData/Local/r-miniconda/envs/cola/python.exe C:/Users/gonza/AppData/Local/R/win-library/4.5/cola/ee/sat_ts_fusion/fusion/sdm_wall_to_wall.py --ee_project gonzalezivan --species spA --model_id modelA --target_year 2025 --run_mode full --max_concurrent 3 --gee_assets projects/gonzalezivan/assets/demo --range_asset projects/gonzalezivan/assets/demo/er_points_box
    ## 
    ##   Check the progress of the tasks in: 
    ##     https://code.earthengine.google.com/#
    ## 
    ##  
    ## Loading classifier from projects/gonzalezivan/assets/demo/modelA_RF_classifier_strings... 
    ## Loaded 300 trees, mode=PROBABILITY 
    ## Loading features from projects/gonzalezivan/assets/demo/modelA_selected_features... 
    ## Features (13): ['NDVI_amp_5km', 'NDVI_p75_10km', 'NDVI_amp_1km', 'lcluc_terra_ht_5km', 'EVI_p50_10km', 'lcluc_wet_short_5km', 'slope_5km', 'lcluc_wet_ht_10km', 'mtpi_250m', 'NDVI_p75_1km', 'EVI_amp_5km', 'lcluc_wet_short_pct_1km', 'bio05_250m'] 
    ## Fill values loaded from features asset 
    ## ============================================================ 
    ## SDM WALL-TO-WALL PREDICTION 
    ## Species: spA | Model ID: modelA | Year: 2025 
    ## Source: modis | Scale: 250 m | Tiles: 2 deg | Mode: full 
    ## Metrics:  computed in memory from modis 
    ## Gap-fill: prior years [2024, 2023] (--gap_years 2 from training) 
    ## Output:   projects/gonzalezivan/assets/demo/modelA_prediction_2025 
    ## ============================================================ 
    ## Loading range from projects/gonzalezivan/assets/demo/er_points_box... 
    ## Built 1 tiles (2 deg) over range 
    ## Cost estimate (all tiles; tiles already done are skipped) 
    ## --------------------------------------------------------- 
    ## Stage               EECU-h                 range     tasks   wall-clock 
    ## wall-to-wall           0.1               0.0-0.1         1       12 min 
    ## TOTAL                  0.1               0.0-0.1         1       12 min 
    ## Share of monthly batch quota: community 0.0%, contributor 0.0%, partner 0.0% 
    ##   note (wall-to-wall): coastal/partial tiles cost less than full land tiles 
    ##   Exists:  projects/gonzalezivan/assets/demo/modelA_prediction_2025 
    ##  
    ## Building prediction tasks (max_concurrent=3)... 
    ##   Skipping (exists): tile_p022_-20 
    ##  
    ## Queued: 0 | Skipped: 1 
    ## 
    ##  //////   Paste in Google Earth Engine Code Editor  //////////////////// 
    ##  // Check if there is tiles and adapt the path
    ##     var image = ee.Image("projects/gonzalezivan/assets/demo/modelA_prediction_2025/modelA_suitability_2025_tile_p*");
    ##     var stats = image.reduceRegion({
    ##       reducer: ee.Reducer.percentile([1, 99]),
    ##       geometry: image.geometry(),
    ##       scale: 200,
    ##       maxPixels: 1e9,
    ##       bestEffort: true // Automatically scales up if the region is too large
    ##     });
    ## 
    ##     print(stats)
    ## 
    ##     var visParams = {
    ##       min: [stats.get("suitability_p2").getInfo()],
    ##       max: [stats.get("suitability_p99").getInfo()],
    ##       palette: ["00FFFF", "0000FF"]
    ##     }
    ##     Map.centerObject(image, 8);
    ##     Map.addLayer(image, visParams, "1-99% Percentile Stretch");
    ##   }
    ## 
    ##  ////// End   //////////////////////////////////////// 
    ##  ==== CoLa END    ========================================

### 8. Download to Google Drive

Predict wall-to-wall on a specific year, using the trained model. The
model object contains information about the imagery (covariates, bands)
source.

``` r
(ee_folder <- paste0(gee_folder, '/', model_name, '_prediction_', target_year))
```

    ## [1] "projects/gonzalezivan/assets/demo/modelA_prediction_2025"

``` r
cola::export_ee2gd_py(
  ee_project = project_name,
    ee_folder = ee_folder, # folder in EE with predictions
    gd_folder = 'cola2DemoExport',
    prefix = 'cola2',
    region = paste0(ee_point_layer, '_box'),
    scale = 250,
    crs = 'EPSG:4326')
```

    ## 
    ## 
    ##  ==== CoLa START  ======================================== 
    ## 
    ##    - CoLa2 Rasters export  - 
    ##     Looking GEE rasters in: projects/gonzalezivan/assets/demo/modelA_prediction_2025 
    ## 
    ##   CMD Raster export: 
    ## C:/Users/gonza/AppData/Local/r-miniconda/envs/cola/python.exe C:/Users/gonza/AppData/Local/R/win-library/4.5/cola/ee/cml_EEtoGD.py --ee_project gonzalezivan --ee_folder projects/gonzalezivan/assets/demo/modelA_prediction_2025 --gd_folder cola2DemoExport --prefix cola2 --scale 250 --crs EPSG:4326 --region projects/gonzalezivan/assets/demo/er_points_box
    ## 
    ##   Check the progress of the tasks in: 
    ##     https://code.earthengine.google.com/#
    ## 
    ## Task submited: projects/gonzalezivan/assets/demo/modelA_prediction_2025/modelA_suitability_2025_tile_p022_-20 
    ##  
    ##  
    ##   Finished. 1 layers export tasks submmited. 
    ##  
    ##  
    ##  ==== CoLa END    ========================================

    ## $log
    ## [1] "0"
    ## 
    ## $cmd
    ## [1] "C:/Users/gonza/AppData/Local/r-miniconda/envs/cola/python.exe C:/Users/gonza/AppData/Local/R/win-library/4.5/cola/ee/cml_EEtoGD.py --ee_project gonzalezivan --ee_folder projects/gonzalezivan/assets/demo/modelA_prediction_2025 --gd_folder cola2DemoExport --prefix cola2 --scale 250 --crs EPSG:4326 --region projects/gonzalezivan/assets/demo/er_points_box"

### 9. Plot raster

Plot the SDM raster layer downloaded from Google Earth Engine, and the
vector point layer obtained from Earth Ranger. If your Google Drive is
installed in your computer, the raster path should be
`{GDRIVE}:/{gd_folder}/{prefix}_{model_name}_suitability_{target_year}_tile_p*.tif`

``` r
# Load the raster downloaded from Google Drive
sdm <- rast('G:/My Drive/cola2DemoExport/cola2modelA_suitability_2025_tile_p022_-20.tif')
pts <- vect(erPointsLatLon)
plot(sdm)
plot(pts, add = TRUE)
```

![](CoLa2+EarthRanger_files/figure-gfm/sdmplot-1.png)<!-- -->
