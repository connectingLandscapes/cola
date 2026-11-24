Installing CoLa2
================
<Ivan.Gonzalez@nau.edu>, <Patrick.Jantz@nau.edu>
2026-11-22

## CoLa2 installation

This process requires to install R, Python and Google Earth Engine (GEE)
dependencies. The order is the following:

- 1.  Install R Package
- 2.  Install Python miniconda, conda environments
- 3.  Install R GUI (optional)
- 4.  Customize local path

More documentation can be found here:

- [Detailed
  installation](https://github.com/connectingLandscapes/cola/blob/main/inst/docs/md_cola_install.md)

- [Installation Known
  issues](https://github.com/connectingLandscapes/cola/blob/main/inst/docs/md_known_issues.md)

- [Tutorial
  slides](https://docs.google.com/presentation/d/1d2TgZGqDut8_HRP-xZnRnmA3W0OzP3-U/edit#slide=id.p1)

- [Youtube
  video](https://youtube.com/playlist?list=PLX78lvJRKOGW0-31es_Xoh40GANeK7n14&si=H57Pl-u1cF8Qwrmm)

### 0. Install `devtools`

Download the package from Github meanwhile is published in CRAN. We need
`devtools` package for this.

``` r
# Restart R session in Rstudio
.rs.restartR()

# Install devtools if not installed
if(!require(devtools)){
  install.packages('devtools')
}

library(devtools)
```

### 1. Install cola R package

Some computers have permissions that might block the installation. Here
some options.

``` r
# Option 1. Directly from Github
devtools::install_github('connectingLandscapes/cola', dependencies = NA, upgrade = 'never')
```

If this option failed, as is documented in the known issues, download
the repo zip code from
<https://github.com/connectingLandscapes/cola/archive/refs/heads/main.zip>
or going to <https://github.com/connectingLandscapes/cola> \>\> click on
the green “Code” button \>\> click “Download ZIP”

Once the zip file is downloaded, find the folder where it was saved.

``` r
# Option 2. From a zip file
install.packages("C:/temp/cola-main.zip", repos = NULL, type = "win.binary") 
```

or

``` r
# Option 3. From a zip file, different function
devtools::install_local('C:/temp/cola-main.zip')
```

Next option requires to unzip the file and locate the resulting folder

``` r
# Option 4. From unziped folder
devtools::install_local('C:/temp/cola-main')
```

If the previous options doesn’t work, you can clone the Git folder
locally

``` r
# Option 5. From a local git repository
devtools::install('N:/My Drive/git/cola', dependencies = NA, upgrade = 'never')
```

### 2. Install Python miniconda, conda environments

Set up Python variables. This process can take about 20mins the first
time, and requires a couple of GBs free in your machine. The
installation process goes over 5 steps. If any of them fail, please run
the function again. More details about possible issues can be found
[here](https://github.com/connectingLandscapes/cola/blob/main/inst/docs/md_known_issues.md)

``` r
cola::setup_cola(
  COLA_DATA_PATH = 'C:/cola/sessions', # Folder to save all your sessions
  COLA_NCORES = 8, # Cores to use
  ask = TRUE, # Ask if download and install reticulate and miniconda 
  dss = FALSE, # Install DSS  front end libraries. Let's do it next
  cola2 = TRUE, # Install CoLa2
  earthranger = TRUE # Install Earth Ranger
)
```

The final message should looks like:

        === Ready to connect landscapes! CoLa installed succesfully ===

### 3. Install R GUI (optional)

Install the libraries required for the DSS GUI. This task will take
several minutes depending on how many libraries you have installed
already.

``` r
cola::setup_cola_dss( )
```

The final message should looks like:

       === All libraries required for COLA's DSS installed === 

### 4. Customize local path – optional

There’s some parameters its possible to customize. You can edit the
~.Renviron file by running this line:

``` r
# File to edit
file.path(Sys.getenv('HOME'), '.Renviron')

# Open the file
file.edit(file.path(Sys.getenv('HOME'), '.Renviron'))
```

The parameters file should look with the same structure (no same values)
as:

    COLA_PYTHON_PATH="C:/Users/MYUSER/AppData/Local/r-miniconda/envs/cola/python.exe"
    COLA_SCRIPTS_PATH="C:/Users/MYUSER/AppData/Local/R/win-library/4.5/cola/python"
    COLA_DATA_PATH="C:/cola/sessions"
    COLA_NCORES=4
    COLA_RAMGB=6
    COLA_DSS_UPL_MB=250
    COLA_VIZ_THRES_PIX=1000000
    COLA_VIZ_RES_NCOL=1000
    COLA_VIZ_RES_NROW=1000
    COLA_SERVER=0
    COLA_EE=1
    COLA_ER=1
    ER_PYTHON_PATH="C:/Users/MYUSER/AppData/Local/r-miniconda/envs/earthranger/python.exe"

The configuration file point to back-, and front-end specific
parameters. You can customize several of them, other should be keep as
the `setup_cola( )` function defines them:

Back end (don’t modify):

- `COLA_PYTHON_PATH`. Don’t modify it. The `cola` Python executable file
  path.

- `COLA_SCRIPTS_PATH`. Don’t modify it. The `cola` Python scripts folder
  path.

- `COLA_EE`. Don’t modify it. Is Google Earth Engine Python library
  installed in `cola` python environment?

- `COLA_ER`. Don’t modify it. Is Earth Ranger Python library installed
  in `cola` python environment?

- `ER_PYTHON_PATH`. Don’t modify it. The `earthranger` Python executable
  file path.

- `COLA_NCORES`. Assign it. Number of cores your computer can use for
  back-end processing.

- `COLA_RAMGB`. Assign it. Amount of RAM GB your computer can use for
  back-end processing.

Front end (you can modify):

- `COLA_DATA_PATH`. Assign it. Define the folder path where your DSS GUI
  sessions will create the results.

- `COLA_DSS_UPL_MB`. Assign it. Limit size in MB of layer to upload in
  the DSS GUI.

- `COLA_VIZ_THRES_PIX`. Assign it. Threshold of pixels in the raster,
  before resampling it and display it on the maps

- `COLA_VIZ_RES_NCOL`. Assign it. If raster resampled, how many cols?

- `COLA_VIZ_RES_NROW`. Assign it. If raster resampled, how many rows?

`COLA_VIZ_THRES_PIX`, `COLA_VIZ_RES_NCOL`, `COLA_VIZ_RES_NROW` are
visualization parameters used only in the DSS GUI. The raster layers are
resampled into a lighter, smaller one, so they can be displayed in the
map without using much computing resources. The original layers are kept
available and used for all the analysis, the resampled ones are just
used for the visor. In the session folder the resampled layer will have
a `_resampled.tif` suffix.
