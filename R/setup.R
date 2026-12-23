#' @title Install  \emph{COLA}
#' @description Installs cola software. Includes `reticulate` R package, miniconda, cola conda environment and libraries,
#' and defines the ways R and python should interact
#' @param envName String. The environment name. 'cola' by default
#' @param libs2Install String. The name of python libraries
#' @param nSteps Integer, The number of steps for printing log in console
#' @param force Logical. Force miniconda installation? Passed to `reticulate::install_miniconda()`
#' @param yml Logical. Use YML file to build the conda environment? Default FALSE
#' @param ask Logical. Ask before installing reticulate, miniconda, and cola conda environment?. Default TRUE. If FALSE, will proceed without asking
#' @param dss Logical. Install cola DSS as well? Default TRUE
#' @param pyVer String. Python version to install
#' @param spyder Logical. Install spyder-kernel? Useful for running CoLa on Spyder
#' @param jupyter Logical. Install jupyter-notebooks? Useful for running CoLa on Jupyter
#' @param onlyIndividual Logical. Try installing libraries one by one? Default FALSE
#' @param zarr Logical. Are you planning to use zarr libary? Default TRUE
#' @param cola2 Logical. Installing CoLa2 python dependencies and enable DSS for it? Default is FALSE
#' @param updateCola Logical. Update CoLa to a latest python? Default is FALSE
#' @param oldestPyVer String. Oldest CoLa python version allowed. Used for conflicts. Default is 3.11.
#' @param earthranger Logical. Installing earthranger python dependencies and enable DSS for it? Default is FALSE
#' @param COLA_DATA_PATH String. Path were CoLa DSS results and session folders
#' @param COLA_NCORES Integer. Number of cores to use
#' @param COLA_RAMGB Integer. GB or RAM to use in the 'heavy' or Joblib functions. Setting a RAM will allow you to run big analysis
#' @param COLA_DSS_UPL_MB Integer. In MB, max size of input rasters in the CoLa DSS
#' @param COLA_VIZ_THRES_PIX Integer. Max number of pixels in your raster before resampling it in the CoLa DSS. Raster bellow this number of pixels are shown as they are in the geovisor
#' @param COLA_VIZ_RES_NCOL Integer. Number of columns to resample the raster to be displayed in the cola DSS.
#' @param COLA_VIZ_RES_NROW Integer. Number of rows  to resample the raster to be displayed in the cola DSS.
#' @importFrom methods is
#' @return NULL. Prints in console logs regarding different steps
#' @examples
#' if (FALSE){
#'     setup_cola( )
#'  }
#' @author Ivan Gonzalez <Ivan.Gonzalez@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export
setup_cola <- function( envName = 'cola', nSteps = 5, force = FALSE,

                        libs2Install =  c(
                          'geopandas', # 'osgeo',
                          'gdal', 'h5py', 'numexpr', 'rasterio',
                          'pytables', 'pandas',  'cython', 'numba' ,
                          'networkit==11.0', 'fiona', 'shapely',
                          'kdepy', 'scikit-image')
                        ,

                        onlyIndividual = FALSE,
                        ask = TRUE,
                        dss = TRUE, zarr = TRUE,
                        cola2 = FALSE, earthranger = FALSE,
                        yml = FALSE,
                        spyder = FALSE, jupyter = FALSE,
                        updateCola = FALSE,

                        pyVer = "3.12.11",
                        oldestPyVer = '3.11',
                        COLA_DATA_PATH=NULL,
                        COLA_NCORES = 4,
                        COLA_RAMGB = 6,
                        COLA_DSS_UPL_MB=250,
                        COLA_VIZ_THRES_PIX=1000000,
                        COLA_VIZ_RES_NCOL=1000,
                        COLA_VIZ_RES_NROW=1000
){
  # envName = 'cola'; nSteps = 5; force = FALSE; yml = FALSE; onlyIndividual = F; ask = FALSE; dss = TRUE; zarr = T; spyder = TRUE; cola2 = FALSE; oldestPyVer = '3.11'; pyVer = "3.12.11"; updateCola = FALSE

  if(zarr){
    libs2Install <- c('zarr', 'psutil', libs2Install)
  }

  if (cola2){
    libs2Install <- c('tabulate', 'statsmodels', 'geemap', 'earthengine-api', 'mrmr_selection'
                      , libs2Install)
  }

  if (jupyter){
    libs2Install <- c('jupyter', 'notebook' , libs2Install)
  }

  # if (earthranger){
  #   libs2Install <- c('ecoscope', libs2Install)
  # }


  if (spyder){ # for use in spyder IDE
    libs2Install <- c( libs2Install, 'spyder-kernels==3.0')
  }

  if ( !ask ){
    user_permission <- TRUE
  }

  ## Step 1. Install reticulate ----------------------------------------------
  cat(sep = '', '\n  +Step 1/',nSteps, ': Installing & checking `reticulate` & `processx` R packages\n')

  if (!requireNamespace("reticulate") | !requireNamespace("processx")){

    user_permission <- FALSE
    if (ask){
      user_permission <- utils::askYesNo("Install `reticulate` package?")
    }

    if (isTRUE(user_permission) | !ask) {
      cat(sep = '', '    Installing `reticulate`\n')
      utils::install.packages('reticulate')
    } else {
      message("You should run `install.packages(c('reticulate', 'processx')` before using this package")
      stop(" Error installing CoLa. Check the log")
    }

  } else {
    loadLib <- tryCatch({requireNamespace("reticulate", quietly = TRUE);
      requireNamespace("processx", quietly = TRUE)}, error = function(e) NULL)
    if( is.null(loadLib) ) {
      diagnose_cola()
    } else {
      cat(sep = '', '    `reticulate` package installed already!\n')
    }
  }


  requireNamespace("reticulate")

  ## Step 2. Install miniconda ----------------------------------------------

  cat (sep = '', '\n  +Step 2/', nSteps, ' Installing & checking miniconda\n')

  # (sys <- reticulate::import("sys", convert = TRUE))
  # (instMiniConda <- tryCatch(reticulate::install_miniconda(force = TRUE), error = function (e) e))
  # (updMiniConda <- tryCatch(reticulate::miniconda_update(path = reticulate::miniconda_path()), error = function (e) e))
  # miniconda_uninstall(reticulate::miniconda_path())
  (miniPath <- tryCatch(reticulate::miniconda_path(), error = function (e) NULL))
  (miniBase <- tryCatch(reticulate::conda_list(), error = function (e) NULL))


  # Fix miniconda / conda bat not found.
  # https://stackoverflow.com/questions/60974507/error-unable-to-find-conda-binary-is-anaconda-installed
  if ( !is.null(miniPath) && dir.exists(miniPath) && is.null(miniBase) ){
    # "C:/Users/Admin/AppData/Local/r-miniconda/" "C:/Users/Admin/miniconda3/condabin/conda.bat"
    (newCondaPath <- gsub('//', '/', gsub('\\', '/', fixed = TRUE, file.path(Sys.getenv('HOMEDRIVE'), Sys.getenv('HOMEPATH'), 'miniconda3/condabin/conda.bat'))))

    if( file.exists(newCondaPath) ){
      options(reticulate.conda_binary = newCondaPath)
      # options(reticulate.conda_binary = 'C:/Users/Admin/miniconda3/condabin/conda.bat')## Works
      (miniBase <- tryCatch(reticulate::conda_list(), error = function (e) NULL))
    }

    (newCondaPath2 <- file.path(miniPath, 'condabin/conda.bat'))
    if( file.exists(newCondaPath) & is.null(miniBase) ){
      options(reticulate.conda_binary = newCondaPath)
      (miniBase <- tryCatch(reticulate::conda_list(), error = function (e) NULL))
    }

    if( is.null(miniBase) ){
      message(
        paste0(
          "   Miniconda is likely to be installed but can't be found. Please try found 'conda' or 'conda.bat' files at:\n",
          '\t', newCondaPath2, '\n', '\t', newCondaPath , '\n',
          '   Use R the command `options(reticulate.conda_binary = "C:/path/to/conda.bat")`\n')
      )
      if(ask){
        user_permission <- utils::askYesNo("Reinstall miniconda? downloads 80MB and takes some minutes")
      }

      if(user_permission){
        cat ('  We are forcing miniconda reinstall ... ')
        reticulate::install_miniconda(force = TRUE)
      } else {
        cat ('  Try forcing miniconda reinstalling: \n\t\t reticulate::install_miniconda(force = TRUE) \n' )
      }
      stop(" Error installing CoLa. Check the log")
    }
  }


  ## reticulate::miniconda_path() migth return value even if was uninstalled: "C:/Users/Admin/AppData/Local/r-miniconda"
  if ( is.null(miniBase) ){

    #.onLoad(libname = 'reticulate', pkgname = envName)
    user_permission <- FALSE
    if(ask){
      user_permission <- utils::askYesNo("Install miniconda? downloads 80MB and takes some minutes")
    }

    if (isTRUE(user_permission) | !ask) {
      reticulate::install_miniconda()

      (miniPath <- tryCatch(reticulate::miniconda_path(), error = function (e) NULL))
      (miniBase <- tryCatch(reticulate::conda_list(), error = function (e) NULL))
      if ( is.null(miniBase) ){
        diagnose_cola()
      }
    } else {
      message("You should run `reticulate::install_miniconda()` before using this package")
      stop(" Error installing CoLa. Check the log")
    }
  } else {
    cat(sep = '', '    miniconda found at ', miniPath, '!\n')
  }


  ## Check if miniconda exists
  (miniPath <- tryCatch(reticulate::miniconda_path(), error = function (e) NULL))
  if ( is.null(miniPath) | !dir.exists(ifelse(is.null(miniPath), '', miniPath))  ){
    diagnose_cola()
  }

  # (pyConf <- reticulate::py_config())
  # py_discover_config() ##  Python version
  # (pyDiscover <- py_discover_config(use_environment = 'base'))

  # Step 3. Install your environment ----------------------------------------------
  cat (sep = '', '\n  +Step 3/', nSteps, ' Installing & checking conda environment (~2.4 GB) \n')

  ## List conda after instaling
  (condaLists <- tryCatch(reticulate::conda_list(), error = function (e) NULL))
  if (is.null(condaLists)){
    message(paste0('Is miniconda installed? Please run `reticulate::conda_list()` and be sure it returns a list of conda environments'))
    diagnose_cola()
    stop("Can't find miniconda :/ ")
  } else {
    if ( any('data.frame' %in% is(condaLists)) ){
      if( any(grep('Anaconda|anaconda', condaLists$python)) ){
        warning(' STOP: Conda manager is Anaconda, not miniconda.',
                ' Install miniconda by "reticulate::install_miniconda( force = TRUE)"')
      }
    }
  }

  ## Check version
  (pyBase <- tryCatch( condaLists$python[grep(x = condaLists[, 'name'], 'base')], error = function (e) NULL) )
  (pyBaseVersion <- tryCatch(system( paste0( pyBase, ' -V') , intern = TRUE), error = function(e) NULL))


  if( is.null(pyBaseVersion) ){
    message('We can`t check Python version for base conda environment.')
    ## List conda after instaling
    diagnose_cola()
    stop(" Error installing CoLa. Check the log")
  } else {

    ## Check base conda base version, update if older than 3.11
    cat( '    Using', pyBaseVersion, 'for `base` conda environment\n')
    (numPyVers <- as.numeric(substr(0, 4, x = gsub('Python|python| ', '', pyBaseVersion))))
    (numPyVers2 <- gsub('Python|python| ', '', pyBaseVersion))
    if ( zarr & numPyVers <= as.numeric(oldestPyVer) ){
      (colaDir <- dirname(condaLists$python[which(condaLists[, 'name'] == envName)])) # new fix, avoid name var
        warning(paste0('   The current ', pyBaseVersion, ' version need to be updated.\n',
                     '   For this, please run the following commands and try setup_cola() again:\n',
                     '\n\treticulate::conda_remove(envname = "cola") \n',
                     '\tfile.remove("', colaDir, '")\n',
                     '\treticulate::conda_update()\n',
                     '\tsetup_cola()\n'
      ))
      # reticulate::conda_remove(envname = "cola")
      #(tryCatch( file.remove( colaDir ), error = function (e) NULL) )
    }
  }

  # Base Python
  (numPyVers3  <- ifelse(!is.null(numPyVers), numPyVers, numPyVers2))

  ## Conda exists // check for cola
  if ( any('data.frame' %in% is(condaLists) ) ){

    ## Error: Env exists but empty -- prob broken uninstall
    if( envName %in% unlist(condaLists['name']) ){
      (pyCola <- tryCatch( condaLists$python[which(condaLists[, 'name'] == envName)],
        error = function (e) NULL)) # new fix, avoid name var
      if (!file.exists(pyCola)){
        message(paste0(' Uninstalling corrupt previous installation'))
        try(reticulate::conda_remove(envName))
        (condaLists <- tryCatch( reticulate::conda_list(), error = function (e) NULL))
      }
    }

    ## Env not existing
    if( !envName %in% unlist(condaLists["name"]) ){

      # (ymlFile <- 'N:/Mi unidad/git/cola/inst/python/python_conda_config.yml'); read.delim(ymlFile)
      (ymlFile <- system.file('python/python_conda_config.yml', package = "cola"))
      ymlTxt <- readLines(ymlFile)
      ymlTxt <- gsub('name: .+', paste0('name: ', envName), ymlTxt) # Change env name
      ymlTxt <- gsub('^prefix: .+', paste0('prefix: ', file.path(miniPath, 'envs', envName)), ymlTxt) # Change env path
      (newYmlFile <- paste0(tempfile(), 'newYml.yml'))  # read.delim(newYmlFile)
      writeLines(text = ymlTxt, con = newYmlFile)

      if (ask){
        user_permission <- utils::askYesNo(paste0("Install '", envName, "' conda environment? Migth take some minutes"))
      }


      if ( isTRUE( user_permission ) ) {
        cat( '    Installing `', envName, '` conda environment ... \n', sep = '')
        if( !onlyIndividual ){
          insCondLog <- install_conda_env(
            envName = envName, useYML = yml,
            packagess = libs2Install,
            ymlFile = newYmlFile, pv = pyVer)

        } else {
          insCondLog <- install_conda_env(
            envName = envName, useYML = yml,
            ymlFile = newYmlFile, pv = pyVer)
        }

        ## Error: folder exists but empty
        if ( any( grep('Could not solve for environment specs', insCondLog) ) & isTRUE(force)){
          envDir <- file.path(reticulate::miniconda_path(), 'envs', envName)
          if ( dir.exists(envDir) ){
            reticulate::conda_remove(envName)
            unlink( envDir, recursive = TRUE, force = TRUE )
            insCondLog <- install_conda_env(envName = envName, useYML = yml,
                                            ymlFile = newYmlFile,
                                            pv = numPyVers3)
          }
        }
        # + "C:/Users/gonza/AppData/Local/r-miniconda/condabin/conda.bat" "create" "--yes" "--name" "cola" "python=3.8" "--quiet" "-c" "conda-forge"
      } else {
        message(paste0('You need to run `reticulate::conda_create("', envName,'", python_version = "',
                       pyVer,'")` before using this package'))
        stop(" Error installing CoLa. Check the log")
      }

    } else {
      ## The env exists

      colaexe <- condaLists$python[unlist(condaLists['name']) %in% envName]
      cat (sep = '', '    `', envName, '` conda environment installed in ', cola::adaptFilePath(colaexe), '\n')
      # (pyCola <- tryCatch( subset(condaLists, name == envName)$python, error = function (e) NULL) )
      (pyCola <- tryCatch( condaLists$python[which(condaLists[, 'name'] == envName)],
                           error = function (e) NULL)) # new fix, avoid name var

      (pyColaVersion <- tryCatch(system( paste0( pyCola, ' -V') , intern = TRUE), error = function(e) NULL))
      (pyVer2 <- gsub('Python|python| ', '', pyColaVersion))

      ## Change to specifc cpla version 3.12.11
      if ( pyVer2 != pyVer ){
      #(pyVer2 <- as.numeric( gsub('Python|python|\\.', '', pyColaVersion)) )
      #if ( pyVer2 != as.numeric( gsub('\\.', '', pyVer) ) ){

        #(colaDir <- dirname(subset(condaLists, name == envName)$python))
        (colaDir <- tryCatch( dirname(condaLists$python[which(condaLists[, 'name'] == envName)]),
                             error = function (e) NULL)) # new fix, avoid name var
        warning(paste0('   We suggest you to a use the ', pyVer ,' Python version. \n',
                       '   To update your CoLa`s Python version, please run the following commands and try `setup_cola()` again:\n',
                       '\n\treticulate::conda_remove(envname = "cola") \n',
                       '\tfile.remove("', colaDir, '")\n',
                       '\treticulate::conda_update()\n',
                       '\tsetup_cola(pyVer = "', pyVer , '")\n'
        ))

        ## Update and change to "3.12.11"
        if( updateCola) {
          if (ask){
            user_permission <- utils::askYesNo(
              paste0("Uninstall and update '", envName, "' conda environment? We prefer to have the ", pyVer, " version",
                     " but you have ", pyColaVersion, ". It migth take some minutes. 'Yes' for proceed if your version is older, ",
                     "'No' to keep the the existing one, and 'Cancel' to quit the installation"))
          }

          if ( isTRUE(user_permission) ) {
            cat (sep = '', '    Updating your Cola version to ', pyVer , ' ... please wait\n')
            reticulate::conda_remove(envname = envName)
            unlink(dirname(pyCola), recursive = TRUE)
            setup_cola(envName = envName,
                       nSteps = nSteps, force = force,
                       yml = yml, onlyIndividual = onlyIndividual, ask = ask,
                       dss = dss, zarr = zarr, pyVer = pyVer ,
                       libs2Install = libs2Install)
          }
        }
      }
    }
  }

  ## List conda after instaling
  (condaLists <- tryCatch(reticulate::conda_list(), error = function (e) NULL))

  ## Confirm env name
  # (pyCola <- tryCatch( subset(condaLists, name == envName)$python, error = function (e) NULL) )
  # envName <- 'cola'
  (pyCola <- tryCatch( condaLists$python[which(condaLists[, 'name'] ==  envName)],
                       error = function (e) NULL)) # new fix, avoid name var
  if ( is.null(pyCola) | length(pyCola) == 0 ){
    message(paste0('You should run `reticulate::conda_create("', envName ,'")` before using this package'))
    stop(" Error installing CoLa. Check the log")
  } else {
    if( is.character(pyCola) & file.exists(pyCola) ){
      cat (sep = '', '    `', envName, '` conda environment named correctly!\n')
    } else {

      ## Error -- cola/python.exe saved on paths but doesn't exists
      if (!file.exists(pyCola)){
        if (!file.exists(pyCola)){
          message(paste0(' Uninstalling corrupt previous installation'))
          tryCatch(reticulate::conda_remove(envName))
          insCondLog <- install_conda_env(envName = envName, useYML = yml, ymlFile = newYmlFile)
        }
      }

      ## Error -- no name of conda under "conda info --envs"
      (possiblePy <- grep(paste0(envName, '/python'), condaLists$python, value = TRUE))
      if( any(length(possiblePy)) ) {
        (minibat <- file.path(reticulate::miniconda_path(), 'condabin/conda.bat'))
        if( file.exists(minibat) & !(envName %in% unlist(condaLists['name'])) ){
          cat (sep = '', '    `', envName ,'` was found but in a different path: ', minibat, '\n')

          ## Syntax example from reticulate:
          # + "C:/Users/gonza/AppData/Local/r-miniconda/condabin/conda.bat" "install" "--yes" "--name" "cola" "-c" "conda-forge" "pytables"
          ## Actual conda cmd solution
          # conda config --append envs_dirs C:\Users\Admin\AppData\Local\r-miniconda\envs ## add unamed envs
          # system('"C:/Users/Ivan.Gonzalez/AppData/Local/r-miniconda/condabin/conda.bat" "info" "--envs"')
          cmd2add <- (paste0('"',minibat, '" "conda" "config" "--append" "envs_dirs" "', possiblePy, '"'))
          # cat(cmd2add)
          system(cmd2add)
          condaLists <- tryCatch(reticulate::conda_list(), error = function (e) NULL)

          ## Confirm env name
          # (pyCola <- tryCatch( subset(condaLists, name == envName)$python, error = function (e) NULL) )
          (pyCola <- tryCatch( condaLists$python[which(condaLists[, 'name'] == envName)],
                               error = function (e) NULL)) # new fix, avoid name var
          if (is.null(pyCola)){
            envPath2Add <- dirname(dirname(possiblePy))
            cat (sep = '', '    The `', envName ,'` was found but in a different path.\n',
                 '    Try to run in your miniconda shell:\n         conda config --append envs_dirs ', envPath2Add, ' \n')
          }
        }
      }
    }
  }

  (test_pyCola <- paste0( pyCola, ' -V'))
  (pyColaVersion <- tryCatch(system( test_pyCola , intern = TRUE), error = function(e) NULL))
  if( is.null(pyColaVersion)){
    message('We can`t check python version.')
    ## List conda after instaling
    diagnose_cola()
    stop(" Error installing CoLa. Check the log")
  } else {
    cat(sep = '', '    CoLa is using ', pyColaVersion, '\n')
  }


  ## Step4. Install packages ----------------------------------------------
  cat (sep = '', '\n  +Step 4/', nSteps, ' Installing & checking conda modules\n')

  # Install collectively
  if ( ! onlyIndividual ){

    # Try 3 times to install all the indivudal packages
    for(i in 1:3){

      ## list packages
      (avLibs <- reticulate::py_list_packages(envname = envName, python = pyCola)) # envName = 'cola'

      ## Install conda packages
      (lib2inst <- libs2Install[
        !((libs2Install %in% avLibs$package) |
            (gsub('==', '=', libs2Install) %in% avLibs$requirement))
      ])

      (lib2inst <-as.character( na.omit( sapply(lib2inst, function(x){
        # x = lib2inst[1]

        (lib2 <- gsub('==.+', '', x))
        (av2 <- grep(lib2, avLibs$package, value = FALSE))
        if (length(av2) != 0){ # found but
          (isinstalled <- ifelse( substr(avLibs$requirement[av2], 0,
                                         nchar(gsub('==', '=', x))) == gsub('==', '=', x),
                                 yes = NA, # installed
                                 no  = x)) # no installed
        } else {
          x
        }
      })) ) )

      if(length(lib2inst) != 0){
        logPkg <- tryCatch(
          reticulate::conda_install(
            envname = envName, # python_version = pyCola,
            channel = "conda-forge", packages = lib2inst),
          error = function (e) e)
      } else {
        break()
      }
    }
  }

  ## Try individually

  ## list packages
  avLibs <- reticulate::py_list_packages(envname = envName, python = pyCola) # envName = 'cola'

  ## Install conda packages
  (libs2inst <- libs2Install[
    !((libs2Install %in% avLibs$package) |
        (gsub('==', '=', libs2Install) %in% avLibs$requirement) )
  ])

  (libs2inst <-as.character( na.omit( sapply(libs2inst, function(x){
    # x = lib2inst[1]
    (lib2 <- gsub('==.+', '', x))
    (av2 <- grep(lib2, avLibs$package, value = FALSE))
    if (length(av2) != 0){ # found but
      (isinstalled <- ifelse( substr(avLibs$requirement[av2], 0,
                                     nchar(gsub('==', '=', x))) == gsub('==', '=', x),
                              yes = NA, # installed
                              no  = x)) # no installed
    } else {
      x
    }
  })) ) )


  if( length(libs2inst) != 0){

    cat (
      paste0('\n From the ',length(libs2Install), ' libraries, ', length(libs2inst),
             ' are not installed yet: ', paste0(libs2inst, collapse = ', ') )
    )

    for( l in 1:length(libs2inst)){ # l = 10
      (lib2inst <- libs2inst[l]) # lib2inst = 'networkit==11.0'
      (lib2 <- gsub('==.+', '', lib2inst))
      (lib3 <- sub('=', '', lib2inst))
      # Check if specific
      (versReq <- ifelse(grepl('==', lib2inst), TRUE, FALSE))
      versOK <- FALSE
      if(versReq){
        (instVer <- avLibs$requirement[avLibs$package %in% lib2]) # instVer <- avLibs$requirement[avLibs$package %in% 'xx']
        if(length(instVer) != 0){
          (versOK <- ifelse(instVer %in% lib3, TRUE, FALSE)) # instVer == lib3
        }
      }

      if( (! lib2 %in% avLibs$package ) | !versOK ){ #
        cat(paste0(' \n --- Installing `',  libs2inst[l], '` module\n'))
        cat(' + Try 1, conda_install and conda-forge(',lib2inst,') \n')

        logPkg <- tryCatch(
          reticulate::conda_install(
            envname = envName, # python_version = pyCola,
            channel = "conda-forge", packages = lib2inst),
          error = function (e) e)

        # reticulate::conda_install(envname = envName, channel = "conda-forge", packages = 'numexpr')
        # -- Installing `gdal` module + "C:/Users/gonza/AppData/Local/r-miniconda/condabin/conda.bat" "install" "--yes" "--name" "cola" "-c" "conda-forge" "gdal"

        logPkg2 <- NULL
        ## If there's a problem installing trought conda-forge, use PIP
        if( any(!is.null(logPkg)) ){
          cat(' + Try 2, py_install and conda-forge(',lib2inst,') \n')
          # print(lib2inst)

          logPkg2 <- tryCatch(
            reticulate::py_install( envname = envName,
                                    channel = "conda-forge",
                                    packages = lib2inst),
            error = function (e) e)
        }

        if( any(!is.null(logPkg2)) ){
          cat(' + Try 3, py_install and PIP (',lib2inst,') \n')
          # print(lib2inst)
          logPkg3 <- tryCatch(
            reticulate::py_install( envname = envName,
                                    pip  = TRUE,
                                    packages = lib2inst),
            error = function (e) e)
        }

        # if( any(!is.null(logPkg2)) ){
        #   cat(' +  (',lib2inst,') \n')
        # }

        avLibs <- reticulate::py_list_packages(envname = envName, python = pyCola) # envName = 'cola'

      }
    }
  }

  avLibs <- reticulate::py_list_packages(envname = envName, python = pyCola) # envName = 'cola'

  ## Installed
  insLibs <- libs2Install[libs2Install %in% avLibs$package]

  ## No installed
  (noInsLibs <- libs2Install[ ! ((libs2Install %in% avLibs$package) | (!libs2Install %in% avLibs$requirement))])
  # noInsLibs <- c('a', 'f')
  (noInsLibs <- na.omit(unlist(sapply(noInsLibs, function(x){
    # x = lib2inst[1]
    (lib2 <- gsub('==.+', '', x))
    (av2 <- grep(lib2, avLibs$package, value = FALSE))
    if (length(av2) != 0){ # found but
      (isinstalled <- ifelse( substr(avLibs$requirement[av2], 0,
                                     nchar(gsub('==', '=', x))) == gsub('==', '=', x),
                              yes = NA, # installed
                              no  = x)) # no installed
    } else {
      x
    }
  }))))

  if( length(noInsLibs) > 0 ){
    cat (sep = '', '  `', envName, '` conda environment installed!\n')
    warning(paste(sep = '', "   Some python libraries aren't installed. Try `reticulate::conda_install(envname = '", envName,
                  "', channel = 'conda-forge', packages = c('",
                  paste0(noInsLibs, collapse= "', '"), "')`"))
    diagnose_cola()

  } else {
    cat (sep = '', '    All required conda modules installed!\n')
  }


  ## Add zarr as library
  if (zarr & !('zarr' %in% avLibs$package ) ){
    cat (sep = '', '    Adding zarr conda module \n')
    logPkg <- tryCatch(
      reticulate::conda_install(
        envname = envName, # python_version = pyCola,
        channel = "conda-forge", packages = c('zarr', 'psutil')),
        error = function (e) e)
    print(logPkg)
  }


  ## Step5. Set paths ----------------------------------------------
  cat (sep = '', '\n  +Step 5/', nSteps, ' Setting up local variables\n')
  # reticulate::py_available()

  ## Connecting lib paths
  (welcomepy <- system.file("python/welcome.py", package = "cola"))
  (cola_scripts_path <- dirname(welcomepy))

  #(welcomepy <- file.path('N:/My Drive/git/cola/inst/python/welcome.py'))
  # read.delim(welcomepy)
  if (any(grep(' ', welcomepy))){
    welcomepy <- paste0('"', welcomepy, '"')
  }

  #tryA <- tryCatch(reticulate::py_exe(system.file("python/welcome.py", package = "cola")), error = function (e) e)
  (cmd2test <- paste0( #'cd ', cola_scripts_path, '; ',
    cola::quotepath(pyCola), ' ', cola::quotepath(welcomepy))); #cat(tryBcmd)
  (cmdans <- tryCatch( system( cmd2test , intern = TRUE ), error = function (e) e$message)) ## error is character
  # (system2(command =  cmd2test, receive.console.signals = TRUE ,  ))


  ## Try to solve issues
  # C:\Users\Admin\AppData\Local\r-miniconda\envs\cola\Lib\site-packages\osgeo\_gdal.py

  if ( any(grep('failed|ImportError: DLL load failed while importing', cmdans)) ){

    # https://stackoverflow.com/questions/47246350/conda-activate-not-working
    # (instGd <- tryCatch(conda_install(envname = envName, packages = c('gdal', 'libgdal')),
    #                     error = function (e) e))
    # conda run -n envname python -c "print('Hello!')"

    # system(
    #   paste0('conda run --cwd ',
    #          cola_scripts_path,
    #          ' -n cola python -c "import osgeo; import rasterio;import os;import cola_functions as cf;print(os.getcwd()); print(1)"') )
    #

    # https://stackoverflow.com/questions/72142036/best-way-to-activate-my-conda-environment-for-a-python-script-on-a-windows-pc
    # conda run -n my_env python your_script.py
    # conda run -p /path/to/my_env python your_script.py


    (cmdans <- tryCatch(
      system(  paste0('conda run -n ', envName,' python ', welcomepy),
               intern = TRUE ), error = function (e) e$message)) # error us simpleError

    pyCola <- paste0('conda run --cwd ', cola_scripts_path, ' -n ', envName,' python ')

    if ( any(grep("'conda' not found", cmdans)) ){

      (pyCola <- paste0(reticulate::conda_binary(), ' run --cwd ', cola_scripts_path, ' -n ', envName,' python '))

      (cmdans <- tryCatch(
        system(  paste0(pyCola, ' ', welcomepy),
                 intern = TRUE ), error = function (e) e))

    }


    #   (cmd2testA <- paste0( 'conda run -n  '));
    #   (cmdansA <- tryCatch( system( cmd2testA , intern = TRUE ), error = function (e) e))
    #
    #
    #   (cmd2testA <- paste0( 'conda config --set auto_activate_base true'));
    #   (cmdansA <- tryCatch( system( cmd2testA , intern = TRUE ), error = function (e) e))
    #
    #   (cmd2testB <- paste0( 'activate ', envName));
    #   (cmdansB <- tryCatch( system( cmd2testB , intern = TRUE ), error = function (e) e))
    #
    #   (cmd2test <- paste0( pyCola, ' ', welcomepy));
    #   (cmdans <- tryCatch( system( cmd2test , intern = TRUE ), error = function (e) e))
    #
    #   (cmd2test <- paste0( #'cd ', cola_scripts_path, '; ',
    #     pyCola, ' ', welcomepy)); #cat(tryBcmd)
    #   (cmdans <- tryCatch( system( cmd2test , intern = TRUE ), error = function (e) e))
    #   (cmd2test <- paste0( 'activate ', envName,' ; ', pyCola, ' ', welcomepy)); #cat(tryBcmd)
    #   cat (sep = '', "\n    Some errors found when running the scripts.\n\t",
    #        "    Adding the following paths to te ENVIROMENTAL PATH:\n"
    #   )
    #
    #   (current_paths <- sort(strsplit(Sys.getenv('PATH'), ';')[[1]]))
    #
    #   ## Path according to
    #   ( gdal_data_path0 <- file.path( dirname(pyCola), "Library/share/gdal") );
    #   # "C:/Users/Admin/AppData/Local/r-miniconda/envs/cola/Library/share/gdal"
    #
    #   if( dir.exists(gdal_data_path0) ){
    #     cat (sep = '', "\t + ", (gdal_data_path0), "\n")
    #     (cmd_add_gdal <- paste0("setx /m GDAL_DATA ",
    #                             gsub(fixed = T, "/", "\\", gsub("//", "/", gdal_data_path0))
    #     ))
    #     # cat(cmd_add_gdal)
    #     logA <- tryCatch(system(cmd_add_gdal, intern = TRUE), error = function(e) e)
    #     # PS C:\WINDOWS\system32> setx /m GDAL_DATA C:\Users\Admin\AppData\Local\r-miniconda\envs\cola\Library\share\gdal
    #     # CORRECTO: se guardo el valor especificado.
    #   }
    #
    #   ## Paths with dll files
    #   (gdal_data_paths <- list.files(path = dirname(pyCola), recursive = TRUE, pattern = 'gdal.+dll$', full.names = TRUE))
    #   # C:/Users/Admin/AppData/Local/r-miniconda/envs/cola/Library/bin/gdal.dll
    #   for(ii in  1:length(gdal_data_path)){ # ii = 1
    #     gdal_data_path <- gdal_data_paths[ii]
    #     cat (sep = '', "\t + ", dirname(gdal_data_path), "\n")
    #     (cmd_add_gdal <- paste0("setx /m GDAL_DATA ",
    #                             (gsub(fixed = T, "/", "\\", gsub("//", "/", dirname(gdal_data_path)) ))
    #     ) )
    #     # setx /m GDAL_DATA C:\Users\Admin\AppData\Local\r-miniconda\envs\cola\Library\bin
    #     # CORRECTO: se guardo el valor especificado.
    #   }
    #
    # cat (sep = '', "\n    If any error detected, try to run in the command line (or power shell) as admin the instruction: \n",
    #      "\tsetx /m GDAL_DATA C:\\path\\mentioned\\before  -- Use only one BACKSLASH for paths separators\n")

  }

  if (zarr ){
    (cmdans2 <- tryCatch( system(
      gsub(pattern = 'welcome.py', replacement = 'welcome_zar.py', cmd2test) ,
      intern = TRUE ), error = function (e) e$message)) ## error is character
    cat('    Checking zarr functioning: ', cmdans2, '\n')
  }


  # Success
  if ( any(grep('WELCOME ', cmdans)) ){
    #libP <- .libPaths()
    #cola_scripts_path <- file.path(libP, 'cola/python')

    timeMark <- gsub('[[:punct:]]| ', '',
                     format(as.POSIXct(Sys.time(), tz="CET"),
                            tz="America/Bogota",usetz=TRUE))

    pyScript <- system.file("python/s2res.py", package = "cola")
    if ( any(grep(' ', pyScript)) ){
      pyScript <- paste0('"', pyScript, '"')
    }

    outTest <- paste0(tempfile(), timeMark, '.tif')
    # pyCola <- paste0('conda run --cwd ', cola_scripts_path, ' -n ', envName,' python ')

    # Create test
    (test_suit2res <- paste0(
      cola::quotepath(pyCola), ' ', # Python
      cola::quotepath(pyScript), ' ', # script
      cola::quotepath(system.file("sampledata/sampleTif.tif", package = "cola")), ' ', #in [1]
      cola::quotepath(outTest), #out
      ' 0 1 100', # min max scale-max
      ' 1 -9999 None')) # shape nodata proj
    # cat(test_suit2res)

    ## Run tests
    intCMD <- tryCatch(system(test_suit2res, intern = TRUE), error = function(e) e$message)


    ## Define local paths if test
    if ( dir.exists(cola_scripts_path) & file.exists(outTest) ){
      ## Success in testing the system


      ## Setting cola python as environmental variable
      # Sys.setenv("COLA_PYTHON_PATH" = pyCola)
      # Sys.setenv("COLA_SCRIPTS_PATH" = cola_scripts_path)
      # options("COLA_PYTHON_PATH" = pyCola)
      # options("COLA_SCRIPTS_PATH" = cola_scripts_path)

      ## Saving paths in .Renviron
      (home <- Sys.getenv("HOME"))
      renv <- file.path(home, ".Renviron")

      # Renv doesn't exists
      if ( !file.exists(renv) ) {
        file.create(renv)
        Renviron <- origRenviron <- c("")
        # file.edit( renv )
      } else {
      # Renvexists
        origRenviron <- readLines(renv)
        Renviron <- origRenviron
      }

      posA <- grep('COLA_PYTHON_PATH', Renviron)
      (posA <- ifelse(length(posA) == 0, length(Renviron) + 1, posA))
      Renviron[posA] <- paste0('COLA_PYTHON_PATH="', adaptFilePath(pyCola), '"')

      posB <- grep('COLA_SCRIPTS_PATH', Renviron)
      (posB <- ifelse(length(posB) == 0, length(Renviron) + 1, posB))
      Renviron[posB] <- paste0('COLA_SCRIPTS_PATH="', cola_scripts_path, '"')

      pos <- grep('COLA_DATA_PATH', Renviron)
      pos <- ifelse(length(pos) == 0, length(Renviron) + 1, pos)
      #if (length(pos) == 0){Renviron[length(Renviron) + 1] <- paste0('COLA_DATA_PATH=', COLA_DATA_PATH)}
      Renviron[pos] <- paste0('COLA_DATA_PATH="', COLA_DATA_PATH, '"')

      pos <- grep('COLA_NCORES', Renviron)
      (pos <- ifelse(length(pos) == 0, length(Renviron) + 1, pos))
      #if (length(pos) == 0){Renviron[length(Renviron) + 1] <- paste0('COLA_NCORES=',COLA_NCORES)}
      Renviron[pos] <- paste0('COLA_NCORES=',COLA_NCORES)

      pos <- grep('COLA_RAMGB', Renviron)
      (pos <- ifelse(length(pos) == 0, length(Renviron) + 1, pos))
      #if (length(pos) == 0){Renviron[length(Renviron) + 1] <- paste0('COLA_RAMGB=',COLA_RAMGB)}
      Renviron[pos] <- paste0('COLA_RAMGB=',COLA_RAMGB)

      pos <- grep('COLA_DSS_UPL_MB', Renviron)
      (pos <- ifelse(length(pos) == 0, length(Renviron) + 1, pos))
      #if (length(pos) == 0){Renviron[length(Renviron) + 1] <- paste0('COLA_DSS_UPL_MB=',COLA_DSS_UPL_MB)}
      Renviron[pos] <- paste0('COLA_DSS_UPL_MB=',COLA_DSS_UPL_MB)

      pos <- grep('COLA_VIZ_THRES_PIX', Renviron)
      (pos <- ifelse(length(pos) == 0, length(Renviron) + 1, pos))
      # if (length(pos) == 0){Renviron[length(Renviron) + 1] <-
      #   paste0('COLA_VIZ_THRES_PIX=',format(as.numeric(COLA_VIZ_THRES_PIX), scientific = FALSE))}
      Renviron[pos] <- paste0('COLA_VIZ_THRES_PIX=',format(as.numeric(COLA_VIZ_THRES_PIX), scientific = FALSE))

      pos <- grep('COLA_VIZ_RES_NCOL', Renviron)
      (pos <- ifelse(length(pos) == 0, length(Renviron) + 1, pos))
      # if (length(pos) == 0){Renviron[length(Renviron) + 1] <-
      #   paste0('COLA_VIZ_RES_NCOL=', format(as.numeric(COLA_VIZ_RES_NCOL), scientific = FALSE))}
      Renviron[pos] <- paste0('COLA_VIZ_RES_NCOL=', format(as.numeric(COLA_VIZ_RES_NCOL), scientific = FALSE))

      pos <- grep('COLA_VIZ_RES_NROW', Renviron)
      (pos <- ifelse(length(pos) == 0, length(Renviron) + 1, pos))
      # if (length(pos) == 0){Renviron[length(Renviron) + 1] <-
      #   paste0('COLA_VIZ_RES_NROW=', format(as.numeric(COLA_VIZ_RES_NROW), scientific = FALSE))}
      Renviron[pos] <- paste0('COLA_VIZ_RES_NROW=', format(as.numeric(COLA_VIZ_RES_NROW), scientific = FALSE))

      pos <- grep('COLA_SERVER', Renviron)
      (pos <- ifelse(length(pos) == 0, length(Renviron) + 1, pos))
      #if (length(pos) == 0){Renviron[length(Renviron) + 1] <- paste0('COLA_SERVER=', 0)}
      Renviron[pos] <- paste0('COLA_SERVER=', 0)


      if(cola2){
        pos <- grep('COLA_EE', Renviron)
        (pos <- ifelse(length(pos) == 0, length(Renviron) + 1, pos))
        Renviron[pos] <- paste0('COLA_EE=1')
      }

      ## Step6. Earth ranger ----------------------------------------------

      if(earthranger){
        cat (sep = '', '\n  + Extra step: Installing EarthRanger\n')
        cat (sep = '', '    This step will take some time ... please wait (~1.5GB) \n')

        lists_conda_er <- reticulate::conda_list()
        if( ! "earthranger" %in%  unlist(lists_conda_er['name'])){
          tryCatch(reticulate::conda_create("earthranger"), error = function (e ) e )
          lists_conda_er <- reticulate::conda_list()
        }

        # (py_er <- adaptFilePath(subset(lists_conda_er, name == "earthranger")$python))
        (py_er <- adaptFilePath(lists_conda_er$python[grep(x = lists_conda_er[, 'name'], '^earthranger$')]))
        (avLibsER <- reticulate::py_list_packages(envname = 'earthranger', python = py_er)) # envName = 'cola'

        (erLibs <- c('ecoscope', 'geopandas', 'rasterio', 'scipy', 'numpy', 'pyogrio')) # 'pyogrio'
        (erLibs2inst <- erLibs[!erLibs %in% avLibsER$package])
        if (  length( erLibs2inst ) != 0 ) {
          tryCatch(reticulate::conda_install("earthranger", packages = erLibs2inst, pip  = TRUE, error = function (e ) e ))
        }
        # if ( ! 'scipy' %in% avLibsER$package ){
        #   tryCatch(conda_install("er", packages = c('geopandas', 'rasterio', 'fiona', 'scipy')), error = function (e ) e )
        # }
        # if ( ! 'pyogrio' %in% avLibsER$package ){
        #   tryCatch(conda_install("er", packages = c('pyogrio'), pip  = TRUE), error = function (e ) e )
        # }

        if ( spyder &  !( 'spyder-kernels' %in% avLibsER$package) ){
          spyLog <- tryCatch(reticulate::conda_install("earthranger", packages = c('spyder-kernels==3.1'), pip  = TRUE), error = function (e ) e )
        }
        # conda_create( envname = 'earthranger', pip  = TRUE, packages = c('ecoscope', 'geopandas', 'rasterio', 'scipy', 'numpy'))
        # conda_install( envname = 'er2', pip  = TRUE, packages = c('ecoscope', 'geopandas', 'rasterio', 'scipy', 'numpy'))

        pos <- grep('^COLA_ER$', Renviron)
        (pos <- ifelse(length(pos) == 0, length(Renviron) + 1, pos))
        Renviron[pos] <- paste0('COLA_ER=', 1)

        posA <- grep('^ER_PYTHON_PATH$', Renviron)
        (posA <- ifelse(length(posA) == 0, length(Renviron) + 1, posA))
        Renviron[posA] <- paste0('ER_PYTHON_PATH="', py_er, '"')

      }

      ## Message to print if
      msg <- paste0("   Add these lines to ", cola::adaptFilePath(renv), ":\n\n", paste(Renviron, collapse = "\n"))

      ## If not interactive, just print
      if ( !interactive() ) {
        message(msg); return(invisible(FALSE))
      } else {
        if (!isTRUE(utils::askYesNo(paste0("Write COLA settings to ", cola::adaptFilePath(renv), "?")))) {
          message(msg); return(invisible(FALSE))
        } else {
          # Backup + write, only after explicit consent...

          if ( file.exists(renv) ) {
            # Backup original .Renviron before doing anything else here.
            file.copy(renv, file.path(home, ".Renviron_backup"), overwrite = TRUE)
          }

          writeLines(text = Renviron, con = renv)
        }
      }

      #gcp <- pyCola
      #options('COLA_PYTHON_PATH')

      ## Checking gdal_calc.py

      # Sys.getenv(c("COLA_PYTHON_PATH", "COLA_SCRIPTS_PATH"))
      # Sys.setenv(DYLD_FALLBACK_LIBRARY_PATH = new)
      # on.exit(Sys.setenv(DYLD_FALLBACK_LIBRARY_PATH = old), add = TRUE)
      message ('\n   === Ready to connect landscapes! CoLa installed succesfully ===\n')

      if(dss){
        cat (sep = '', '\n  + Extra step   Installing DSS GUI\n\n')
        cola::setup_cola_dss()
      }

      cat (sep = '', '\n',
           '    Customize your local parameteres by editing the file:\n\t',
           cola::adaptFilePath(file.path(Sys.getenv("HOME"), ".Renviron")), # # '\n\n',
           '\n\n    Open it on R/Rstudio with the command:\n',
           '\tfile.edit(file.path(Sys.getenv("HOME"), ".Renviron"))\n\n',
           '    ****  Please restart R to update the new settings  ****\n'
      )

      cat (sep = '', '\n',
           '    You can run .rs.restartR() or rstudioapi::restartSession() for this.\n')


      # if (Sys.getenv("RSTUDIO") == "1"){
      #   cat (sep = '', '\n',
      #        '    You can run .rs.restartR() or rstudioapi::restartSession() for this\n')
      #
      #   # if (requireNamespace("rstudioapi", quietly = TRUE) &&
      #   #     rstudioapi::isAvailable()) {
      #   #   rstudioapi::restartSession()
      #   # }
      # }
      #
      # if (Sys.getenv("RSTUDIO") == "1" & !ask){
      #   cat (sep = '', '\n',
      #        '    Restarting ... running .rs.restartR() or rstudioapi::restartSession() \n')
      #   if (requireNamespace("rstudioapi", quietly = TRUE) &&
      #       rstudioapi::isAvailable()) {
      #     rstudioapi::restartSession()
      #   }
      # }

    } else {
      Sys.unsetenv("COLA_SCRIPTS_PATH")
      Sys.unsetenv("COLA_PYTHON_PATH")
      cat (sep = '', "    -- Final test didn't run. System vars COLA_SCRIPTS_PATH and COLA_PYTHON_PATH removed.\n\t", intCMD)
      diagnose_cola()
      stop(' Error found. Check detailed log')
    }
  }  else {
    cat (sep = '\n', "    Error: Can't load conda modules.\n\n\t Here the error: \n\t", cmdans)
    diagnose_cola()
    stop(" Error installing CoLa. Check the log")
  }
}

## C:/Users/gonza/AppData/Local/r-miniconda/condabin/conda.bat remove --yes --name cola --all
## cola::setup_cola(ask = FALSE, zarr = TRUE)
## reticulate::conda_remove('cola')

#' @title Diagnose  \emph{COLA} installation
#' @description Runs some test assessing the correct cola installation
#' @param envName String. The environment name. 'cola' by default
#' @param libs2Install String. Vector of the name of python libraries
#' @param cola2 Logical. Consider CoLa2? Default is FALSE
#' @param zarr Logical. Consider zarr python module? Default is TRUE
#' @import reticulate
#' @return NULL. Prints in console five (5) logs regarding different steps
#' @examples
#' if (FALSE){
#'   diagnose_cola( )
#' }
#' @author Ivan Gonzalez <Ivan.Gonzalez@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#'
#' @export

diagnose_cola <- function(envName = 'cola', cola2 = FALSE, zarr = TRUE,
                          libs2Install = c('gdal', 'h5py', # 'osgeo',
                                           'numexpr',
                                           'rasterio', 'pytables',
                                           'pandas',  'cython', 'numba' ,
                                           'networkit', 'fiona', 'shapely',
                                           'geopandas',
                                           'kdepy',
                                           'scikit-image')){


  if (cola2){
    libs2Install <- c('geemap', libs2Install)
  }

  if(zarr){
    libs2Install <- c('zarr', 'psutil', libs2Install)
  }

  cat(sep = '',
      ' \n\n\t ==== Diagnosing CoLa ==== \nWe will look for errors. Running `cola::setup_cola()` should help you to configure the package.\n',
      ' Please refer to https://github.com/connectingLandscapes/cola/blob/main/known-issues.md for more details.\nHere the diagnostic: (please wait a moment)\n')

  colaDir <- 'NOTFOUND'
  if ( !requireNamespace("reticulate") ){
    cat("  1. `reticulate` package is not installed. Try `install.packages('reticulate')` \n")

  } else{
    cat("  1. `reticulate` package installed. Evaluating next step \n")
    requireNamespace("reticulate")
    ## Reticulate available. Next check
    miniPath <- tryCatch(reticulate::miniconda_path(), error = function (e) NULL)
    (miniBase <- tryCatch(reticulate::conda_list(), error = function (e) NULL))

    if (is.null(miniPath) | is.null(miniBase)){
      cat("  2. `miniconda` software is not installed. Try `reticulate::install_miniconda()`\n")

    } else {
      cat("  2. `miniconda` software installed. Evaluating next step \n")
      ## Miniconda available. Next check
      avEnv <- tryCatch(reticulate::conda_list(), error = function (e) NULL)
      if (is.null(avEnv)){
        cat(sep = '', "  3. `", envName, "` conda environment not installed. Try `reticulate::conda_create('",
            envName, "')`\n")
      } else {
        if ( any('data.frame' %in% is(avEnv)) ){
          if( !envName %in% unlist(avEnv['name']) ){
            cat(sep = '', "  3. `", envName, "` conda environment not installed. Try in R: \n\t    `reticulate::conda_create('",
                envName, "')`\n\t or in conda CMD `conda env create -f ",
                system.file('python/python_conda_config.yml', package = "cola"),"`\n")

          } else {

            cat("  3. `cola` conda environment installed. Evaluating next step \n")

            ## cola available. Next check
            avLibs <- reticulate::py_list_packages(envname = envName,
                                                   python = avEnv$python[grep(x = avEnv[, 'name'], envName)]
            )

            ## No installed
            (noInsLibs <- libs2Install[
              !((libs2Install %in% avLibs$package) |
                  (gsub('==', '=', libs2Install) %in% avLibs$requirement))])

            if(length(noInsLibs) != 0){
              cat(sep = '', "  4. Some python libraries aren't installed. Try:\nR: `reticulate::conda_install(envName = '", envName,
                  "', channel = 'conda-forge', packages = c('",
                  paste0(noInsLibs, collapse= "', '"), "'))`\n conda CMD: conda install -n ", envName, " -c conda-forge ",
                  paste0(noInsLibs, collapse= " "), '\n'
              )
            } else {

              cat("  4. All `cola` conda environment packages installed. Evaluating next step \n")


              ## All libs installed

              (pyCola <- Sys.getenv('COLA_PYTHON_PATH'))
              (pathCola <- Sys.getenv('COLA_SCRIPTS_PATH'))

              (pyCola2check <- gsub(' .+', '', pyCola))

              if( file.exists(pyCola2check) & dir.exists(pathCola) ){

                cat(sep = '', "\n\t=== All dependencies and requirements installed === \n\n   Look for futher details in the repository documentation\n\n")

                colaDir <- 'NOTFOUND'

              } else {
                cat(sep = '', "  5. Can't connect to python scripts'. The scripts seems to exists, but are not saved ",
                    "by `cola::setup_cola( )` likely because it wasn't able to run the test we designed.\n",
                    "  `Sys.getenv('COLA_PYTHON_PATH')` and `Sys.getenv('COLA_SCRIPTS_PATH')` should have the paths to `cola` python and folder path.\n",
                    "This error usually arises when some libraries can't be used by python. ",
                    "We solved this by getting the last version of R\nPlease go to:\n\t",
                    "https://github.com/connectingLandscapes/cola/blob/main/known-issues.md")

              }
            }
          }
        }
      }
    }

    warning(paste0('CoLa requires a newer Python version for some specific scripts: 3.12.11\n',
                   'To update your CoLa version, please run the following commands and try setup_cola() again:\n',
                   '\n\treticulate::conda_remove(envname = "cola") \n',
                   '\treticulate::conda_update()\n',
                   '\tsetup_cola(pyVer = "3.12.11")\n'
    ))
    if( FALSE) {
      cat(' We found some errors. Please chek the following steps:\n',
          '  1. `reticulate` package installed. Try `require(reticulate)`. Must be TRUE\n',
          '  2. `miniconda` software installed. Try `reticulate::miniconda_path()`. Must a valid path\n',
          '    2a. If error occurred, try: `miniconda_update()`\n',
          '    2b. If error occurred, try: `reticulate::miniconda_uninstall()` and then `reticulate::install_miniconda()`\n',
          '  3. `cola` conda environment installed. Try `reticulate::conda_list()` to see installed environments\n')
    }
  }
}



#' @title Install \emph{cola} conda environment
#' @description Installs `cola` conda environment
#' @param envName The environment name. 'cola' by default
#' @param useYML Logical. Use YML to create the environment
#' @param ymlFile Path to YML to use. Default is NULL
#' @param packagess String. Vector of packagess to be installed. Default is NULL
#' @param pv String. Python version to use. Default value is '3.12.11'
#' @import reticulate
#' @return NULL. Prints in console logs regarding different steps
#' @examples
#' if (FALSE){
#'   install_conda_env(envName = 'cola',
#'       ymlFile = system.file('python/python_conda_config.yml', package = "cola"))
#' }
#' @author Ivan Gonzalez <Ivan.Gonzalez@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@nau.edu>
#' @export
install_conda_env <- function(envName, useYML = FALSE, ymlFile = NULL,
                              packagess = NULL , pv = '3.12.11'){

  requireNamespace("reticulate")

  if(useYML & is.null(ymlFile) ){
    ymlFile = system.file('python/python_conda_config.yml', package = "cola")
    print('Usind default package yml file for conda creation')
  }

  newYmlFile <- ymlFile
  insCondLog <- ''

  if( useYML ){
    ## Create env using yml file
    (instCondEnv <- paste0(reticulate::conda_binary(), ' "env" "create" "--file" "', newYmlFile, '"'))
    cat('   Creating conda using YML file:', instCondEnv, '\n')
    insCondLog <- tryCatch(system(instCondEnv, intern = TRUE),
                           error = function(e) e$message) #

    if( any(grep('Could not solve for environment specs', insCondLog)) ){
      cat('   YML creation failed. Trying reticulate::conda_create("', envName, '")\n')
      insCondLog <- tryCatch(
        reticulate::conda_create(envname = envName, packages = packagess, python_version = pv),
        error = function(e) e$message)
    }

    if( any(grep(' prefix already exists', insCondLog)) ){
      cat( 'ERROR: ', insCondLog, '\n',
           'Try:\n     reticulate::conda_remove(envname ="', envName,
           '")\n     reticulate::conda_create("', envName, '", python_version = "3.12.11")\n')
    }
  } else {
    ## Creating env with no yml
    insCondLog <- tryCatch(
      reticulate::conda_create(envname =  envName,  packages = packagess,
                   python_version = pv), error = function(e) e$message)

    if( any(grep(' prefix already exists', insCondLog)) ){
      cat( 'ERROR: ', insCondLog, '\n',
           'Try reticulate::conda_remove(envname ="', envName, '"); reticulate::conda_create("', envName, '", python_version = "3.12.11")\n')
    }
  }
  return(insCondLog)
}

## Not run
