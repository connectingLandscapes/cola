#' @title Initialize CoLa - Google Earth Engine
#' @description Starts GEE connection, saving credentials locally for future usage
#' @param py Location of python
#' @note Please see the official website (\url{https://github.com/connectingLandscapes/cola/})
#' @examples
#' library(cola)
#'   initialize_cola_ee( )
#'
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export
initialize_cola_ee <- function(
    py = Sys.getenv("ER_PYTHON_PATH"))  {

  message('Run this 3 commands:')
  message('  # 1. Start Python In your system (not R) console: ')
  message(py)

  message('  # 2. In Python, load ee module: ')
  message('import ee')

  message('  # 3. In Python, initialize ee with your username. Then, finish the steps in your browser: ')
  message('ee.Authenticate() ')

}


#' @title Launch \emph{COLA} decision support system (DSS) dashboard
#' @description This function runs the \emph{cola} dashboard
#' @param launch.browser Run this app on a new window? Default `TRUE`
#' @note Please see the official website (\url{https://github.com/connectingLandscapes/cola/})
#' @examples
#' library(cola)
#' if(interactive()) {
#' cola_dss()
#' }
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export
cola_dss <- function(launch.browser = TRUE)  {
  dssLocation <- system.file('app', package = "cola")
  #knitcitations::cleanbib()
  #options("citation_format" = "pandoc")
  preexisting_objects <- ls(envir = .GlobalEnv)
  on.exit(rm(list = setdiff(ls(envir = .GlobalEnv), preexisting_objects), envir = .GlobalEnv))
  return( shiny::runApp(dssLocation, launch.browser = launch.browser) )
}



#' @title  Makes a population structure map from CDPOP results interpolation
#' @description Takes CDPOP results and generates a raster interpolation
#' @param py Python executable location
#' @param pyscript Python script location
#' @param grids String, List of CDPOP grid.csv files containing population genetic structure
#' @param template String. Path/filename of a template raster used for interpolation
#' @param method String. Interpolation method. One of 'multiquadric', 'thin_plate_spline', 'linear', or 'idw'.
#' @param neighbors String. Number of neighbors to use for interpolation. Either a positive integer < the total number of occupied points or 'all'.
#' @param crs String. User provided CRS as EPSG or ESRI string. Can also be 'None' in which case the CRS will be extracted from the template raster.
#' @param show_cml Logical. Print the back-end command line? Default TRUE
#' @param show_result Logical. Print the command line result? Default TRUE
#' @param dry_run Logical. Only create the command line and not run it. Default FALSE
#' @return List with three slots: a) file, with NA if no result given or a single file if function was successful, b) newFiles, string vector with resulting files, c)log, string with the message obtained from the console execution. 0 indicates success.
#' @examples
#' grid <- system.file(package = 'cola', 'sampledata/cdpop/grid0.csv')
#' template <- system.file(package = 'cola', 'sampledata/sampleHS.tif')
#'
#' struMap <- cdpop_mapstruct(
#'   grids = grid, template = template,
#'   method = 'thin_plate_spline', neighbors = 'all', crs = 'None')
#'
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export
cdpop_mapstruct <- function(py = Sys.getenv("COLA_PYTHON_PATH"),
                            pyscript = system.file(package = 'cola', 'python/interpolate_popstructure.py'),
                            grids, template,
                            method = 'thin_plate_spline',
                            neighbors, crs = 'None',
                            dry_run = FALSE,
                            show_cml = TRUE, show_result = TRUE){

  if( !file.exists(py)){
    stop('Python not found')
  }
  if( !file.exists(pyscript)){
    stop('Script not found')
  }
  # 1. List of CDPOP grid.csv files containing population genetic structure
  # 2. Path/filename of a template raster used for interpolation
  # 3. Interpolation method. One of 'multiquadric', 'thin_plate_spline', 'linear', or 'idw'.
  # 4. Number of neighbors to use for interpolation. Either a positive integer < the total number of occupied points or 'all'.
  # 5. User provided CRS as epsg or esri string. Can also be 'None' in which case the CRS will be extracted from the template raster.

  # neighbors = 5; method = 'thin_plate_spline'; crs = 'None'; py = Sys.getenv("COLA_PYTHON_PATH"); pyscript = system.file(package = 'cola', 'python/interpolate_popstructure.py')
  # grids = list.files(path = '/mnt/c/tempRLinux/RtmpNGsi0b/colaADC2024073113022305/cdpopoutLNY__1722460599', recursive = TRUE, pattern = 'grid.+csv$', full.names = TRUE)
  # template <- '/mnt/c/tempRLinux/RtmpNGsi0b/colaADC2024073113022305/out_surface_ZRY2024073113024005.tif'
  # grids <- grids[1]; read.csv(grids)

  # allele = '/mnt/c/tempRLinux/RtmpNGsi0b/colaADC2024073113022305/cdpopoutLNY__1722460599/allele.tif'
  # hetero = '/mnt/c/tempRLinux/RtmpNGsi0b/colaADC2024073113022305/cdpopoutLNY__1722460599/hetero.tif'

  if( !method %in% c('multiquadric', 'thin_plate_spline', 'linear', 'idw')){
    stop('Not valid method')
  }

  ### Create CMD

  aargs <- c(
    adaptFilePath(pyscript),
    # --grids',
    grids,
    # --template',
    template,
    # --method',
    method,
    # --neighbors',
    neighbors,
    # --crs,
    crs
  )

  (cmd_ <- paste0(
    adaptFilePath(py), ' ', paste(aargs, collapse = ' '), collapse = ''))

  # (cmd_inter <- paste0(
  #   py, ' ', pyscript, ' ',
  #   grids, ' ', template, ' ',
  #   # allele, ' ', hetero, ' ',
  #   method, ' ', neighbors, ' ', crs, ' 2>&1'))

  if (show_cml | dry_run){
    cat('\n\tCMD interpol struct: \n')
    cat(cmd_ <- gsub(fixed = TRUE, '\\', '/', cmd_))
  }


  if (!dry_run){
    prevFiles <- list.files(path = dirname(grids), full.names = TRUE)
    argss <-  c('-u',  aargs)
    (intCMD <- catandcapt( adaptFilePath(py), argss,
                           docat = show_result) )

    #newFiles <- setdiff(list.files(path = dirname(grids), full.names = TRUE), prevFiles)
    newFiles <- grep(value = TRUE, pattern = 'heterozygosity.+.tif|alleles.+.tif',
                     list.files(path = dirname(grids), full.names = TRUE))

    list2rep <- list(file = ifelse(any(file.exists(grep('tif', newFiles, value = TRUE))),
                                   newFiles, ''),
                     newFiles = newFiles,
                     #log =  c(intCMD, read.delim('cdpop_mapstruct.txt')) ) )
                     log = paste0("", intCMD), cmd = cmd_  )

  } else {
    intCMD <- 'Dry run. Only the system command is shown. Use dry_run = FALSE for executing the function'
    list2rep <- list( log = paste0("", intCMD), cmd = cmd_)
  }

  return( list2rep )
}


#' @title  Makes a population density map from CDPOP results interpolation
#' @description Takes CDPOP results and generates a raster interpolation
#' @param py Python executable location
#' @param pyscript Python script location
#' @param grids String. Vector with the CDPOP output files to be interpolated
#' @param template String. Raster template for interpolating the files
#' @param method String. Method for interpolation. Options are: 'isj', 'silvermans', 'scotts', 'average', 'cv', 'user'
#' @param bandwidths String. Bandwidth value, either 'None' (default) or a list of user supplied bandwidths that can be converted from string to float or integer
#' @param type String. Specify whether count per cell or count per km2 should be returned. Options are: 'count', 'density'
#' @param crs String. User provided CRS as EPSG or ESRI string. Can also be 'None' in which case the CRS will be extracted from the template raster.
#' @param show_cml Logical. Print the back-end command line? Default TRUE
#' @param show_result Logical. Print the command line result? Default TRUE
#' @param dry_run Logical. Only create the command line and not run it. Default FALSE
#' @return List with three slots: a) file, with NA if no result given or a single file if function was successful, b) newFiles, string vector with resulting files, c)log, string with the message obtained from the console execution. 0 indicates success.
#' @examples
#'
#' grid <- system.file(package = 'cola', 'sampledata/cdpop/grid0.csv')
#' template <- system.file(package = 'cola', 'sampledata/sampleHS.tif')
#' densMap <- cdpop_mapdensity(
#'  grids = grid, template = template,
#'  method = 'average', bandwidths = 'None',
#'  type = 'count', crs = 'None')
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export

cdpop_mapdensity <- function(py = Sys.getenv("COLA_PYTHON_PATH"),
                             pyscript = system.file(package = 'cola', 'python/interpolate_popdensity.py'),
                             grids, template, method = 'average', bandwidths = 'None',
                             type = 'count', crs = 'None',
                             dry_run = FALSE,
                             show_cml = TRUE, show_result = TRUE){

  if( !file.exists(py)){
    stop('Python not found')
  }
  if( !file.exists(pyscript)){
    stop('Script not found')
  }

  if(! method %in% c('isj', 'silvermans', 'scotts', 'average', 'cv', 'user')){
    stop("Not valid method: 'isj', 'silvermans', 'scotts', 'average', 'cv', 'user'")
  }

  if( !type %in% c('count', 'density')){
    stop('Not valid output: count or density')
  }
  logname <- paste0(tools::file_path_sans_ext(template), '_cdpop_mapdensity.txt')
  ### Create CMD
  (cmd_inter <- paste0(
    quotepath(py), ' ',
    quotepath(pyscript), ' ',
    quotepath(grids), ' ',
    quotepath(template), ' ',
    # allele, ' ', hetero, ' ',
    method, ' ', bandwidths, ' ', type, ' ', crs
    , ' 2>&1 ' #, logname
  ))

  ### Create CMD
  aargs <- c( # script, then all
    adaptFilePath(pyscript),
    quotepath(grids),
    quotepath(template),
    method,
    bandwidths, type,  crs
  )

  (cmd_ <- paste0(
    adaptFilePath(py), ' ', paste(aargs, collapse = ' '), collapse = ''))

  if (show_cml | dry_run){
    cat('\n\tCMD interpol density: \n ')
    cat(cmd_ <- gsub(fixed = TRUE, '\\', '/', cmd_))
  }

  if (!dry_run){
    argss <-  c('-u',  aargs)
    prevFiles <- list.files(path = dirname(grids), full.names = TRUE)

    (intCMD <- catandcapt( adaptFilePath(py), argss,
                           docat = show_result) )

    newFiles <- grep(value = TRUE, pattern = paste0(type, '.+', method, '.+'),
                     list.files(path = dirname(grids), full.names = TRUE))


    resList <- list(file = ifelse(
      any(file.exists(grep('tif', newFiles, value = TRUE))), newFiles, NA),
      newFiles = newFiles,
      log = paste0("", intCMD) )


  } else {
    intCMD <- 'Dry run. Only the system command is shown. Use dry_run = FALSE for executing the function'
    resList <- list(file = '', newFiles = NA,
                    log = paste0("", intCMD), cmd = cmd_ )
  }

  return( resList )
}



#' @title  Run CDPOP model
#' @description Run CDPOP model
#' @param py String. Python executable location
#' @param pyscript String. CDPOP Python script location
#' @param inputvars String. CSV parameters file path location. Full path or relative to the CDPOP Python script
#' @param agevars String. CSV age file path location. Full path or relative to the CDPOP Python script
#' @param cdmat String. CSV cost-distance matrix file path location. Full path or relative to the CDPOP Python script
#' @param xy String. CSV XY coordinates file path location. Full path or relative to the CDPOP Python script
#' @param tempFolder String. Folder where results will be saved
#' @param prefix String. String added to output folder
#' @param show_cml Logical. Print the back-end command line? Default TRUE
#' @param show_result Logical. Print the command line result? Default TRUE
#' @param dry_run Logical. Only create the command line and not run it. Default FALSE
#' @examples
#' (out_dir <- tempfile())
#' dir.create(out_dir)
#'
#' (invarfile <- file.path(out_dir, 'invars.csv'))
#' (xyfile <- file.path(out_dir, 'xy.csv'))
#' (cdmatrix <- file.path(out_dir, 'xy.csv'))
#' file.copy(system.file(package = 'cola', 'sampledata/invars.csv'), invarfile)
#' file.copy(system.file(package = 'cola', 'sampledata/xy.csv'), xyfile)
#' file.copy(system.file(package = 'cola', 'sampledata/cdmatrix.csv'), cdmatrix)
#'
#' cdpop_result <- cdpop_py( cdmat = cdmatrix, inputvars = invarfile, xy = xyfile,
#'                           prefix = 'test', tempFolder = out_dir)
#'
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export

cdpop_py <- function(py = Sys.getenv("COLA_PYTHON_PATH"),
                     pyscript = system.file(package = 'cola', 'CDPOP/src/CDPOP.py'),
                     inputvars = NULL, agevars = NULL,
                     cdmat = NULL,
                     xy = NULL,
                     tempFolder,
                     prefix = paste0('cdpopout', paste0(sample(LETTERS, 3), collapse = '')),
                     dry_run = FALSE,
                     show_cml = TRUE, show_result = TRUE){


    #xyfilename  NO .csv required
  #agefilename .csv required
  #matecdmat	cdmats/EDcdmatrix16
  #dispcdmat	cdmats/EDcdmatrix16

  # file.copy('invars.csv', '/home/user/cola/inst/examples/invars.csv')
  # file.copy('age.csv', '/home/user/cola/inst/examples/agevars.csv')

  if( !file.exists(py)){
    stop('Python not found')
  }

  if( !file.exists(pyscript)){
    stop('Script not found')
  }

  if ( is.null(inputvars) ){
    cat(' // Using default CDPOP invars.csv\n')
    (inputvars <- system.file(package = 'cola', 'sampledata/invars.csv'))
  } else {
    cat(' // Using provided CDPOP ', inputvars,'\n')
  }

  if ( is.null(agevars) ){
    (agevars <- system.file(package = 'cola', 'sampledata/age.csv'))
  }

  if (is.null(cdmat)){
    stop(' CDmatrix required')
  }

  if (is.null(xy)){
    stop(' XY required')
  }

  datapath <- tempFolder # datapath = tempFolder
  timeMarkCDPOP <- gsub('[[:punct:]]| ', '', format(as.POSIXct(Sys.time(), tz="CET"), tz="America/Bogota",usetz=TRUE))
  (cdpopPath <- paste0(prefix, '__')) # timeMarkCDPOP
  logname <- paste0(tools::file_path_sans_ext(prefix), '_cdpop.txt')

  # inputvars <- read.csv('invars.csv')
  # agevars <- read.csv('age.csv')
  # xy <- read.csv('xy.csv')
  # dim(xy)
  # cdmat <- read.csv('cdmat.csv', header = FALSE)
  # dim(cdmat)

  # (inputvars <- system.file(package = 'cola', 'CDPOP/data/inputvars.csv'))
  # (agevars <- system.file(package = 'cola', 'CDPOP/data/age.csv'))
  # python CDPOP.py %userprofile%\dockerdata\CDPOP\data inputvars.csv outAnac1
  # file.copy(inputvars, paste0(datapath, '/inputvars.csv'), overwrite = TRUE)
  # file.copy('invars.csv', paste0(system.file(package = 'cola', 'sampledata'), '/invars.csv'))
  # file.copy('invars.csv','/home/user/cola/inst/sampledata/invars.csv')

  file.copy(cdmat, paste0(datapath, '/cdmat.csv'), overwrite = TRUE)
  tryCatch(file.copy(inputvars, paste0(datapath, '/invars.csv'), overwrite = TRUE),
           error = function(e) { NULL})
  tryCatch(file.copy(agevars, paste0(datapath, '/age.csv'), overwrite = TRUE),
           error = function(e) { NULL})


  # (cmd <- paste0(
  #   quotepath(py), ' ',
  #   quotepath(pyscript), ' ',
  #   quotepath(datapath), ' invars.csv ', quotepath(cdpopPath)
  #   , ' 2>&1 ' #, logname
  # ))
  #

  ### Create CMD
  aargs <- c( # script, then all
    adaptFilePath(pyscript),
    quotepath(datapath),
    'invars.csv',
    quotepath(cdpopPath)
    )

  (cmd_ <- paste0(
    adaptFilePath(py), ' ', paste(aargs, collapse = ' '), collapse = ''))


  if (show_cml | dry_run){
    cat('\n\tCMD CDPOP: \n')
    cat(cmd_ <- gsub(fixed = TRUE, '\\', '/', cmd_))
  }


  if (!dry_run){
    argss <-  c('-u',  aargs)
    (intCMD <- catandcapt( adaptFilePath(py), argss,
                           docat = show_result) )
  } else {
    intCMD <- 'Dry run. Only the system command is shown. Use dry_run = FALSE for executing the function'
  }

  newFiles0 <- list.files(path = datapath, recursive = TRUE, full.names = TRUE)
  (newFiles <- grep(pattern = cdpopPath, x = newFiles0, value = TRUE))

  ans2ret <- list(newFiles = newFiles, datapath = datapath,
                  cdpopPath = cdpopPath,
                  log =  intCMD )
  #log =  paste0(intCMD, '-- ', read.delim(logname)) )
  return(ans2ret)

  # (gridFiles <- grep(pattern = '/grid.+csv$', x = newFiles, value = TRUE))
  # gridFiles <- gridFiles[order( as.numeric(gsub('grid|.csv', '', basename(gridFiles) ) ) )]
  # gridLast <- read.csv(tail(gridFiles, 1))

  # >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

  # inputvars <- read.csv('invars.csv')
  # agevars <- read.csv('age.csv')
  # xyorig <- read.csv('xy.csv'); dim(xy)

  # outfiles:
  #CDPOP/data/out11684988478/batchrun0mcrun0/grid0.csv [0, 1, ..]
  #CDPOP/data/out11684988478/batchrun0mcrun0/output.csv
  #CDPOP/data/out11684988478/batchrun1mcrun0/XY0.csv
  #CDPOP/data/out21684988758/cdpop.log
}


#' @title  shapefile to CDPOP XY
#' @description Converts Shapefile into xy file
#' @param shapefile String. Path to the shapefile
#' @param outxy String. Path to the resulting .xy file
#' @param tempDir String. Path to the working directory
#' @param mortrast String. Optional. Path to mortality/resistance raster. If it is a valid  raster, extracts the values to populate the 'Subpop_mortperc' field. The extracted values are scaled between 0 and 100.
#' @param survrast String. Optional. Path to survival/suitability raster. This argument will be ignored if a valid mortrast is provided. If it is a valid  raster, extracts the values to populate the 'Subpop_mortperc' field. The extracted values are flipped upside down and scaled between 0 and 100.
#' @param porcEmpty Integer. percentage of locations (points) that randomly will be considered empty and possible to be colonized.
#' @import terra sf
#' @return String. Path to a temporal xy.csv file. Writes the same file at the outxy path
#' @examples
#' (tempfolder <- tempfile())
#' dir.create(tempfolder)
#'
#' (xyfile <- shp2xy( shapefile = system.file(package = 'cola', 'sampledata/points_sabah_50.shp'),
#'         outxy = file.path(tempfolder, 'out.xy'), tempDir = tempfolder))
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export

shp2xy <- function(shapefile, outxy, tempDir,
                   mortrast = NULL, survrast = NULL, porcEmpty = 0){

  # The n-(x,y) grid location values. This is a comma delimited file with 5 column headings:
  # (Subpopulation)- a unique identifier for  each individual corresponding to a unique subpopulation
  # (XCOORD)-x-coordinate location, (YCOORD)-y-coordinate location (YCOORD)
  # (ID)-a string label identifier, and
  # (sex)-an initial sex assignment (use 0/1 or F/M).
  # See xyED16.csv for an example xyfilename. The column order is necessary with a header file.


  # tempDir = "C:/temp/cola/colaXAQ2024111901384105"
  # shapefile = "C:/temp/cola//colaXAQ2024111901384105/out_simpts_RKF2024111901384805.shp"
  # mortrast = "C:/temp/cola//colaXAQ2024111901384105/out_surface_DDG2024111901385505.tif"
  # outxy = 'C:/temp/cola//colaXAQ2024111901384105/xy.csv'
  #
  # df <- foreign::read.dbf(gsub('\\..+', '.dbf', shapefile))
  # xyorig <- system.file(package = 'cola', 'sampledata/xy.csv')
  # shapefile<- system.file(package = 'cola', 'sampledata/xy.csv')

  #  shapefile<- 'C:/temp/cola/colaFFF2024111800273705/np_baseline_200points.shp'
  # survrast <- 'C:/temp/cola/colaSFY2024081405054705//in_surface_fixed_XMT2024081405055805.tif'
  # outxy <- 'C:/temp/cola/colaSFY2024081405054705//outxy.xy'
  # tempDir = "C:/temp/cola/colaSFY2024081405054705/"

  xy <- terra::vect(shapefile)

  xy$ID <- 1:nrow(xy)
  xy$Subpopulation <- 1#:nrow(xy)
  if ( any(!c('XCOORD', 'YCOORD') %in% names(xy))  ){
    xy_coord <- data.frame( terra::geom(xy) )
    xy$XCOORD <- xy_coord$x
    xy$YCOORD <- xy_coord$y
  }

  xy$Subpop_mortperc <- 0
  xy$X <- xy$XCOORD
  xy$Y <- xy$YCOORD

  xy$sex <- sample(x = c(1, 0), size = nrow(xy), replace = TRUE)
  xynew <- as.data.frame(xy)
  xynew <- xynew[, c('Subpopulation', 'X', 'Y', 'Subpop_mortperc', 'ID', 'sex')]
  xynew[, paste0('Fitness_', c('AA', 'Aa', 'aa', 'AABB', 'AaBB', 'aaBB', 'AABb', 'AaBb',
                               'aaBb', 'AAbb', 'Aabb', 'aabb'))] <- 0
  xynew$Fitness_AA <- 50
  xynew$Fitness_aa <- 100
  xynew$Fitness_Aa <- 16

  # porcEmpty <- 50
  if (porcEmpty > 0){
    nEmpty <- round( (porcEmpty/100) * nrow(xy))
    posEmpty <- sample(x = 1:nrow(xy), size = nEmpty, replace = FALSE)
    xynew$ID[posEmpty] <- 'NA'
    xynew$sex[posEmpty] <- 'NA'
  }

  if (!is.null(mortrast) | !is.null(survrast) ){
    vals2add <- 0

    if (!is.null(mortrast)){
      rast_path <- mortrast
      mort <- TRUE
    } else if( !is.null(survrast)){
      rast_path <- survrast
      mort <- FALSE
    }

    if(file.exists(rast_path)){
      # rast_path <- 'C:/temp/cola/colaFFF2024111800273705/in_dist_fixed_MBU2024111800275205.tif'
      rcdpop <- tryCatch(terra::rast(rast_path), error = function(e) NULL)
      names(rcdpop) <- 'rcdpop'
      if(!is.null(rcdpop)){
        cat('  Extracing raster values for mortality\n')
        extVals <- terra::extract(rcdpop, xy[, c('XCOORD','YCOORD')])
        extVals <- extVals2 <- extVals$rcdpop # [, 2]
        #extVals <- (20:200)
        rng <- range(extVals, na.rm = TRUE)
        if( any(!is.na(rng)) & length(unique(rng)) > 1 ){
          cat('    --- At least some values OK \n')
          extVals2 <- (extVals - min(rng))/(max(rng) - min(rng))
          if(!mort){
            extVals2 <- max(extVals2) - extVals2
          }

          vals2add <- xy$Subpop_mortperc <- extVals2 * 100

          if (!is.null(mortrast)){
            if(file.exists(mortrast)){
              #rx <- terra::rast(mortrast)
              #exct <- (terra::extract(rx, xynew[, c( 'X', 'Y')]))
              #vect2add <- as.numeric(exct[, 2])
              #vect2add <- vect2add/max(vect2add)*100
              vals2add <- vals2add
              xynew$Subpop_mortperc <- vals2add
            }
          } else if ( !is.null(survrast) ){
            if ( file.exists(survrast)) {
              #rx <- terra::rast(survrast)
              #exct <- (terra::extract(rx, xynew[, c( 'X', 'Y')]))
              #vect2add <- as.numeric(exct[, 2])
              vals2add <- (max(vals2add, na.rm = TRUE) - vals2add)/max(vals2add)*100
              xynew$Subpop_mortperc <- vals2add
            }
          }
        }
      }
    }
    xynew$Subpop_mortperc <- vals2add
  }

  # print(head(xynew))

  # ## Write CSV
  utils::write.csv(x = xynew, file = outxy, row.names = FALSE, quote = FALSE)

  ## Write CSV as xy.csv
  # xynew[1:3, 1:3]
  xy_out <- file.path(tempDir, 'xy.csv')
  utils::write.csv(x = xynew, file = xy_out, row.names = FALSE, quote = FALSE)

  return(xy_out)

  # xy$YCOORD <- 1:nrow(xy)
  # # xyorig <- read.csv('xy.csv'); dim(xy)
  # xynew <- xyorig[sample(x = 1:nrow(xyorig), replace = TRUE, size = nrow(df)), ]
  # xynew$Subpopulation <- 1
  # xynew$XCOORD <- df$X
  # xynew$YCOORD <- df$Y
  # xynew$ID <- 1:nrow(df)
  # xynew$sex <- sample(x = c(0, 1), replace = TRUE, size = nrow(df))
  # xynew$age <- 1
  # #dim(xynew)
  # xynew[is.na(xynew)] <- 1#"NA"
}


#' @title  Get NA value from raster layer metadata
#' @description Extracts the NoData value from raster metadata
#' @param path File location
#' @return String with the NA value. No converted to number to avoid characters loss
#' @examples
#' input_tif <- system.file(package = 'cola', 'sampledata/sampleTif.tif')
#' guessNoData(input_tif)
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export
guessNoData <- function(path){
  # path <- input_tif
  ans <- -9999
  if (requireNamespace('gdalUtilities') & file.exists(path)){
    suppressWarnings( gi <- strsplit(gdalUtilities::gdalinfo(path, quiet = TRUE), '\n')[[1]] )
    ndv <- grep('NoData ', gi, value = TRUE)
    if( any(length(ndv)) ) {
      (ans <- as.numeric(gsub('.+\\=', '', ndv)))
    }
  }
  if(is.na(ans) | ans == 'nan' | ans == '' | length(ans) == 0){
    cat(" Couldn't find a NoData. Using -9999 as NoData")
    ans <- -9999
  }
  return(ans)
}



#' @title  Get MinMax value from raster layer
#' @description Extracts the min and max value from raster
#' @param rastPath File location or raster layer. Accepts file path or SpatRaster object
#' @param na.rm Logical. Ignore NA values? Defualt is TRUE
#' @import terra
#' @importFrom terra setMinMax minmax global sources
#' @return Numeric vector of two numbers
#' @examples
#' input_tif <- system.file(package = 'cola', 'sampledata/sampleTif.tif')
#' getMnMx(rastPath = input_tif)
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export
getMnMx <- function(rastPath, na.rm = TRUE){
  # rastPath0 <- rastPath
  # rastPath <- rastPath0
  #rastPath = '/data/tempR/colaEXR2025012814493505/Mountainaire_prePercentCanopy30m.tif'
  # rastPath = 'C:/temp/cola/colaOCC2025011423394005//out_lcc_JCH2025011423414805.tif'
  ra <- c(NA, NA)
  # Path path
  if( 'character' %in% is(rastPath)){
    invisible(ras <- sf::gdal_utils('info', rastPath,  options = c('-mm'), quiet = TRUE))
    #ra2 <- sf::gdal_utils('info', rastPath,  options = c('-stats'))
    ra <- as.numeric(strsplit(split = ',',
                              gsub('.+=', '', grep(strsplit(ras, '\n')[[1]], pattern = 'Min/Max', value = TRUE))
    )[[1]])
    #rst <- terra::rast(rastPath)

    if( !(all(is.numeric(ra)) & all(!is.infinite(ra)))  ){
      rst <- terra::rast(rastPath)
      ra <- terra::setMinMax(rst, force=TRUE)
      ra <- terra::minmax(rst)[1:2]
      if( !(all(is.numeric(ra)) & all(!is.infinite(ra))) ){
        ra <- terra::global(rst, 'range' )
        if(!(all(is.numeric(ra)) & all(!is.infinite(ra))) ){
          (ra <- range(rst[], na.rm = TRUE))
        }
      }
    }

    # Raster path
  } else if ('SpatRaster' %in% is(rastPath)){
    rst <- (rastPath)
    rastPath <- terra::sources(rst)
    if(file.exists(rastPath)){ # in disk
      invisible(ras <- sf::gdal_utils('info', rastPath,  options = c('-mm'), quiet = TRUE))
      ra <- as.numeric(strsplit(split = ',',
                                gsub('.+=', '', grep(strsplit(ras, '\n')[[1]], pattern = 'Min/Max', value = TRUE))
      )[[1]])
    } else { # in memory
      ra <- terra::minmax(rst)[1:2]
    }
  }
  return(ra)
}
#getMnMx(rastPath=rast(volcano))
#getMnMx('/home/shiny/Probability.tif')
# cola::getMnMx('/data/tempR//colaRDB2025012818465505//out_surface_IEB2025012818473305.tif')


#' @title  Adapt file path. Change backslash to slash
#' @description Fix paths so internal console recognize paths. Change double backslash to slash
#' @param path File location
#' @param quo String. Character to use as quote
#' @return File location String using slash as separator
#' @examples
#' newPath <- adaptFilePath('\\temp\\path\\to\\file\\here.tif')
#' newPath
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export
adaptFilePath <- function(path, quo = '"'){
  # path = "C:\\Users\\ig299\\AppData\\Local\\r-miniconda\\envs\\cola/python.exe
  # path = "C:/My Drive/cola/python.exe"
  # path = "N:/My Drive/git/cola/inst/sampledata/sampleTif.tif"; quo = "'"
  # C:/My Drive/ig299/AppData/Local/Programs/R/R-4.3.3/library/cola/python/s2res.py
  (newpath <- ifelse(grepl(" ", path), yes = paste0(quo, path, quo), path))
  return ( gsub(fixed = TRUE, '\\', '/', newpath) )
}

#' @title Quote file path if space is detected
#' @description This function add double quotes to the string if a space is detected
#' @param path String. The file path to be quoted
#' @param quo String. Character to use as quote
#' @examples
#' library(cola)
#' quotepath(path = c('C:/Users/First Second Name/Documents', 'C:/Users/FirstSecondName/Documents'))
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export
quotepath <- function(path, quo = '"')  {
  #path <- 'N:/My Drive/connectivity-nasa-USFSIP/01_original-data/KAZA2025resamp/Leop_Clip_500m.tif'
  (newpath <- ifelse(grepl(" ", path), yes = paste0(quo, path, quo), path))
  return( newpath )
}

#' @title  Suitability to resistance
#' @description Transforms suitability to resistance surface
#' @param py String. Python location or executable. The string used in R command line to activate `cola`. The default versios should point to a conda environment. Might change among computers versions
#' @param pyscript String. Python script location
#' @param intif String. File path to the input raster.
#' @param outtif String. File path of the output surface resistance
#' @param minval Numeric. The lower value on the input raster to cut off. Pixels with values under the given number will be ignored. In the front end the values automatically derived from the input file.
#' @param maxval Numeric. The upper value on the input raster to cut off. Pixels with values under the given number will be ignored. In the front end the values automatically derived from the input file.
#' @param maxout Numeric. This is the maximum resistance value after transformation from suitability. Default value is 100.  Minimum value is set to 1.
#' @param shape Numeric. A statistical parameters that defines the transformation pattern between the input and output. The shape value determines the relationship between suitability and resistance. For a linear relationship, use a value close to 0, such as 0.01. Positive values result in a greater increase in resistance as suitability declines. This is appropriate for animals that are more sensitive to the matrix in between habitat. Negative values result in a lesser increase in resistance as suitability declines. This is appropriate for animals that are less sensitive to the matrix between habitat. The more positive or more negative, the greater the effect on the shape of the relationship. Values generally range between +10 and -10, 0 is not allowed.
#' @param nodata Numeric. The no data value of the input file. For GeoTiffs, this is automatically determined. For text based files, this must be input by the user. Default value is ‘None’.
#' @param prj string. Projection information in the case the input raster `intif` has no spatial projection. For GeoTiffs, this is automatically determined. For text based files, this must be input by the user. Provide it as EPSG or ESRI string e.g. "ESRI:102028". Default value is ‘None’.
#' @param show_cml Logical. Print the back-end command line? Default TRUE
#' @param show_result Logical. Print the command line result? Default TRUE
#' @param dry_run Logical. Only create the command line and not run it. Default FALSE
#' @return Creates a raster layer with a minimum value of 1 and maximum value given the parameter 5. The internal R object is a list of two slots. The first one contains the path of the created raster, if any, and the second slot includes any function message or log, if any.
#' @examples
#' hs <- system.file(package = 'cola', 'sampledata/sampleTif.tif')
#'  out_sr <- tempfile(fileext = '.tif')
#' sr <- sui2res_py(intif = hs, outtif = out_sr, minval = 0, maxval = 1,
#'     maxout = 10,  shape = 1,  nodata = NULL, prj = 'None')
#' library(terra)
#' hs_rast <- terra::rast(sr$file)
#' plot(hs_rast, main = 'Surface Resistance')
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export
sui2res_py <- function(
    py = Sys.getenv("COLA_PYTHON_PATH"),
    pyscript = system.file(package = 'cola', 'python/s2res.py' ),
    intif, outtif,
    dry_run = FALSE,
    minval, maxval, maxout, shape,
    nodata = NULL, prj = 'None',
    show_cml = TRUE, show_result = TRUE ){
  # minval = 0
  # maxval =  100
  # maxout = 100
  # shape = 1
  # nodata = -9999
  # prj = 'None'


  if( !file.exists(py)){
    stop('Python not found')
  }
  if( !file.exists(pyscript)){
    stop('Script not found')
  }

  ## Guess NA value if not provided
  if(is.null(nodata)){
    nodata <- guessNoData(intif)
  }

  logname <- paste0(tools::file_path_sans_ext(outtif), '.txt')

  aargs <- c(
    adaptFilePath(pyscript, "'"),
     # '--suitability',
    adaptFilePath(intif, "'"), # '--ooutput',
    adaptFilePath(outtif, "'"), # '--minval',
    format(minval, scientific=F), # '--maxval',
    format(maxval, scientific=F), # '--maxout',
    format(maxout, scientific=F), # '--shape',
    format(shape, scientific=F), # '--nodata',
    format(nodata, scientific=F), # '--crs',
    prj
    #, ' 2>&1 '
    )

  (cmd_ <- paste0(
    adaptFilePath(py), ' ', paste(aargs, collapse = ' '), collapse = ''))

  ## Create CMD
  # (cmd_s2res <- paste0( quotepath(py), ' ',
  #   quotepath(pyscript), ' ', format(nodata, scientific=F), ' ',
  #   prj , ' 2>&1 ' #, logname
  # ))

  if (show_cml | dry_run){
    cat('\n\tCMD Suitability to resistance : \n')
    cat(cmd_ <- gsub(fixed = TRUE, '\\', '/', cmd_))
    cat('\n\n')
  }

  if (!dry_run){
    (argss <-  c( aargs, '-u'))
    (intCMD <- catandcapt( adaptFilePath(py), argss,
                           docat = show_result) )

  } else {
    intCMD <- 'Dry run. Only the system command is shown. Use dry_run = FALSE for executing the function'
  }

  return( list(file = ifelse(file.exists(outtif), outtif, ''),
               #log =  paste0(intCMD, '-- ', read.delim(logname)) ) )
               log = paste0("", intCMD), cmd = cmd_ ) )
}

#' @title  Create random points
#' @description Create random points
#' @param rvect Raster. Raster object co be sampled
#' @param npts Numeric. Number of points
#' @param rmin Numeric. Raster minimum values o¿to consider
#' @param rmax Numeric. Raster maximun value to consider
#' @importFrom terra xyFromCell
#' @import terra
#' @return Path with CDPOP results
#' @examples
#' hs <- system.file(package = 'cola', 'sampledata/sampleTif.tif')
#' newPoints <- randPtsFun(rvect = terra::rast(hs),
#'           npts = 10, rmin = 0.2, rmax = 0.8)
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export
randPtsFun <- function(rvect, npts, rmin, rmax){
  # rvect <- hs_rast[]
  # npts = 50; rmin = .20; rmax = .5

  ## Only positions among range
  newRast <- 1 * (rvect > rmin & rvect < rmax)

  ## Selected positions
  randPos <- sample(terra::size(newRast), size = npts)

  ## Extracting xy from selected cells
  xyRand <- data.frame(terra::xyFromCell(rvect, cell = randPos))

  ## Extracting values from selected cells
  # xyRand$val <- terra::extract(x = x, y = randPos)[, 1]
  # xyRand$val <- rvect[randPos]

  return(xyRand)
}


#' @title  Simulate spatial points
#' @description Creates a dispersal resistance matrix among a set of points. create_cdmat.py in the command line or cdmat_py( ) in R.
#' @param py String. Python location or executable. The string used in R command line to activate `cola`. The default version should point to a conda environment. Might change among computers versions
#' @param pyscript String. Python script location
#' @param intif String. Surface resistance input raster with no spaces. Requires a projected file with square pixels. Not LonLat projection allowed
#' @param outshp String. Output point layer file path, with no spaces. Written in ESRI Shapefile format.
#' @param smin Numeric. Minimum value. The lower value of the pixels in the raster to consider to simulate the points.
#' @param smax Numeric. Maximum value. The upper value of the pixels in the raster to consider to simulate the points.
#' @param npoints Integer. Number of points. Number of points to simulate.
#' @param issuit String. Is it suitable? ‘Yes’ (default) or ‘No’. Indicates if the provided raster `intif` is suitability. If so, the script will likely sample higher value pixels. If ‘No’, will assume it is resistance and will sample more likely lower values
#' @param upcrs String. Update CRS parameter projection information in the case the input raster `intif` has no spatial projection. For GeoTiffs, this is automatically determined. For text-based files like ASCII or RSG rasters, this must be input by the user. Provide it as EPSG or ESRI string e.g. "ESRI:102028". Default value is ‘None’.
#' @param show_cml Logical. Print the back-end command line? Default TRUE
#' @param show_result Logical. Print the command line result? Default TRUE
#' @param dry_run Logical. Only create the command line and not run it. Default FALSE
#' @return Path with the created shapefile
#' @examples
#' if( FALSE) {
#' library(cola)
#' library(terra)
#' hs_path <- system.file(package = 'cola', 'sampledata/sampleHS.tif')
#' # hs_path <- 'C:/path/to/raster.tif'
#' (points_path <- tempfile(fileext = '.shp'))
#' pts_result <- points_py(intif = hs_path, outshp = points_path, smin = 0.2,
#'   smax = 0.9, npoints = 50, issuit = 'Yes', upcrs = 'None')
#' plot(vect(pts_result$file))
#' }
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export
points_py <- function(
    py = Sys.getenv("COLA_PYTHON_PATH"),
    pyscript = system.file(package = 'cola', 'python/create_source_points.py'),
    intif, outshp,
    smin, smax, npoints, issuit = 'Yes', upcrs = 'None',
    dry_run = FALSE,
    show_cml = TRUE, show_result = TRUE){

  #@param inshp  String. Source points file path to the point layer with no spaces. Spatial point layer (any ORG driver), CSV (X, Y files), or *.xy file

  if( !file.exists(py)){
    stop('Python not found')
  }
  if( !file.exists(pyscript)){
    stop('Script not found')
  }

  # smin = 2
  # smax =  95
  # npoints = 50
  # pyscript <- system.file(package = 'cola', 'python/create_source_points.py'

  logname <- paste0(tools::file_path_sans_ext(outshp), '.txt')


  aargs <- c( # script, then all
    adaptFilePath(pyscript)
    , quotepath(intif)
    , quotepath(outshp)
    , format(smin, scientific=F)
    , format(smax, scientific=F)
    , format(npoints, scientific=F)
    , issuit
    , upcrs
  )

  # (cmd_pts <- paste0(
  #   quotepath(py), ' ',
  #   quotepath(pyscript), ' ',
  #   quotepath(intif), ' ',
  #   quotepath(outshp), ' ',
  #   format(smin, scientific=F), ' ',
  #   format(smax, scientific=F), ' ',
  #   format(npoints, scientific=F), ' ',
  #   issuit, ' ', upcrs
  #   , ' 2>&1 '# , logname
  # ))

  (cmd_ <- paste0(
    adaptFilePath(py), ' ', paste(aargs, collapse = ' '), collapse = ''))


  if (show_cml | dry_run){
    cat('\n\tCMD Points: \n')
    cat(cmd_ <- gsub(fixed = TRUE, '\\', '/', cmd_))
    cat('\n\n')
  }

  if (!dry_run){
    argss <-  c('-u',  aargs)
    (intCMD <- catandcapt( adaptFilePath(py), argss,
                           docat = show_result) )
  } else {
    intCMD <- 'Dry run. Only the system command is shown. Use dry_run = FALSE for executing the function'
  }

  if(show_result){
    print(intCMD)
  }

  return( list(file = ifelse(file.exists(outshp), outshp, ''),
               # log =  paste0(intCMD, '-- ', read.delim(logname)) ) )
               log = paste0("", intCMD), cmd = cmd_ ) )


}

#' @title  Creates CDmatrix for CDPOP model
#' @description Creates a dispersal resistance matrix among a set of points. create_cdmat.py in the command line or cdmat_py( ) in R.
#' @param inshp String. Source points File path to the point layer. Spatial point layer (any ORG driver), CSV (X, Y files), or *.xy file
#' @param intif String. Surface resistance File path to the input raster. Requires a GeoTIFF file with square pixels
#' @param outcsv String. Output csv file name. Path of the output csv matrix
#' @param maxdist Numeric. Max. dispersal distance in cost units. This is the maximum distance to consider when calculating kernels and should correspond to the maximum dispersal distance of the focal species. Values greater than this will be converted to 0 before summing kernels. For example, if the maximum dispersal distance of the focal species is 10 km, set this value to 10000.
#' @param ncores Numeric. Number of cores. Number of CPU cores to run the analysis
#' @param crs String. Projection string. String. Projection information in the case the input raster 'intif' has no spatial projection. Provide it as EPSG or ESRI string e.g. "ESRI:102028". Default value is ‘None’.
#' @param backend String. Cost distance backend: 'grid' (default) runs Dijkstra directly on the raster without building a graph, which is faster; 'networkit' builds a Networkit graph (the original method). Both give the same results.
#' @param intif String.
#' @param py Python executable location
#' @param pyscript Python script location
#' @param show_cml Logical. Print the back-end command line? Default TRUE
#' @param show_result Logical. Print the command line result? Default TRUE
#' @param dry_run Logical. Only create the command line and not run it. Default FALSE
#' @return Path with the CSV matrix
#' @examples
#' library(cola)
#' rast_path <- system.file(package = 'cola', 'sampledata/sampleSR.tif')
#' # rast_path <- 'C:/path/to/raster.tif'
#' points_path <- system.file(package = 'cola', 'sampledata/samplePoints.shp')
#' # points_path <- 'C:/path/to/points.shp'
#' outmat <- tempfile(fileext = '.csv')
#'  mat_result <- cdmat_py(inshp = points_path, intif = rast_path, outcsv = outmat, maxdist = 100000)
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export

cdmat_py <- function(
    py = Sys.getenv("COLA_PYTHON_PATH"),
    pyscript = system.file(package = 'cola', 'python/create_cdmat.py'),
    inshp, intif, outcsv,
    maxdist,
    ncores = Sys.getenv("COLA_NCORES"),
    crs = 'None',
    backend = 'grid',
    dry_run = FALSE,
    show_cml = TRUE, show_result = TRUE){
  # maxdist = 100000
  # create_cdmat.py
  # [1] source points
  # [2] resistance surface
  # [3] output file name
  # [4] distance threshold (in cost distance units)
  # [5] cores
  # [6] Projection # User provided CRS if using ascii or other file without projection info, as epsg or esri string e.g. "ESRI:102028"Default None


  if( !file.exists(py)){
    stop('Python not found')
  }
  if( !file.exists(pyscript)){
    stop('Script not found')
  }

  logname <- paste0(tools::file_path_sans_ext(outcsv), '.txt')

  aargs <- c( # script, then all
    adaptFilePath(pyscript),
    quotepath(inshp),
    quotepath(intif),
    quotepath(outcsv),
    format(maxdist, scientific=F),
    ncores,
    crs,
    backend
    )

  # (cmd_cdmat <- paste0(
  #   quotepath(py), ' ',
  #   quotepath(pyscript), ' ',
  #   quotepath(inshp), ' ',
  #   quotepath(intif), ' ',
  #   quotepath(outcsv),
  #   ' ',
  #   format(maxdist, scientific=F), ' ',
  #   ncores, ' ', crs
  #   , ' 2>&1 '
  #   # , logname
  # ))

  (cmd_ <- paste0(
    adaptFilePath(py), ' ', paste(aargs, collapse = ' '), collapse = ''))

  if (show_cml | dry_run){
    cat('\n\t CMD Cost-distance matrix: \n')
    cat(cmd_ <- gsub(fixed = TRUE, '\\', '/', cmd_))
    cat('\n\n')

  }

  if (!dry_run){
    argss <-  c('-u',  aargs)
    (intCMD <- catandcapt( adaptFilePath(py), argss,
                           docat = show_result) )

  } else {
    intCMD <- 'Dry run. Only the system command is shown. Use dry_run = FALSE for executing the function'
  }

  return( list(file = ifelse(file.exists(outcsv), outcsv, ''),
               log = paste0("", intCMD), cmd = cmd_ ) )

}


#' @title  Factorial least cost corridors
#' @description Run the factorial least cost corridors algorithm. Check more details on the user manual at https://github.com/connectingLandscapes/cola
#' @param inshp String. Source points File path to the point layer. Spatial point layer (any ORG driver), CSV (X, Y files), or *.xy file
#' @param intif String. Surface resistance File path to the input raster. Requires a GeoTIFF file with square pixels
#' @param outtif String. Path output GeoTIFF file name.
#' @param tolerance Numeric. This is the distance beyond the least-cost path that an animal might traverse when moving between source points. Larger values result in wider corridors.
#' @param smooth Numeric. The width of the window, in the number of cells, is used to smooth the output corridor surface. If no smoothing is desired, set it to 0. This parameter allows backward compatibility with the original UNICOR functionality, which runs a smoothing window over the least-cost path surface.
#' @param maxdist Numeric. This is the maximum distance to consider when calculating corridors and should correspond to the maximum dispersal distance of the focal species. For example, if the maximum dispersal distance of the focal species is 10 km, set this value to 10000. Values greater than this will be converted to 0 before summing corridors.
#' @param ncores Numeric. Number of cores. Number of CPU cores to run the analysis
#' @param crs String. Projection string. String. Projection information in the case the input raster 'intif' has no spatial projection. Provide it as EPSG or ESRI string e.g. "ESRI:102028". Default value is ‘None’.
#' @param py Python executable location. Default is obtained from `Sys.getenv("COLA_PYTHON_PATH")`
#' @param backend String. Cost distance backend: 'grid' (default) runs Dijkstra directly on the raster without building a graph, which is faster; 'networkit' builds a Networkit graph (the original method). Both give the same results.
#' @param mem_gb Numeric. Memory budget in GB for the 'grid' backend (default 8). Corridors are built in blocks of nearby source points, each on a window of the raster, sized to fit this budget. Smaller values use less memory but may take longer. Results do not depend on it. In lattice mode the budget also covers the raster-sized arrays the run keeps (about 24 bytes per cell, 20 for a single lattice), and the run stops before starting if those alone do not fit; for rasters too large for one machine, use lcc_hpc.py.
#' @param source_mode String. 'points' (default) reads source points from `inshp`. 'lattice' reads a habitat raster from `inshp` instead (same grid as `intif`) and puts sources on a lattice weighted by habitat, scaled to the expected output of a run with `npoints` random points from `points_py()` with the same `smin`, `smax` and `issuit`. One deterministic run replaces averaging many random draws. Needs backend 'grid'.
#' @param smin,smax Numeric. Lattice mode: habitat value range, as for `points_py()`. Cells outside it get no sources.
#' @param issuit String. Lattice mode: 'Yes' if `inshp` is suitability, 'No' if it is resistance, as for `points_py()`.
#' @param npoints Numeric. Lattice mode: the number of random points the output is scaled to.
#' @param spacing Lattice mode: spacing in cells, or 'auto' (default) for 0.3 x the real reach when averaging lattice runs (0.1 x for a single lattice). The real reach is how far `maxdist` gets an animal on the ground, measured from searches out of a sample of habitat cells; it is printed before the run.
#' @param target_error Numeric. Lattice mode: runs, each pairing the sources of two lattices with random origins, are averaged until the mean changes by less than this (median relative change per cell) when the number of runs doubles. That change estimates the remaining error of the average, slightly low (0.8 to 0.94 times the true error in tests), so set target_error about 20% below the error you can accept. Default 0.04, for about 5%. Where compute is short, 0.05 gives about 6% with fewer runs; loosen this rather than coarsening the spacing, whose extra error does not shrink with more runs.
#' @param max_shifts Numeric. Lattice mode: most lattice runs to average (default 64). 1 runs a single lattice.
#' @param seed Numeric. Lattice mode: seed for the lattice origins. Default NULL (different each run).
#' @param max_hours Numeric. Lattice mode: time limit in hours, default NULL (none). After each check of the change, if the target is not met and doubling the runs would end past this limit, the run stops and writes the average so far. At each check the running average (before smoothing) is also written to OUTPUT_checkpoint.tif, so a run that is interrupted keeps its last averaged surface; the file is removed when the run finishes.
#' @param pyscript Python script location. Default is obtained from `system.file(package = 'cola', 'python/lcc.py')`
#' @param show_cml Logical. Print the back-end command line? Default TRUE
#' @param show_result Logical. Print the command line result? Default TRUE
#' @param dry_run Logical. Only create the command line and not run it. Default FALSE
#' @return Path with factorial least cost corridors. Each pixel show the number of corridors that connects eac
#' @examples
#' library(cola)
#' outdir <- tempdir()
#' corridors <- lcc_py(
#'   inshp = system.file(package = 'cola', 'sampledata/points_sabah_50.shp'),
#'   intif = system.file(package = 'cola', 'sampledata/sampleSR.tif'),
#'   outtif = file.path(outdir, 'corridors.tif'),
#'   maxdist = 100000, smooth = 0, tolerance = 0)
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export

lcc_py <- function(
    py = Sys.getenv("COLA_PYTHON_PATH"),
    pyscript = system.file(package = 'cola', 'python/lcc.py'),
    inshp, intif, outtif,
    maxdist, smooth, tolerance,
    ncores = as.numeric(Sys.getenv('COLA_NCORES')), crs = 'None',
    backend = 'grid', mem_gb = 8,
    source_mode = 'points', smin = NULL, smax = NULL, issuit = 'Yes',
    npoints = NULL, spacing = 'auto', target_error = 0.04, max_shifts = 64,
    seed = NULL, max_hours = NULL,
    dry_run = FALSE,
    show_cml = TRUE, show_result = TRUE){
  # param3 = 25000
  # [1] source points: Spatial point layer (any ORG driver), CSV (X, Y files), or *.xy file
  # [2] resistance surface
  # [3] output file name
  # [4] Max. dispersal distance (meters)
  # [5] corridor smoothing factor (in number of cells)
  # [6] corridor tolerance (in cost distance units)

  # if(is.null(param8)){
  #   param8 <- guessNoData(intif)
  # }


  if( !file.exists(py)){
    stop('Python not found')
  }
  if( !file.exists(pyscript)){
    stop('Script not found')
  }
  logname <- paste0(tools::file_path_sans_ext(outtif), '.txt')

  # (cmd_lcc <- paste0(
  #   quotepath(py), ' ',
  #   quotepath(pyscript), ' ',
  #   quotepath(inshp), ' ',
  #   quotepath(intif), ' ',
  #   quotepath(outtif), ' ',
  #   format(maxdist, scientific=F), ' ',
  #   format(smooth, scientific=F), ' ',
  #   format(tolerance, scientific=F), " ",
  #   format(ncores, scientific=F), " ",
  #   crs
  #   , ' 2>&1 ' #, logname
  # ))

  ### Create CMD
  aargs <- c( # script, then all
    adaptFilePath(pyscript),
    quotepath(inshp),
    quotepath(intif),
    quotepath(outtif),
    format(maxdist, scientific=F),
    format(smooth, scientific=F),
    format(tolerance, scientific=F),
    format(ncores, scientific=F),
    crs,
    backend,
    format(mem_gb, scientific=F))

  if (source_mode == 'lattice') {
    if (is.null(smin) | is.null(smax) | is.null(npoints)) {
      stop('Lattice mode needs smin, smax and npoints')
    }
    aargs <- c(aargs, 'lattice', format(smin, scientific=F), format(smax, scientific=F),
               issuit, format(npoints, scientific=F), format(spacing, scientific=F),
               format(target_error, scientific=F), format(max_shifts, scientific=F),
               ifelse(is.null(seed), 'None', format(seed, scientific=F)),
               ifelse(is.null(max_hours), 'None', format(max_hours, scientific=F)))
  }

  (cmd_ <- paste0(
    adaptFilePath(py), ' ', paste(aargs, collapse = ' '), collapse = ''))

  if (show_cml  | dry_run){
    cat('\n\tCMD LCC: \n')
    cat(cmd_ <- gsub(fixed = TRUE, '\\', '/', cmd_))
    cat('\n\n')
  }

  if (!dry_run){
    argss <-  c('-u',  aargs)
    (intCMD <- catandcapt( adaptFilePath(py), argss,
                           docat = show_result) )
  } else {
    intCMD <- 'Dry run. Only the system command is shown. Use dry_run = FALSE for executing the function'
  }

  ans <- list(file = ifelse(file.exists(outtif), outtif, ''),
              # log =  paste0(intCMD, '-- ', read.delim(logname)) ) )
              log = paste0("", intCMD),
              cmd = cmd_  )
  return( ans )
}


# lccHeavy_py <- function(
    #     inshp, intif, outtif,
#     maxdist, smooth, tolerance,
#     ncores = as.numeric(Sys.getenv('COLA_NCORES')),
#     crs = 'None', tempFolder = NULL,
#     py = Sys.getenv("COLA_PYTHON_PATH"),
#     pyscript = system.file(package = 'cola', 'python/lcc_heavy.py'),
#     show_cml = TRUE, show_result = TRUE){
#
#   # "lcc_hdf5_v6.py" "pts.shp inraster.tif out.tif 10000000 0 1000 6 None first.h5 second.h5 rmlimitinGB"
#   # param3 = 25000
#   # [1] source points: Spatial point layer (any ORG driver), CSV (X, Y files), or *.xy file
#   # [2] resistance surface
#   # [3] output file name
#   # [4] distance threshold (should be in meters*)
#   # [5] corridor smoothing factor (in number of cells)
#   # [6] corridor tolerance (in cost distance units)
#   # [7] number of cores
#   # [8] projection if missing
#   # [9] first h5 temp file
#   # [10] second h5 temp file
#   # [11] Max GB ram allowed
#
#   if (is.null(tempFolder)){
#     tempFolder <- tempdir()
#   }
#   tempH5 <- basename(tempfile())
#   h5file1 <- paste0(tempFolder, '/', tempH5, '_A.h5')
#   h5file2 <- paste0(tempFolder, '/', tempH5, '_B.h5')
#
#   logname <- paste0(tools::file_path_sans_ext(outtif), '.txt')
#
#   (cmd_lcc <- paste0(
#     quotepath(py), ' ',
#     quotepath(pyscript), ' ',
#     quotepath(inshp), ' ',
#     quotepath(intif), ' ',
#     quotepath(outtif), ' ',
#     format(maxdist, scientific=F), ' ',
#     format(smooth, scientific=F), ' ',
#     format(tolerance, scientific=F), " ",
#     format(ncores, scientific=F), " ",
#     crs, " ",
#     h5file1, " ",
#     h5file2, " ",
#     '50'
#     , ' 2>&1 ' #, logname
#   ))
#
#   (cmd_lcc <- gsub(fixed = TRUE, '\\', '/', cmd_lcc))
#
#   if (show_cml){
#     cat('\n\tCMD LCC:\n', cmd_lcc)
#     cat('\n\n')
#   }
#
#   intCMD <- tryCatch(system(cmd_lcc, intern = TRUE), error = function(e) e$message)
#
#   suppressWarnings( tryCatch(file.remove(c(h5file1, h5file2)), error = function(e) NULL) )
#
#   if(show_result){
#     print(intCMD)
#   }
#
#   ans <- list(file = ifelse(file.exists(outtif), outtif, ''),
#               # log =  paste0(intCMD, '-- ', read.delim(logname)) ) )
#               log = paste0("", intCMD) )
#   # print('ANS LCC');print(ans)
#   return( ans )
#
# }



#' @title  Factorial least cost corridors on joblib
#' @description Run the factorial least cost corridors algorithm using the parallel computing library joblib. Check more details on the user manual at https://github.com/connectingLandscapes/cola
#' @param inshp String. Source points File path to the point layer. Spatial point layer (any ORG driver), CSV (X, Y files), or *.xy file
#' @param intif String. Surface resistance File path to the input raster. Requires a GeoTIFF file with square pixels
#' @param outtif String. Path output GeoTIFF file name.
#' @param tolerance Numeric. This is the distance beyond the least-cost path that an animal might traverse when moving between source points. Larger values result in wider corridors.
#' @param smooth Numeric. The width of the window, in the number of cells, is used to smooth the output corridor surface. If no smoothing is desired, set it to 0. This parameter allows backward compatibility with the original UNICOR functionality, which runs a smoothing window over the least-cost path surface.
#' @param maxdist Numeric. This is the maximum distance to consider when calculating corridors and should correspond to the maximum dispersal distance of the focal species. For example, if the maximum dispersal distance of the focal species is 10 km, set this value to 10000. Values greater than this will be converted to 0 before summing corridors.
#' @param ncores Numeric. Number of cores. Number of CPU cores to run the analysis
#' @param crs String. Projection string. String. Projection information in the case the input raster 'intif' has no spatial projection. Provide it as EPSG or ESRI string e.g. "ESRI:102028". Default value is ‘None’.
#' @param maxram Numeric. RAM to use in GB
#' @param tempFolder String. Path to the temporal folder where intermediate zarr files will be saved.
#' @param py Python executable location. Default is obtained from `Sys.getenv("COLA_PYTHON_PATH")`
#' @param pyscript Python script location. Default is obtained from `system.file(package = 'cola', 'python/lcc_joblib.py')`
#' @param show_cml Logical. Print the back-end command line? Default TRUE
#' @param show_result Logical. Print the command line result? Default TRUE
#' @param dry_run Logical. Only create the command line and not run it. Default FALSE
#' @return Path with factorial least cost corridors. Each pixel show the number of corridors that connects eac
#' @examples
#' library(cola)
#' outdir <- tempdir()
#' corridors <- lccJoblib_py(
#'   inshp = system.file(package = 'cola', 'sampledata/points_sabah_50.shp'),
#'   intif = system.file(package = 'cola', 'sampledata/sampleSR.tif'),
#'   outtif = file.path(outdir, 'corridors.tif'),
#'   maxdist = 100000, smooth = 0, tolerance = 0, maxram = 5)
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export


lccJoblib_py <- function(
    py = Sys.getenv("COLA_PYTHON_PATH"),
    pyscript = system.file(package = 'cola', 'python/lcc_joblib.py'),
    inshp, intif, outtif,
    maxdist, smooth, tolerance,
    ncores = as.numeric(Sys.getenv('COLA_NCORES')),
    crs = 'None',
    maxram = as.numeric(Sys.getenv('COLA_RAMGB')),
    tempFolder = NULL,
    dry_run = FALSE,
    show_cml = TRUE, show_result = TRUE){


  if( !file.exists(py)){
    stop('Python not found')
  }
  if( !file.exists(pyscript)){
    stop('Script not found')
  }

  # "lcc_hdf5_v6.py" "pts.shp inraster.tif out.tif 10000000 0 1000 6 None first.h5 second.h5 rmlimitinGB"
  # param3 = 25000
  # [1] source points: Spatial point layer (any ORG driver), CSV (X, Y files), or *.xy file
  # [2] resistance surface
  # [3] output file name
  # [4] distance threshold (should be in meters*)
  # [5] corridor smoothing factor (in number of cells)
  # [6] corridor tolerance (in cost distance units)
  # [7] number of cores
  # [8] projection if missing
  # [9] first h5 temp file
  # [10] second h5 temp file
  # [11] Max GB ram allowed

  if (is.null(tempFolder)){
    tempFolder <- tempdir()
  }
  tempH5 <- basename(tempfile())
  h5file1 <- paste0(tempFolder, '/', tempH5, '_A.h5')
  h5file2 <- paste0(tempFolder, '/', tempH5, '_B.h5')

  logname <- paste0(tools::file_path_sans_ext(outtif), '.txt')

  ### Create CMD
  aargs <- c( # script, then all
    adaptFilePath(pyscript),
    quotepath(inshp),
    quotepath(intif),
    quotepath(outtif),
    format(maxdist, scientific=F),
    format(smooth, scientific=F),
    format(tolerance, scientific=F),
    format(ncores, scientific=F),
    crs,
    h5file1,
    h5file2,
    maxram
    )

  (cmd_ <- paste0(
    adaptFilePath(py), ' ', paste(aargs, collapse = ' '), collapse = ''))

  if (show_cml  | dry_run){
    cat('\n\tCMD LCC joblib:\n')
    cat(cmd_ <- gsub(fixed = TRUE, '\\', '/', cmd_))
    cat('\n\n')
  }

  if (!dry_run){
    argss <-  c('-u',  aargs)
    (intCMD <- catandcapt( adaptFilePath(py), argss,
                           docat = show_result) )
    suppressWarnings(tryCatch(file.remove(c(h5file1, h5file2)), error = function(e) NULL))
  } else {
    intCMD <- 'Dry run. Only the system command is shown. Use dry_run = FALSE for executing the function'
  }

  ans <- list(file = ifelse(file.exists(outtif), outtif, ''),
              # log =  paste0(intCMD, '-- ', read.delim(logname)) ) )
              log = paste0("", intCMD),
              cmd = cmd_  )
  return( ans )

}




#' @title  Factorial least cost corridors on Zarr
#' @description Run the factorial least cost corridors algorithm using the parallel computing library zarr.
#' The function uses two separate python scripts: lcc_hpc1_zarr.py and lcc_hpc2_zarr.py
#' Here the usage order in the backend:
#'    A: python script.py inshp intif maxdist ncores crs pazarr dazarr nodeOrderFile nodeIdsFile maxram
#'    B: python script.py intif outtif dazarr smooth tolerance ncores crs nodeOrderFile nodeIdsFile sci eci
#' Here an example. Pleas provide full path to all the file arguments:
#'    /path/to/python /path/to/lcc_hpc1_zarr.py points.shp inputSR.tif out_lcc.tif 150000 5 None points.zarr dist.zarr nodeOrderFile.csv nodeIdsFile.csv 6
#'    /path/to/python /path/to/lcc_hpc2_zarr.py inputSR.tif out_lcc.tif dist.zarr 5 1 4 None nodeOrderFile.csv nodeIdsFile.csv None None
#'
#'#' Check more details on the user manual at https://github.com/connectingLandscapes/cola
#' @param inshp String. Source points File path to the point layer. Spatial point layer (any ORG driver), CSV (X, Y files), or *.xy file
#' @param intif String. Surface resistance File path to the input raster. Requires a GeoTIFF file with square pixels
#' @param outtif String. Path output GeoTIFF file name.
#' @param tolerance Numeric. This is the distance beyond the least-cost path that an animal might traverse when moving between source points. Larger values result in wider corridors.
#' @param smooth Numeric. The width of the window, in the number of cells, is used to smooth the output corridor surface. If no smoothing is desired, set it to 0. This parameter allows backward compatibility with the original UNICOR functionality, which runs a smoothing window over the least-cost path surface.
#' @param maxdist Numeric. This is the maximum distance to consider when calculating corridors and should correspond to the maximum dispersal distance of the focal species. For example, if the maximum dispersal distance of the focal species is 10 km, set this value to 10000. Values greater than this will be converted to 0 before summing corridors.
#' @param ncores Numeric. Number of cores. Number of CPU cores to run the analysis
#' @param crs String. Projection string. String. Projection information in the case the input raster `intif`` has no spatial projection. Provide it as EPSG or ESRI string e.g. "ESRI:102028". Default value is ‘None’.
#' @param maxram Numeric. RAM to use in GB
#' @param nodeOrderFile String. Path to the output csv file with nodes order
#' @param nodeIdsFile String. Path to the output csv file with nodes IDs
#' @param pairzarr String. H5 file to store point pairs rasters. Created in temporal folder if not provided
#' @param distzarr String. H5 file to store point distance rasters. Created in temporal folder if not provided
#' @param sci Numeric. Default is 'None'. Start corridor index. For now, these should be zero indexed python style. E.g. for a landscape with 10,000 corridors a first batch of corridors could be 0-500. Python range is such that this would process corridors 0-499. Then next batch would be 500-1000, which would process corridors 500-999. The next batch would be 1000-1500, and so on.
#' @param eci Numeric. End corridor index. Default is 'None'
#' @param tempFolder String. Path to the temporal folder where intermediate zarr files will be saved.
#' @param py Python executable location. Default is obtained from `Sys.getenv("COLA_PYTHON_PATH")`
#' @param pyscriptA Python script location. Default is obtained from `system.file(package = 'cola', 'python/lcc_hpc1_zarr.py')`
#' @param pyscriptB Python script location. Default is obtained from `system.file(package = 'cola', 'python/lcc_hpc2_zarr.py')`
#' @param show_cml Logical. Print the back-end command line? Default TRUE
#' @param show_result Logical. Print the command line result? Default TRUE
#' @param dry_run Logical. Only create the command line and not run it. Default FALSE
#' @return Path with factorial least cost corridors. Each pixel show the number of corridors that connects eac
#' @examples
#' library(cola)
#' outdir <- tempdir()
#' corridors <- lccZarr_py(
#'   inshp = system.file(package = 'cola', 'sampledata/points_sabah_50.shp'),
#'   intif = system.file(package = 'cola', 'sampledata/sampleSR.tif'),
#'   outtif = file.path(outdir, 'corridors.tif'),
#'   maxdist = 100000, smooth = 0, tolerance = 0, maxram = 5)
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export

lccZarr_py <- function(
    py = Sys.getenv("COLA_PYTHON_PATH"),
    pyscriptA = system.file(package = 'cola', 'python/lcc_hpc1_zarr.py'),
    pyscriptB = system.file(package = 'cola', 'python/lcc_hpc2_zarr.py'),
    inshp, intif, outtif,
    maxdist, smooth, tolerance,
    ncores = as.numeric(Sys.getenv('COLA_NCORES')),
    maxram = as.numeric(Sys.getenv('COLA_RAMGB')),
    crs = 'None',
    tempFolder = NULL,
    nodeOrderFile = NULL,
    nodeIdsFile = NULL,
    pairzarr = NULL,
    distzarr = NULL,
    sci = 'None', eci = 'None',
    dry_run = FALSE,
    show_cml = TRUE, show_result = TRUE){

  # inshp = system.file(package = 'cola', 'sampledata/points_sabah_50.shp');
  # intif = '/home/shiny/cola/inst/sampledata/sampleSR.tif';
  # outtif = '/home/shiny/test/testzarr.tif';
  # maxdist = 1000000; smooth = 0; tolerance = 0 ;
  # ncores = 8; maxram = 6;
  # crs = 'None'; sci = 'None'; eci = 'None'
  # tempFolder = NULL;
  # tempFolder = '/home/shiny/test/'

  # A: inshp intif outtif maxdist smooth tolerance ncores crs pazarr dazarr nodeOrderFile nodeIdsFile maxram sci eci


  if( !file.exists(py)){
    stop('Python not found')
  }
  if( !file.exists(pyscriptA)){
    stop('Script not found')
  }

  if (is.null(tempFolder)){
    #tempFolder <- tempdir()
    tempFolder <- dirname(intif)
  }

  (tempH5 <- basename(tempfile()))
  if(is.null(pairzarr)){
    (pairzarr <- paste0(tempFolder, '/', tempH5, '_pair.zarr'))
  }
  if(is.null(distzarr)){
    (distzarr <- paste0(tempFolder, '/', tempH5, '_dist.zarr'))
  }
  if(is.null(nodeOrderFile)){
    (nodeOrderFile <- paste0(tempFolder, '/', tempH5, '_nodeOrderFile.csv'))
  }
  if(is.null(nodeIdsFile)){
    (nodeIdsFile <- paste0(tempFolder, '/', tempH5, '_nodeIdsFile.csv'))
  }
  # # INPUTS part A
  # # Path to file holding xy coordinates
  # xyf = sys.argv[1]  --- inshp
  #
  # # Path to resistance grid
  # rg = sys.argv[2] --- intif
  #
  # # Distance threshold
  # dThreshold = sys.argv[3]
  #
  # # Number of threads to use
  # nThreads = sys.argv[4] # Default 1
  #
  # # User provided CRS if using ascii or other file without projection info
  # # Provide as epsg or esri string e.g. "ESRI:102028"
  # upCRS = sys.argv[5] # Default None
  #
  # # Output pairwise point hdf name
  # # This is a temporary file and gets deleted at the end of the script,
  # # unless there's a script failure.
  # ppzarr = sys.argv[6]
  #
  # # Output distance array hdf name
  # # This is a temporary file and gets deleted at the end of the script,
  # # unless there's a script failure.
  # dazarr = sys.argv[7]
  #
  # # point pair output file name
  # nodeOrderFile = sys.argv[8]
  #
  # # Node ids output
  # nodeIdsFile = sys.argv[9]
  #
  # # Set memory size for processing corridors
  # # I.e. set to 16 if you want to use 16GB of RAM
  # # when processing. Make sure you have enough RAM
  # # available when setting this value. Consider
  # # the total amount of RAM available on your computer
  # # and the amount used by other programs that may
  # # be running.
  # gbLim = sys.argv[10] # Default 6

  ## lccZarrB_py part 2 ---
  # # Path to resistance grid
  # rg = sys.argv[1]
  #
  # # Output file path
  # ofile = sys.argv[2]
  #
  # # Zarr file name
  # dazarr = sys.argv[3]
  #
  # # Radius for gaussian smoother (in number of cells)
  # # The size of the kernel on each side is 2*radius + 1
  # # E.g. a radius of 2 gives a 5x5 cell kernel
  # gRad = sys.argv[4]
  #
  # # Amount to add to the least cost path (in cost distance units)
  # # in order to generate a swath of low cost pixels,
  # # termed the least cost corridor.
  # # If 0, returns the least cost path.
  # # If > 0, this amount is added to the least cost path
  # # value so that all pixels with values <= to that value
  # # will be returned. This results in a swath of pixels
  # # instead of a single pixel wide path.
  # corrTolerance = sys.argv[5]
  #
  # # Number of threads to use
  # nThreads = sys.argv[6] # Default 1
  #
  # # User provided CRS if using ascii or other file without projection info
  # # Provide as epsg or esri string e.g. "ESRI:102028"
  # upCRS = sys.argv[7] # Default None
  #
  # # point pair output file name
  # nodeOrderFile = sys.argv[8]
  #
  # # nodeids file name
  # nodeIdsFile = sys.argv[9]
  #
  # # Start corridor index
  # # For now, these should be zero indexed python style
  # # E.g. for a landscape with 10,000 corridors
  # # a first batch of corridors could be 0-500
  # # Python range is such that this would process
  # # corridors 0-499. Then next batch would be 500-1000,
  # # which would process corridors 500-999. The next
  # # batch would be 1000-1500, and so on.
  # sci = sys.argv[10] # Default is None
  #
  # # End corridor index
  # eci = sys.argv[11] # Default is None

  (logname <- paste0(tools::file_path_sans_ext(outtif), '.txt'))

#   (cmd_lcc_zarrA <- paste0(
#     quotepath(py), ' ',
#     quotepath(pyscriptA), ' ',
#     quotepath(inshp), ' ',
#     quotepath(intif), ' ',
#     format(maxdist, scientific=F), ' ',
#     format(ncores, scientific=F), " ",
#     crs, " ",
#     pairzarr, " ",
#     distzarr, " ",
#     nodeOrderFile, " ",
#     nodeIdsFile, " ",
#     maxram
#     , ' 2>&1 ' #, logname
#   ))

  aargsA <- c( # script, then all
    adaptFilePath(pyscriptA),
    quotepath(inshp),
    quotepath(intif),
    format(maxdist, scientific=F),
    format(ncores, scientific=F),
    crs,
    pairzarr, distzarr,
    nodeOrderFile,
    nodeIdsFile,
    maxram
    );

  (cmdA_ <- paste0(
    adaptFilePath(py), ' ', paste(aargsA, collapse = ' '), collapse = ''))


  # A: inshp intif maxdist ncores crs pazarr dazarr nodeOrderFile nodeIdsFile maxram
  # B: intif outtif pazarr smooth tolerance ncores crs nodeOrderFile nodeIdsFile sci eci
  # (cmd_lcc_zarrB <- paste0(
  #   quotepath(py), ' ',
  #   quotepath(pyscriptB), ' ',
  #   quotepath(intif), ' ',
  #   quotepath(outtif), ' ',
  #   distzarr, " ",
  #   format(smooth, scientific=F), ' ',
  #   format(tolerance, scientific=F), " ",
  #   format(ncores, scientific=F), " ",
  #   crs, " ",
  #   nodeOrderFile, " ",
  #   nodeIdsFile, " ",
  #   format(sci, scientific=F), " ",
  #   format(eci, scientific=F), " "
  #   , '2>&1 ' #, logname
  # ))


  ### Create CMD
  aargsB <- c( # script, then all
    adaptFilePath(pyscriptB),
    quotepath(intif),
    quotepath(outtif),
    distzarr,
    format(smooth, scientific=F),
    format(tolerance, scientific=F),
    format(ncores, scientific=F),
    crs,
    nodeOrderFile,
    nodeIdsFile,
    format(sci, scientific=F),
    format(eci, scientific=F)
    )


  (cmdB_ <- paste0(
    adaptFilePath(py), ' ', paste(aargsB, collapse = ' '), collapse = ''))

  ## A
  if (show_cml | dry_run){
    cat('\n\tCMD LCC zarr A:\n')
    cat(cmdA_ <- gsub(fixed = TRUE, '\\', '/', cmdA_))
    cat('\n\n')
  }

  if (!dry_run){
    argssA <-  c('-u',  aargsA)
    (intCMDA <- catandcapt( adaptFilePath(py), argssA,
                           docat = show_result) )
  } else {
    intCMDA <- 'Dry run. Only the system command is shown. Use dry_run = FALSE for executing the function'
  }

  ## B
  if (show_cml | dry_run){
    cat('\n\tCMD LCC zarr B:\n')
    cat(cmdB_ <- gsub(fixed = TRUE, '\\', '/', cmdB_))
    cat('\n\n')
  }

  if (!dry_run){
    argssB <-  c('-u',  aargsB)
    (intCMDB <- catandcapt( adaptFilePath(py), argssB,
                            docat = show_result) )
  } else {
    intCMDB <- 'Dry run. Only the system command is shown. Use dry_run = FALSE for executing the function'
  }


  ans <- list(file = ifelse(file.exists(outtif), outtif, ''),
              # log =  paste0(intCMD, '-- ', read.delim(logname)) ) )
              log = paste0(" Log A: ", intCMDA, '\n',
                           " Log B: ", intCMDB, '\n'),
              cmdA = cmdA_, cmdB = cmdB_ )
  #print('ANS LCC');print(ans)
  return( ans )
}


#' @title  Factorial least cost corridors on Zarr part A
#' @description Run the factorial least cost corridors algorithm using the parallel computing library zarr.
#' The function uses :
#'    A: python script.py inshp intif maxdist ncores crs pazarr dazarr nodeOrderFile nodeIdsFile maxram
#' Here an example. Pleas provide full path to all the file arguments:
#'    /path/to/python /path/to/lcc_hpc1_zarr.py points.shp inputSR.tif out_lcc.tif 150000 5 None temp_pa.zarr temp_da.zarr nodeOrderFile.csv nodeIdsFile.csv 6
#'
#'#' Check more details on the user manual at https://github.com/connectingLandscapes/cola
#' @param inshp String. Source points File path to the point layer. Spatial point layer (any ORG driver), CSV (X, Y files), or *.xy file
#' @param intif String. Surface resistance File path to the input raster. Requires a GeoTIFF file with square pixels
#' @param maxdist Numeric. This is the maximum distance to consider when calculating corridors and should correspond to the maximum dispersal distance of the focal species. For example, if the maximum dispersal distance of the focal species is 10 km, set this value to 10000. Values greater than this will be converted to 0 before summing corridors.
#' @param ncores Numeric. Number of cores. Number of CPU cores to run the analysis
#' @param crs String. Projection string. String. Projection information in the case the input raster `intif`` has no spatial projection. Provide it as EPSG or ESRI string e.g. "ESRI:102028". Default value is ‘None’.
#' @param maxram Numeric. RAM to use in GB
#' @param nodeOrderFile String. Path to the output csv file with nodes order
#' @param nodeIdsFile String. Path to the output csv file with nodes IDs
#' @param pairzarr String. H5 file to store point pairs rasters. Created in temporal folder if not provided
#' @param distzarr String. H5 file to store point distance rasters. Created in temporal folder if not provided
#' @param tempFolder String. Path to the temporal folder where intermediate zarr files will be saved.
#' @param py Python executable location. Default is obtained from `Sys.getenv("COLA_PYTHON_PATH")`
#' @param pyscript Python script location. Default is obtained from `system.file(package = 'cola', 'python/lcc_hpc1_zarr.py')`
#' @param show_cml Logical. Print the back-end command line? Default TRUE
#' @param show_result Logical. Print the command line result? Default TRUE
#' @param dry_run Logical. Only create the command line and not run it. Default FALSE
#' @return Path with factorial least cost corridors. Each pixel show the number of corridors that connects eac
#' @examples
#' library(cola)
#' outdir <- tempdir()
#' corridors <- lccZarr_py(
#'   inshp = system.file(package = 'cola', 'sampledata/points_sabah_50.shp'),
#'   intif = system.file(package = 'cola', 'sampledata/sampleSR.tif'),
#'   outtif = file.path(outdir, 'corridors.tif'),
#'   maxdist = 100000, smooth = 0, tolerance = 0, maxram = 5)
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export

lccZarrA_py <- function(inshp, intif,
                        maxdist,
                        ncores = as.numeric(Sys.getenv('COLA_NCORES')),
                        maxram = as.numeric(Sys.getenv('COLA_RAMGB')),
                        crs = 'None',
                        tempFolder = NULL,
                        pairzarr = NULL,
                        distzarr = NULL,
                        nodeOrderFile, nodeIdsFile,
                        py = Sys.getenv("COLA_PYTHON_PATH"),
                        pyscript = system.file(package = 'cola', 'python/lcc_hpc1_zarr.py'),
                        dry_run = FALSE,
                        show_cml = TRUE, show_result = TRUE){

  # inshp = system.file(package = 'cola', 'sampledata/points_sabah_50.shp');
  # intif = '/home/shiny/cola/inst/sampledata/sampleSR.tif';
  # outtif = '/home/shiny/test/testzarr.tif';
  # maxdist = 1000000; smooth = 0; tolerance = 0 ;
  # ncores = 8; maxram = 6;
  # crs = 'None'; sci = 'None'; eci = 'None'
  # tempFolder = NULL;
  # tempFolder = '/home/shiny/test/'

  # A: inshp intif outtif maxdist smooth tolerance ncores crs pazarr dazarr nodeOrderFile nodeIdsFile maxram sci eci

  if( !file.exists(py)){
    stop('Python not found')
  }
  if( !file.exists(pyscript)){
    stop('Script not found')
  }

  if (is.null(tempFolder)){
    #tempFolder <- tempdir()
    tempFolder <- dirname(intif)
  }

  (tempH5 <- basename(tempfile()))
  if(is.null(pairzarr)){
    (pairzarr <- paste0(tempFolder, '/', tempH5, '_pair.zarr'))
  }
  if(is.null(distzarr)){
    (distzarr <- paste0(tempFolder, '/', tempH5, '_dist.zarr'))
  }
  if(is.null( nodeOrderFile )){
    (nodeOrderFile <- paste0(tempFolder, '/', tempH5, '_nodeOrderFile.csv'))
  }
  if(is.null( nodeIdsFile )){
    (nodeIdsFile <- paste0(tempFolder, '/', tempH5, '_nodeIdsFile.csv'))
  }

  # # INPUTS part A
  # # Path to file holding xy coordinates
  # xyf = sys.argv[1]  --- inshp
  #
  # # Path to resistance grid
  # rg = sys.argv[2] --- intif
  #
  # # Distance threshold
  # dThreshold = sys.argv[3]
  #
  # # Number of threads to use
  # nThreads = sys.argv[4] # Default 1
  #
  # # User provided CRS if using ascii or other file without projection info
  # # Provide as epsg or esri string e.g. "ESRI:102028"
  # upCRS = sys.argv[5] # Default None
  #
  # # Output pairwise point hdf name
  # # This is a temporary file and gets deleted at the end of the script,
  # # unless there's a script failure.
  # ppzarr = sys.argv[6]
  #
  # # Output distance array hdf name
  # # This is a temporary file and gets deleted at the end of the script,
  # # unless there's a script failure.
  # dazarr = sys.argv[7]
  #
  # # point pair output file name
  # nodeOrderFile = sys.argv[8]
  #
  # # Node ids output
  # nodeIdsFile = sys.argv[9]
  #
  # # Set memory size for processing corridors
  # # I.e. set to 16 if you want to use 16GB of RAM
  # # when processing. Make sure you have enough RAM
  # # available when setting this value. Consider
  # # the total amount of RAM available on your computer
  # # and the amount used by other programs that may
  # # be running.
  # gbLim = sys.argv[10] # Default 6

  #(logname <- paste0(tools::file_path_sans_ext(outtif), '.txt'))

  # (cmd_lcc_zarrA <- paste0(
  #   quotepath(py), ' ',
  #   quotepath(pyscriptA), ' ',
  #   quotepath(inshp), ' ',
  #   quotepath(intif), ' ',
  #   format(maxdist, scientific=F), ' ',
  #   format(ncores, scientific=F), " ",
  #   crs, " ",
  #   pairzarr, " ",
  #   distzarr, " ",
  #   nodeOrderFile, " ",
  #   nodeIdsFile, " ",
  #   maxram
  #   , ' 2>&1 ' #, logname
  # ))

  # A: inshp intif maxdist ncores crs pairszarr distzarr nodeOrderFile nodeIdsFile maxram
  aargs <- c( # script, then all
    adaptFilePath(pyscript),
    quotepath(inshp),
    quotepath(intif),
    format(maxdist, scientific=F),
    format(ncores, scientific=F),
    crs,
    pairzarr, distzarr,
    nodeOrderFile, nodeIdsFile,
    maxram
  )

  (cmd_ <- paste0(
    adaptFilePath(py), ' ', paste(aargs, collapse = ' '), collapse = ''))

  if (show_cml | dry_run){
    cat('\n\tCMD LCC zarr A:\n')
    cat(cmd_ <- gsub(fixed = TRUE, '\\', '/', cmd_))
    cat('\n\n')
  }

  if (!dry_run){
    argss <-  c('-u',  aargs)
    (intCMD <- catandcapt( adaptFilePath(py), argss,
                            docat = show_result) )
  } else {
    intCMD <- 'Dry run. Only the system command is shown. Use dry_run = FALSE for executing the function'
  }

  ans <- list(file = ifelse(file.exists(nodeOrderFile), nodeOrderFile, ''),
              # log =  paste0(intCMD, '-- ', read.delim(logname)) ) )
              log = paste0(" A: ", intCMD, '\n' ), cmd = cmd_ )
  #print('ANS LCC');print(ans)
  return( ans )
}


#' @title  Factorial least cost corridors on Zarr part B
#' @description Run the factorial least cost corridors algorithm using the parallel computing library zarr.
#' The function uses : lcc_hpc2_zarr.py
#'    B: python script.py intif outtif dazarr smooth tolerance ncores crs nodeOrderFile nodeIdsFile sci eci
#' Here an example. Pleas provide full path to all the file arguments:
#'    /path/to/python /path/to/lcc_hpc2_zarr.py inputSR.tif out_lcc.tif temp_da.zarr 5 1 4 None nodeOrderFile.csv nodeIdsFile.csv None None
#'
#'#' Check more details on the user manual at https://github.com/connectingLandscapes/cola
#' @param inshp String. Source points File path to the point layer. Spatial point layer (any ORG driver), CSV (X, Y files), or *.xy file
#' @param intif String. Surface resistance File path to the input raster. Requires a GeoTIFF file with square pixels
#' @param outtif String. Path output GeoTIFF file name.
#' @param tolerance Numeric. This is the distance beyond the least-cost path that an animal might traverse when moving between source points. Larger values result in wider corridors.
#' @param smooth Numeric. The width of the window, in the number of cells, is used to smooth the output corridor surface. If no smoothing is desired, set it to 0. This parameter allows backward compatibility with the original UNICOR functionality, which runs a smoothing window over the least-cost path surface.
#' @param maxdist Numeric. This is the maximum distance to consider when calculating corridors and should correspond to the maximum dispersal distance of the focal species. For example, if the maximum dispersal distance of the focal species is 10 km, set this value to 10000. Values greater than this will be converted to 0 before summing corridors.
#' @param ncores Numeric. Number of cores. Number of CPU cores to run the analysis
#' @param crs String. Projection string. String. Projection information in the case the input raster `intif`` has no spatial projection. Provide it as EPSG or ESRI string e.g. "ESRI:102028". Default value is ‘None’.
#' @param maxram Numeric. RAM to use in GB
#' @param nodeOrderFile String. Path to the output csv file with nodes order
#' @param nodeIdsFile String. Path to the output csv file with nodes IDs
#' @param distzarr String. H5 file to store point distance rasters. Created in temporal folder if not provided
#' @param sci Numeric. Default is 'None'. Start corridor index. For now, these should be zero indexed python style. E.g. for a landscape with 10,000 corridors a first batch of corridors could be 0-500. Python range is such that this would process corridors 0-499. Then next batch would be 500-1000, which would process corridors 500-999. The next batch would be 1000-1500, and so on.
#' @param eci Numeric. End corridor index. Default is 'None'
#' @param tempFolder String. Path to the temporal folder where intermediate zarr files will be saved.
#' @param py Python executable location. Default is obtained from `Sys.getenv("COLA_PYTHON_PATH")`
#' @param pyscript Python script location. Default is obtained from `system.file(package = 'cola', 'python/lcc_hpc2_zarr.py')`
#' @param show_cml Logical. Print the back-end command line? Default TRUE
#' @param show_result Logical. Print the command line result? Default TRUE
#' @param dry_run Logical. Only create the command line and not run it. Default FALSE
#' @return Path with factorial least cost corridors. Each pixel show the number of corridors that connects eac
#' @examples
#' library(cola)
#' outdir <- tempdir()
#' corridors <- lccZarr_py(
#'   inshp = system.file(package = 'cola', 'sampledata/points_sabah_50.shp'),
#'   intif = system.file(package = 'cola', 'sampledata/sampleSR.tif'),
#'   outtif = file.path(outdir, 'corridors.tif'),
#'   maxdist = 100000, smooth = 0, tolerance = 0, maxram = 5)
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export

lccZarrB_py <- function(inshp, intif, outtif,
                        maxdist, smooth, tolerance,
                        ncores = as.numeric(Sys.getenv('COLA_NCORES')),
                        maxram = as.numeric(Sys.getenv('COLA_RAMGB')),
                        crs = 'None',
                        sci = 'None', eci = 'None',
                        nodeOrderFile, nodeIdsFile,
                        tempFolder = NULL,
                        distzarr = NULL,
                        py = Sys.getenv("COLA_PYTHON_PATH"),
                        pyscript = system.file(package = 'cola', 'python/lcc_hpc2_zarr.py'),
                        dry_run = FALSE,
                        show_cml = TRUE, show_result = TRUE){

  # inshp = system.file(package = 'cola', 'sampledata/points_sabah_50.shp');
  # intif = '/home/shiny/cola/inst/sampledata/sampleSR.tif';
  # outtif = '/home/shiny/test/testzarr.tif';
  # maxdist = 1000000; smooth = 0; tolerance = 0 ;
  # ncores = 8; maxram = 6;
  # crs = 'None'; sci = 'None'; eci = 'None'
  # tempFolder = NULL;
  # tempFolder = '/home/shiny/test/'

  # B: intif outtif pazarr smooth tolerance ncores crs nodeOrderFile nodeIdsFile sci eci


  if( !file.exists(py)){
    stop('Python not found')
  }
  if( !file.exists(pyscript)){
    stop('Script not found')
  }

  ## lccZarrB_py part 2 -------
  # # Path to resistance grid
  # rg = sys.argv[1]
  #
  # # Output file path
  # ofile = sys.argv[2]
  #
  # # Zarr file name
  # dazarr = sys.argv[3]
  #
  # # Radius for gaussian smoother (in number of cells)
  # # The size of the kernel on each side is 2*radius + 1
  # # E.g. a radius of 2 gives a 5x5 cell kernel
  # gRad = sys.argv[4]
  #
  # # Amount to add to the least cost path (in cost distance units)
  # # in order to generate a swath of low cost pixels,
  # # termed the least cost corridor.
  # # If 0, returns the least cost path.
  # # If > 0, this amount is added to the least cost path
  # # value so that all pixels with values <= to that value
  # # will be returned. This results in a swath of pixels
  # # instead of a single pixel wide path.
  # corrTolerance = sys.argv[5]
  #
  # # Number of threads to use
  # nThreads = sys.argv[6] # Default 1
  #
  # # User provided CRS if using ascii or other file without projection info
  # # Provide as epsg or esri string e.g. "ESRI:102028"
  # upCRS = sys.argv[7] # Default None
  #
  # # point pair output file name
  # nodeOrderFile = sys.argv[8]
  #
  # # nodeids file name
  # nodeIdsFile = sys.argv[9]
  #
  # # Start corridor index
  # # For now, these should be zero indexed python style
  # # E.g. for a landscape with 10,000 corridors
  # # a first batch of corridors could be 0-500
  # # Python range is such that this would process
  # # corridors 0-499. Then next batch would be 500-1000,
  # # which would process corridors 500-999. The next
  # # batch would be 1000-1500, and so on.
  # sci = sys.argv[10] # Default is None
  #
  # # End corridor index
  # eci = sys.argv[11] # Default is None

  (logname <- paste0(tools::file_path_sans_ext(outtif), '.txt'))

  ##
  # B: intif outtif distzarr smooth tolerance ncores crs nodeOrderFile nodeIdsFile sci eci

  ### Create CMD
  aargs <- c( # script, then all
    adaptFilePath(pyscript),
    quotepath(intif),
    quotepath(outtif),
    distzarr,
    format(smooth, scientific=F),
    format(tolerance, scientific=F),
    format(ncores, scientific=F),
    crs,
    nodeOrderFile, nodeIdsFile,
    format(sci, scientific=F),
    format(eci, scientific=F)
  )

  (cmd_ <- paste0(
    adaptFilePath(py), ' ', paste(aargs, collapse = ' '), collapse = ''))

  if (show_cml | dry_run){
    cat('\n\tCMD LCC zarr B:\n')
    cat(cmd_ <- gsub(fixed = TRUE, '\\', '/', cmd_))
    cat('\n\n')
  }

  if (!dry_run){
    argss <-  c('-u',  aargs)
    (intCMD <- catandcapt( adaptFilePath(py), argss,
                            docat = show_result) )
  } else {
    intCMD <- 'Dry run. Only the system command is shown. Use dry_run = FALSE for executing the function'
  }

  ans <- list(file = ifelse(file.exists(outtif), outtif, ''),
              # log =  paste0(intCMD, '-- ', read.delim(logname)) ) )
              log = paste0(" B: ", intCMD, '\n') , cmd = cmd_)
  #print('ANS LCC');print(ans)
  return( ans )
}

#' @title  Create cumulative resistance kernels
#' @description Run Cumulative resistant kernels algorithm
#' @param inshp String. Source points File path to the point layer. Spatial point layer (any ORG driver), CSV (X, Y files), or *.xy file
#' @param intif String. Surface resistance File path to the input raster. Requires a GeoTIFF file with square pixels
#' @param outtif String. Path output GeoTIFF file name.
#' @param maxdist Numeric. This is the maximum distance to consider when calculating kernels and should correspond to the maximum dispersal distance of the focal species. Values greater than this will be converted to 0 before summing kernels.
#' @param shape String This determines how the probability of dispersal declines with distance from the focal point.
#'     'linear' implements the function "1 - (1/dThreshold) X d" where dThreshold is the specified distance threshold and
#'      d is the distance from the focal point. 'gaussian' implements the function `exp(-1 x ((d^2)/(2 X (dispScale^2))))` where
#'      d is the distance from the focal point and dispScale is equal to dThreshold/4. In future versions, users will be able to specify dispScale.
#' @param transform String. ’yes’ or ‘no’. If it is set to ‘no’, then no kernel volume transformation is applied and the argument `volume` is ignored. If it is set to ‘yes’, then the value in argument `volume` is used to transform the kernel volume.
#' @param volume Numeric. If 1, the default, the resistant kernel value at the origin is 1 and no kernel
#'  volume transformation is applied. If > 1, the parameter value is used to scale distance values by a constant that is
#'  determined by the equation `kVol X 3/(pi X dThreshold^2)` where kVol is the kernel volume parameter, dThreshold is the specified distance threshold, and pi is the mathematical constant pi. The constant is then multiplied by the distances to the focal point resulting in a scaled kernel volume.
#' @param ncores Numeric. Number of cores. Number of CPU cores to run the analysis
#' @param crs String. Projection string. String. Projection information in the case the input raster 'intif' has no spatial projection. Provide it as EPSG or ESRI string e.g. "ESRI:102028". Default value is ‘None’.
#' @param py Python executable location. Default is obtained from `Sys.getenv("COLA_PYTHON_PATH")`
#' @param backend String. Cost distance backend: 'grid' (default) runs Dijkstra directly on the raster without building a graph, which is faster; 'networkit' builds a Networkit graph (the original method). Both give the same results.
#' @param mem_gb Numeric. Memory budget in GB for the 'grid' backend (default 8). Each source point is searched only on a window of the raster around it, and points are run in groups sized to fit this budget. Smaller values use less memory but may take longer.
#' @param source_mode String. 'points' (default) reads source points from `inshp`. 'lattice' reads a habitat raster from `inshp` instead (same grid as `intif`) and puts sources on a lattice weighted by habitat, scaled to the expected output of a run with `npoints` random points from `points_py()` with the same `smin`, `smax` and `issuit`. One deterministic run replaces averaging many random draws. Needs backend 'grid'.
#' @param smin,smax Numeric. Lattice mode: habitat value range, as for `points_py()`. Cells outside it get no sources.
#' @param issuit String. Lattice mode: 'Yes' if `inshp` is suitability, 'No' if it is resistance, as for `points_py()`.
#' @param npoints Numeric. Lattice mode: the number of random points the output is scaled to.
#' @param spacing Lattice mode: spacing in cells, or 'auto' (default) for 0.3 x the real reach (0.2 x for the gaussian kernel). The real reach is how far `maxdist` gets an animal on the ground, measured from searches out of a sample of habitat cells; it is printed before the run.
#' @param pyscript Python script location. Default is obtained from `system.file(package = 'cola', 'python/lcc_joblib.py')`
#' @param show_cml Logical. Print the back-end command line? Default TRUE
#' @param show_result Logical. Print the command line result? Default TRUE
#' @param dry_run Logical. Only create the command line and not run it. Default FALSE
#' @return Path with factorial least cost corridors. Each pixel show the number of corridors that connects eac
#' @examples
#' library(cola)
#' outdir <- tempdir()
#' kernels <- crk_py(
#'   inshp = system.file(package = 'cola', 'sampledata/points_sabah_50.shp'),
#'   intif = system.file(package = 'cola', 'sampledata/sampleSR.tif'),
#'   outtif = file.path(outdir, 'kernels.tif'),
#'   maxdist = 100000, shape = 'linear',
#'   transform = 'no', volume = '1' )
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export

crk_py <- function(inshp, intif, outtif,
                   maxdist, shape, transform = 'no', volume,
                   ncores = as.numeric(Sys.getenv('COLA_NCORES')),
                   crs = 'None',
                   backend = 'grid', mem_gb = 8,
                   source_mode = 'points', smin = NULL, smax = NULL, issuit = 'Yes',
                   npoints = NULL, spacing = 'auto',
                   py = Sys.getenv("COLA_PYTHON_PATH"),
                   pyscript = system.file(package = 'cola', 'python/crk.py'),
                   dry_run = FALSE,
                   show_cml = TRUE, show_result = TRUE){

  # [1] source points
  # [2] resistance surface
  # [3] output file name
  # [4] distance threshold (in cost distance units)
  # [5] kernel shape (linear, gaussian)
  # [6] kernel volume
  # [7] cores
  # [8] proj

  if( !file.exists(py)){
    stop('Python not found')
  }
  if( !file.exists(pyscript)){
    stop('Script not found')
  }

  if ( ! any( c('yes', 'no') %in% transform ) ){
    stop( 'transform needs to be "yes" or "no"' )
  }

  if ( ! any( c('linear', 'gaussian') %in% shape ) ){
    stop( 'shaoe needs to be "linear" or "gaussian"' )
  }

  aargs <- c( # script, then all
    adaptFilePath(pyscript),
    quotepath(inshp),
    quotepath(intif),
    quotepath(outtif),
    format(maxdist, scientific=F),  # [4] distance threshold
    format(shape, scientific=F),  # [5] kernel shape (linear, gaussian)
    transform,  #
    format(volume, scientific=F), # [6] kernel volume
    format(ncores, scientific=F), # [7] cores
    crs,
    backend,
    format(mem_gb, scientific=F)
    )

  if (source_mode == 'lattice') {
    if (is.null(smin) | is.null(smax) | is.null(npoints)) {
      stop('Lattice mode needs smin, smax and npoints')
    }
    aargs <- c(aargs, 'lattice', format(smin, scientific=F), format(smax, scientific=F),
               issuit, format(npoints, scientific=F), format(spacing, scientific=F))
  }

  # (cmd_crk <- paste0(
  #   quotepath(py), ' ', quotepath(pyscript), ' ',
  #   quotepath(inshp), ' ',
  #   quotepath(intif), ' ', quotepath(outtif), ' ',
  #   format(maxdist, scientific=F), ' ', # [4] distance threshold
  #   format(shape, scientific=F), ' ', # [5] kernel shape (linear, gaussian)
  #   transform, ' ', #
  #   format(volume, scientific=F), ' ', # [6] kernel volume
  #   format(ncores, scientific=F), ' ', # [7] cores
  #   crs # [8] proj
  #   , ' 2>&1 ' ))

  (cmd_ <- paste0(
    adaptFilePath(py), ' ', paste(aargs, collapse = ' '), collapse = ''))

  if (show_cml | dry_run){
    cat('\n\tCMD Kernel:\n')
    cat(cmd_ <- gsub(fixed = TRUE, '\\', '/', cmd_))
    cat('\n\n')
  }

  if (!dry_run){
    argss <-  c('-u',  aargs)
    (intCMD <- catandcapt( adaptFilePath(py), argss,
                           docat = show_result) )

    logname <- paste0(tools::file_path_sans_ext(outtif), '.metadata')
    metaFile <- c(inshp = inshp, intif = intif, outtif = outtif, maxdist = maxdist,
                  shape = shape, transform = transform, volume = volume,
                  ncores = ncores, crs = crs, backend = backend,
                  log = paste0(intCMD, collapse = ' - '),
                  done = ifelse(file.exists(outtif), 'yes', 'no'))
    utils::write.table(metaFile, logname )

  } else {
    intCMD <- 'Dry run. Only the system command is shown. Use dry_run = FALSE for executing the function'
  }

  ans <- list(file = ifelse(file.exists(outtif), outtif, ''),
              # log =  paste0(intCMD, '-- ', read.delim(logname)) ) )
              log = paste0("", intCMD) , cmd = cmd_)
  # print('ANS CRK'); print(ans)
  return( ans )
}

#' @title  Create cumulative resistance kernels on joblib
#' @description Run Cumulative resistant kernels algorithm using the parallel computing library joblib. Check more details on the user manual at https://github.com/connectingLandscapes/cola
#' @param inshp String. Source points File path to the point layer. Spatial point layer (any ORG driver), CSV (X, Y files), or *.xy file
#' @param intif String. Surface resistance File path to the input raster. Requires a GeoTIFF file with square pixels
#' @param outtif String. Path output GeoTIFF file name.
#' @param tempFolder String. Folder where temporal h5 file will be stored
#' @param h5file String. Temporal h5 file will be stored. Only provide the name, since folder is a different argument.
#' @param maxdist Numeric. This is the maximum distance to consider when calculating kernels and should correspond to the maximum dispersal distance of the focal species. Values greater than this will be converted to 0 before summing kernels.
#' @param shape String This determines how the probability of dispersal declines with distance from the focal point.
#'     'linear' implements the function `1 - (1/dThreshold) X d` where dThreshold is the specified distance threshold and
#'      d is the distance from the focal point. 'gaussian' implements the function `exp(-1 x ((d^2)/(2 X (dispScale^2))))` where
#'      d is the distance from the focal point and dispScale is equal to dThreshold/4. In future versions, users will be able to specify dispScale.
#' @param transform String. ’yes’ or ‘no’. If it is set to ‘no’, then no kernel volume transformation is applied and the argument `volume` is ignored. If it is set to ‘yes’, then the value in argument `volume` is used to transform the kernel volume.
#' @param volume Numeric. If 1, the default, the resistant kernel value at the origin is 1 and no kernel
#'  volume transformation is applied. If > 1, the parameter value is used to scale distance values by a constant that is
#'  determined by the equation `kVol X 3/(pi X dThreshold^2)` where kVol is the kernel volume parameter, dThreshold is the specified distance threshold, and pi is the mathematical constant pi. The constant is then multiplied by the distances to the focal point resulting in a scaled kernel volume.
#' @param ncores Numeric. Number of cores. Number of CPU cores to run the analysis
#' @param crs String. Projection string. String. Projection information in the case the input raster 'intif' has no spatial projection. Provide it as EPSG or ESRI string e.g. "ESRI:102028". Default value is ‘None’.
#' @param maxram Numeric. RAM to use in GB
#' @param py Python executable location. Default is obtained from `Sys.getenv("COLA_PYTHON_PATH")`
#' @param pyscript Python script location. Default is obtained from `system.file(package = 'cola', 'python/lcc_joblib.py')`
#' @param show_cml Logical. Print the back-end command line? Default TRUE
#' @param show_result Logical. Print the command line result? Default TRUE
#' @param dry_run Logical. Only create the command line and not run it. Default FALSE
#' @return Path with factorial least cost corridors. Each pixel show the number of corridors that connects eac
#' @examples
#' library(cola)
#' outdir <- tempdir()
#' kernels <- crkJoblib_py(
#'   inshp = system.file(package = 'cola', 'sampledata/points_sabah_50.shp'),
#'   intif = system.file(package = 'cola', 'sampledata/sampleSR.tif'),
#'   outtif = file.path(outdir, 'kernels.tif'),
#'   maxdist = 100000, shape = 'linear',
#'   transform = 'no', volume = '1' , maxram = 10)
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export

crkJoblib_py <- function(
    inshp, intif, outtif,
    maxdist, shape,
    transform = 'no',
    volume,
    ncores = as.numeric(Sys.getenv('COLA_NCORES')),
    crs = 'None',
    maxram = as.numeric(Sys.getenv('COLA_RAMGB')),
    tempFolder = NULL,
    h5file = NULL,
    py = Sys.getenv("COLA_PYTHON_PATH"),
    pyscript = system.file(package = 'cola', 'python/crk_joblib.py'),
    dry_run = FALSE,
    show_cml = TRUE, show_result = TRUE){


  if( !file.exists(py)){
    stop('Python not found')
  }
  if( !file.exists(pyscript)){
    stop('Script not found')
  }
  # "crk_joblib.py" "pts.shp inraster.tif out.tif 10000000 0 1000 6 None first.h5 second.h5 rmlimitinGB"
  # param3 = 25000
  # [1] source points: Spatial point layer (any ORG driver), CSV (X, Y files), or *.xy file
  # [2] resistance surface
  # [3] output file name
  # [4] distance threshold (should be in meters*)
  # [5] corridor smoothing factor (in number of cells)
  # [6] corridor tolerance (in cost distance units)
  # [7] number of cores
  # [8] projection if missing
  # [9] first h5 temp file
  # [10] second h5 temp file
  # [11] Max GB ram allowed

  if ( ! any( c('yes', 'no') %in% transform ) ){
    stop( ' transform needs to be "yes" or "no"' )
  }

  if ( ! any( c('linear', 'gaussian') %in% shape ) ){
    stop( ' shape needs to be "linear" or "gaussian"' )
  }

  if (is.null(tempFolder)){
    tempFolder <- tempdir()
  }

  if(is.null(h5file)){
    tempH5 <- basename(tempfile())
    h5file <- paste0(tempFolder, '/', tempH5, '_A.h5')
  }

  logname <- paste0(tools::file_path_sans_ext(outtif), '.txt')

  ### Create CMD
  aargs <- c( # script, then all
    adaptFilePath(pyscript),
    quotepath(inshp),
    quotepath(intif), quotepath(outtif),
    format(maxdist, scientific=F),
    shape, transform,
    format(volume, scientific=F),  # kernel volume
    format(ncores, scientific=F),
    crs,  h5file, maxram
    )

  # (cmd_crk <- paste0(
  #   quotepath(py), ' ',
  #   quotepath(pyscript), ' ',
  #   quotepath(inshp), ' ',
  #   quotepath(intif), ' ',
  #   quotepath(outtif), ' ',
  #   format(maxdist, scientific=F), ' ',
  #   shape, ' ', transform, " ",
  #   format(volume, scientific=F), ' ', # kernel volume
  #   format(ncores, scientific=F), " ",
  #   crs, " ",
  #   h5file, " ",
  #   maxram
  #   , ' 2>&1 ' #, logname
  # ))

  (cmd_ <- paste0(
    adaptFilePath(py), ' ', paste(aargs, collapse = ' '), collapse = ''))

  # (cmd_crk <- gsub(fixed = TRUE, '\\', '/', cmd_crk))

  if (show_cml | dry_run){
    cat('\n\tCMD CRK joblib:\n')
    cat(cmd_ <- gsub(fixed = TRUE, '\\', '/', cmd_))
    cat('\n\n')
  }

  if (!dry_run){
    argss <-  c('-u',  aargs)
    (intCMD <- catandcapt( adaptFilePath(py), argss,
                           docat = show_result) )
    logname <- paste0(tools::file_path_sans_ext(outtif), '.metadata')
    metaFile <- c(inshp = inshp, intif = intif, outtif = outtif, maxdist = maxdist,
                  shape = shape, transform = transform, volume = volume,
                  ncores = ncores, crs = crs,
                  maxram = maxram,
                  log = paste0(intCMD, collapse = ' - '),
                  done = ifelse(file.exists(outtif), 'yes', 'no'))
    utils::write.table(metaFile, logname )
    tryCatch(file.remove(c(h5file)), error = function(e) NULL)

  } else {
    intCMD <- 'Dry run. Only the system command is shown. Use dry_run = FALSE for executing the function'
  }

  ans <- list(file = ifelse(file.exists(outtif), outtif, ''),
              # log =  paste0(intCMD, '-- ', read.delim(logname)) ) )
              log = paste0("", intCMD) , cmd = cmd_)
  #print('ANS CRK'); print(ans)
  return( ans )
}
# https://github.com/rstudio/reticulate/blob/main/R/conda.R
#conda_envs <- system2(conda, c("env", "list", "--json"), stdout = TRUE, stderr = FALSE)
#out <- system2(conda_bin, "--version", stdout = TRUE)
#system2t(conda, c("update", "--prefix", maybe_shQuote(prefix), "--yes", name))
#result <- system2(python, stdout = TRUE, args = c("-c", shQuote("import sys; import platform; sys.stdout.write(platform.architecture()[0])"))



#' @title  Runs prioritization
#' @description Run corridors prioritization algorithm. It takes the kernels and corridors as arguments.
#' @param py Python executable location. Default is `Sys.getenv("COLA_PYTHON_PATH")`
#' @param pyscript Python script location. Default is `system.file(package = 'cola', 'python/prioritize_core_conn.py')`
#' @param intif String. Path to surface resistance
#' @param incrk String. Path to resistant kernel
#' @param inlcc String. Path to corridors
#' @param maskedcsname String. Temporal mask raster file
#' @param outshppoint String. Path to the resulting centroid corridors shapefile
#' @param outshppol String. Path to the resulting corridors shapefile
#' @param outshppatch String. Path to the resulting patches shapefile
#' @param outtifpatch String. Path to the resulting patches tif
#' @param outtif String. Path to the resulting corridors raster
#' @param threshold Decimal. Numeric value between zero and one (0 - 1) to convert continuous kernels into discrete patches.
#' @param tolerance Numeric. This is the distance beyond the least-cost path that an animal might traverse when moving between source points. Larger values result in wider corridors.
#' @param maxdist Numeric. Kernel distance threshold (cost units) used for the resistant kernels. When given, patches and corridors are ranked by their network importance (dPC): the percent loss in the probability of connectivity when the patch or corridor is removed. Default NULL (no dPC columns).
#' @param shape Character. Kernel shape used for the resistant kernels: linear, inverse, inversesquare or gaussian. A corridor's probability is this kernel at the corridor's least cost. Default linear.
#' @param patch_attr Character. Patch weight for dPC: area (map units squared) or crk (sum of kernel values). Default area.
#' @param min_prob Numeric. Smallest path probability between patches that dPC counts. Default 1e-6, which changes dPC values negligibly and keeps networks with thousands of patches fast. 0 is exact but slows down above a few thousand patches.
#' @param threads Numeric. Number of threads for the dPC step. Default 1.
#' @param link_dist Numeric. Cost distance at which corridor probabilities reach the kernel's cutoff, for the dPC step. A corridor between patches can chain several point-to-point corridors, so its cost from patch edge to patch edge can exceed maxdist and get probability 0. Default NULL uses maxdist.
#' @param min_area Numeric. Minimum patch area in map units squared (e.g. 1e7 for 10 km2 with a metre-based CRS). Smaller patches are dropped and their cells treated as non-patch cells. Default 0 keeps every patch.
#' @param show_cml Logical. Print the back-end command line? Default TRUE
#' @param show_result Logical. Print the command line result? Default TRUE
#' @param dry_run Logical. Only create the command line and not run it. Default FALSE
#' @return Path with CDPOP results
#' @examples
#' library(cola)
#' outdir <- tempdir()
#' prioritization <- prio_py(intif = system.file(package = 'cola', 'sampledata/sampleSR.tif'),
#'                           incrk = system.file(package = 'cola', 'sampledata/kernels.tif'),
#'                           inlcc = system.file(package = 'cola', 'sampledata/corridors.tif'),
#'                           threshold = 0.7,  tolerance = 100000,
#'                           maskedcsname = file.path(outdir, 'pri_mask.tif'),
#'                           outshppoint = file.path(outdir, 'pri_points.shp'),
#'                           outshppol = file.path(outdir, 'pri_polygon.shp'),
#'                           outshppatch = file.path(outdir, 'pri_patch.shp'),
#'                           outtifpatch = file.path(outdir, 'pri_patcht.tif'),
#'                           outtif = file.path(outdir, 'corridors_zarr.tif'))
#'
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export
prio_py <- function(
    intif, incrk, inlcc,
    maskedcsname = paste0(tempfile(), '.tif'),
    outshppoint, outshppol, outshppatch,
    outtifpatch, outtif,
    threshold = 0.5, tolerance = 1000,
    maxdist = NULL, shape = 'linear', patch_attr = 'area',
    min_prob = 1e-6, threads = 1, min_area = 0, link_dist = NULL,
    py = Sys.getenv("COLA_PYTHON_PATH"),
    pyscript = system.file(package = 'cola', 'python/prioritize_core_conn.py'),
    dry_run = FALSE,
    show_cml = TRUE, show_result = TRUE){

  if( !file.exists(py)){
    stop('Python not found')
  }
  if( !file.exists(pyscript)){
    stop('Script not found')
  }

  # pri_py(py, incrk, inlcc, outshp, outtif, param5 = 0.5)
  # out_pri <- pri_py(py = py,
  #                    tif = rf$tif,
  #                    incrk = rv$crk ,
  #                    inlcc = rv$lcc,
  #                    maskedcsname = maskedcsname,
  #                    outshp = out_pri_shp,
  #                    outtif = out_pri_tif,
  #                    param5 = as.numeric(input$in_prio_5),
  #                    param6 = as.numeric(input$in_prio_6)) # 0.5


  # INPUTS
  # Original cost surface
  #ocsFile = sys.argv[1] # r"C:\Users\pj276\Projects\UNICOR_arch\unicor\fix1_nodata-9999\size7.tif"

  # Path to resistant kernel file (output of crk function)
  #crkFile = sys.argv[2] # r"C:\Users\pj276\Projects\UNICOR_arch\unicor\fix1_nodata-9999\crk100_test6.tif"

  # Path to least cost corridor file (output of lcc function)
  #lccFile = sys.argv[3] # r"C:\Users\pj276\Projects\UNICOR_arch\unicor\fix1_nodata-9999\lcc100_test14.tif"

  # Output masked cost surface (could be a temp file)
  #maskedcsname = sys.argv[4] # r'C:/Users/pj276/Projects/UNICOR_arch/unicor/fix1_nodata-9999/size7_masked_cs.tif'

  # Output shapefile name
  #oshp = sys.argv[5] # r"C:\Users\pj276\Projects\UNICOR_arch\unicor\fix1_nodata-9999\ptzCorr_points.shp"

  # Output raster name
  #ofile = sys.argv[6] #r"C:\Users\pj276\Projects\UNICOR_arch\unicor\fix1_nodata-9999\ptzCorr.tif"

  # Quantile threshold for identifying high value patches from resistant kernel surface
  # Should be between 0 and 1.
  #q = sys.argv[7] # 0.5
  #q = float(q)

  # Corridor tolerance. Should be the same tolerance used in the lcc script
  #corrTol = sys.argv[8]#1000

  # pyscript <- system.file(package = 'cola', 'python/prioritize_core_conn.py')

  # incrk <- '/data/temp/RY2024011519163805file176c0d742621ed/out_crk_IF2024011520212105file176c0d2f0a3994.tif'
  # inlcc <- '/data/temp/RY2024011519163805file176c0d742621ed/out_lcc_GG2024011519164505file176c0d5f4b6267.tif'
  # outshp <- '/data/temp/LA2024011522400305file1a50376cab710d//out_pri_EX2024011522411005file1a5037c8aef66.shp'
  # outtif <- '/data/temp/LA2024011522400305file1a50376cab710d//out_pri_EX2024011522411005file1a5037c8aef66.tif'

  logname <- paste0(tools::file_path_sans_ext(outtif), '.txt')

  ### Create CMD
  aargs <- c( # script, then all
    adaptFilePath(pyscript),
    quotepath(intif),
    quotepath(incrk),
    quotepath(inlcc),
    quotepath(maskedcsname),
    quotepath(outshppoint),
    quotepath(outshppol),
    quotepath(outshppatch),
    quotepath(outtifpatch),
    quotepath(outtif),
    format(threshold, scientific=F),
    format(tolerance, scientific=F),
    ifelse(is.null(maxdist), 'None', format(maxdist, scientific=F)),
    shape,
    patch_attr,
    format(min_prob, scientific=F),
    format(threads, scientific=F),
    format(min_area, scientific=F),
    ifelse(is.null(link_dist), 'None', format(link_dist, scientific=F))
    )

  # (cmd_prio <- paste0(
  #   quotepath(py), ' ',
  #   quotepath(pyscript), ' ',
  #   quotepath(intif), ' ',
  #   quotepath(incrk), ' ',
  #   quotepath(inlcc), ' ',
  #   quotepath(maskedcsname), ' ',
  #   quotepath(outshppoint), ' ',
  #   quotepath(outshppol), ' ',
  #   quotepath(outshppatch), ' ',
  #   quotepath(outtifpatch), ' ',
  #   quotepath(outtif), ' ',
  #   format(threshold, scientific=F), " ",
  #   format(tolerance, scientific=F)
  #   , ' 2>&1 ' #, logname
  # ))

  (cmd_ <- paste0(
    adaptFilePath(py), ' ', paste(aargs, collapse = ' '), collapse = ''))

  if (show_cml | dry_run){
    cat('\n\tCMD prio: \n')
    cat(cmd_ <- gsub(fixed = TRUE, '\\', '/', cmd_))
    cat('\n\n')
  }

  if (!dry_run){
    argss <-  c('-u',  aargs)
    (intCMD <- catandcapt( adaptFilePath(py), argss,
                           docat = show_result) )

  } else {
    intCMD <- 'Dry run. Only the system command is shown. Use dry_run = FALSE for executing the function'
  }

  return(
    list(tif = ifelse(file.exists(outtif), outtif, ''),
         shp = ifelse(file.exists(outshppoint), outshppoint, ''),
         #log =  paste0(intCMD, '-- ', read.delim(logname)) ))
         log = paste0("", intCMD), cmd = cmd_  ) )
}


#' @title  Compare maps of cumulative resistance kernels
#' @description This tool compares the cumulative resistance kernels. Compares the first layer with the other provided.
#' @param py Python executable location
#' @param pyscript Python script location
#' @param intif String. Full file path to the input file used as reference raster.
#' @param intifs String. File path to files to be compared. A single string is required
#' with the complete path and no spaces, as "/c/path/a.csv,/c/path/b.csv,...'. The first file
#' used as the baseline scenario (sc0)
#' @param outcsvabs String. File path to the csv output absolute difference table
#' @param outcsvrel String. File path to the csv output relative difference table
#' @param outpngabs String. File path to the png output absolute difference plot
#' @param outpngrel String. File path to the png output relative difference plot
#' @param outfolder String. File path to the folder where pairwise comparison between
#' ´intif´ and ´intifs´
#' @param inshp String. File path to the shapefile used to mask the comparisson
#' @param shpfield String. Field to be used for regionalize the comparisson.
#' @param show_cml Logical. Print the back-end command line? Default TRUE
#' @param show_result Logical. Print the command line result? Default TRUE
#' @param dry_run Logical. Only create the command line and not run it. Default FALSE
#' @return List of two slots: 'file' with the 'outpngabs' folder if success,
#' and 'log' with any resulting message.
#' @examples
#'library(cola)
#'outdir <- tempdir()
#'tifs2compare <- paste(sep = ',',
#'  system.file(package = 'cola', 'sampledata/kernels.tif'),
#'  system.file(package = 'cola', 'sampledata/kernels_short.tif'),
#'  system.file(package = 'cola', 'sampledata/kernels_long.tif')
#'  )
#'comp_crk <- crk_compare_py(
#'  intif = system.file(package = 'cola', 'sampledata/kernels.tif'),
#'  intifs = tifs2compare,
#'  outcsvabs = file.path(outdir, 'abs_table.csv'),
#'  outcsvrel = file.path(outdir, 'rel_table.csv'),
#'  outpngabs = file.path(outdir, 'abs_plot.png'),
#'  outpngrel = file.path(outdir, 'rel_plot.png'),
#'  outfolder = outdir
#'  )
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @export
crk_compare_py <- function(
    intif, intifs,
    outcsvabs, outcsvrel,
    outpngabs, outpngrel,
    outfolder,
    inshp = 'None',
    shpfield = 'None',
    py = Sys.getenv("COLA_PYTHON_PATH"),
    pyscript = system.file(package = 'cola', 'python/crk_compare.py'),
    dry_run = FALSE,
    show_cml = TRUE, show_result = TRUE){


  if( !file.exists(py)){
    stop('Python not found')
  }
  if( !file.exists(pyscript)){
    stop('Script not found')
  }
  # 'C:/Users/pj276/Scratch/scenario_testing/size7.tif
  # "C:/Users/pj276/Scratch/scenario_testing/size7_crk.tif,C:/Users/pj276/Scratch/scenario_testing/size7_s1_crk.tif,C:/Users/pj276/Scratch/scenario_testing/size7_s2_crk.tif"
  # C:/Users/pj276/Scratch/scenario_testing/size7_crk_abs_comp.png
  # C:/Users/pj276/Scratch/scenario_testing/size7_crk_percent_comp.png
  # C:/Users/pj276/Scratch/scenario_testing
  # C:/Users/pj276/Scratch/scenario_testing/mys_pas_ss.shp
  # WDPA_PID',
  # [1] Baseline raster path that contains original no data values
  # [2] string, coma separated raster to compare
  # [3] out csv with stats
  # [4] out PNG file
  # [5] out folder with pairwise comparisson
  # [6] shapefile to regionalize
  # [7] shapefile attribute/column name to aggregate
  logname <- paste0(tools::file_path_sans_ext(outfolder), '.txt')
  dir.create(outfolder, recursive = TRUE, showWarnings = FALSE)

  aargs <- c( # script, then all
    adaptFilePath(pyscript),
    quotepath(intif),
    quotepath(intifs),
    quotepath(outcsvabs),
    quotepath(outcsvrel),
    quotepath(outpngabs),
    quotepath(outpngrel),
    quotepath(outfolder),
    quotepath(inshp),
    quotepath(shpfield)
  )

  # (cmd_crk_comp <- paste0(
  #   quotepath(py), ' ',
  #   quotepath(pyscript), ' ',
  #   quotepath(intif), ' ',
  #   quotepath(intifs), ' ',
  #   quotepath(outcsvabs), ' ',
  #   quotepath(outcsvrel), ' ',
  #   quotepath(outpngabs), ' ',
  #   quotepath(outpngrel), ' ',
  #   quotepath(outfolder), ' ',
  #   quotepath(inshp), ' ',
  #   quotepath(shpfield)
  #   , ' 2>&1 ' #, logname
  # ))

  (cmd_ <- paste0(
    adaptFilePath(py), ' ', paste(aargs, collapse = ' '), collapse = ''))

  if (show_cml | dry_run){
    cat('\n\tCMD Compare CRK: \n')
    cat(cmd_ <- gsub(fixed = TRUE, '\\', '/', cmd_))
    cat('\n\n')
  }

  if (!dry_run){
    argss <-  c('-u',  aargs)
    (intCMD <- catandcapt( adaptFilePath(py), argss,
                           docat = show_result) )

  } else {
    intCMD <- 'Dry run. Only the system command is shown. Use dry_run = FALSE for executing the function'
  }

  return( list(file = ifelse(file.exists(outpngabs), outpngabs, ''),
               # log =  paste0(intCMD, '-- ', read.delim(logname)) ) )
               log = paste0("", intCMD), cmd = cmd_  ) )
}

#' @title  Compare maps of least cost paths
#' @description This tool compares the least cost paths layers. Compares the first layer with the other provided.
#' @param py Python executable location
#' @param pyscript Python script location
#' @param intif String. Full file path to the input file used as reference raster.
#' @param intifs String. File path to files to be compared. A single string is required
#' with the complete path and no spaces, as "/c/path/a.csv,/c/path/b.csv,...'. The first file
#' used as the baseline scenario (sc0)#' @param outcsvabs String. File path to the csv output absolute difference table
#' @param outcsvabs String. File path to the csv output absolute difference table
#' @param outcsvrel String. File path to the csv output relative difference table
#' @param outpngabs String. File path to the png output absolute difference plot
#' @param outpngrel String. File path to the png output relative difference plot
#' @param outfolder String. File path to the folder where pairwise comparison between
#' ´intif´ and ´intifs´
#' @param inshp String. File path to the shapefile used to mask the comparisson
#' @param shpfield String. Field to be used for regionalize the comparisson.
#' @param show_cml Logical. Print the back-end command line? Default TRUE
#' @param show_result Logical. Print the command line result? Default TRUE
#' @param dry_run Logical. Only create the command line and not run it. Default FALSE
#' @return List of two slots: 'file' with the 'outpngabs' folder if success,
#' and 'log' with any resulting message.
#' @examples
#' #'library(cola)
#' outdir <- tempdir()
#' tifs2compare <- paste(sep = ',',
#'  system.file(package = 'cola', 'sampledata/corridors.tif'),
#'  system.file(package = 'cola', 'sampledata/corridors_short.tif'),
#'  system.file(package = 'cola', 'sampledata/corridors_long.tif')
#'  )
#' comp_lcc <- lcc_compare_py(
#' intif = system.file(package = 'cola', 'sampledata/kernels.tif'),
#' intifs = tifs2compare,
#' outcsvabs = file.path(outdir, 'abs_table.csv'),
#' outcsvrel = file.path(outdir, 'rel_table.csv'),
#' outpngabs = file.path(outdir, 'abs_plot.png'),
#' outpngrel = file.path(outdir, 'rel_plot.png'),
#'  outfolder = outdir
#' )

#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @export
lcc_compare_py <- function(
    intif, intifs,
    outcsvabs, outcsvrel,
    outpngabs, outpngrel,
    outfolder,
    inshp = 'None',
    shpfield = 'None',
    py = Sys.getenv("COLA_PYTHON_PATH"),
    pyscript = system.file(package = 'cola', 'python/lcc_compare.py'),
    dry_run = FALSE,
    show_cml = TRUE, show_result = TRUE){


  if( !file.exists(py)){
    stop('Python not found')
  }
  if( !file.exists(pyscript)){
    stop('Script not found')
  }

  # 'C:/Users/pj276/Scratch/scenario_testing/size7.tif
  # "C:/size7_crk.tif,C:/size7_s1_crk.tif,C:/size7_s2_crk.tif"
  # C:/Users/pj276/Scratch/scenario_testing/size7_crk_abs_comp.png
  # C:/Users/pj276/Scratch/scenario_testing/size7_crk_percent_comp.png
  # C:/Users/pj276/Scratch/scenario_testing
  # C:/Users/pj276/Scratch/scenario_testing/mys_pas_ss.shp
  # WDPA_PID',
  # [1] Baseline raster path that contains original no data values
  # [2] string, coma separated raster to compare
  # [3] out csv with stats
  # [4] out PNG file
  # [5] out folder with pairwise comparisson
  # [6] shapefile to regionalize
  # [7] shapefile attribute/column name to aggregate
  dir.create(outfolder, recursive = TRUE, showWarnings = FALSE)
  logname <- paste0(tools::file_path_sans_ext(outfolder), '.txt')

  aargs <- c( # script, then all
    adaptFilePath(pyscript),
    quotepath(intif),
    quotepath(intifs),
    quotepath(outcsvabs),
    quotepath(outcsvrel),
    quotepath(outpngabs),
    quotepath(outpngrel),
    quotepath(outfolder),
    quotepath(inshp),
    quotepath(shpfield)
  )

  (cmd_ <- paste0(
    adaptFilePath(py), ' ', paste(aargs, collapse = ' '), collapse = ''))

  # (cmd_lcc_comp <- paste0(
  #   quotepath(py), ' ',
  #   quotepath(pyscript), ' ',
  #   quotepath(intif), ' ',
  #   quotepath(intifs), ' ',
  #   quotepath(outcsvabs), ' ',
  #   quotepath(outcsvrel), ' ',
  #   quotepath(outpngabs), ' ',
  #   quotepath(outpngrel), ' ',
  #   quotepath(outfolder), ' ',
  #   quotepath(inshp), ' ',
  #   quotepath(shpfield)
  #   , ' 2>&1 ' #, logname
  # ))

  if (show_cml | dry_run){
    cat('\n\t CMD Raster export: \n')
    cat(cmd_ <- gsub(fixed = TRUE, '\\', '/', cmd_))
    cat('\n\n')
  }

  if (!dry_run){
    argss <-  c('-u',  aargs)
    (intCMD <- catandcapt( adaptFilePath(py), argss,
                           docat = show_result) )

  } else {
    intCMD <- 'Dry run. Only the system command is shown. Use dry_run = FALSE for executing the function'
  }

  return( list(file = ifelse(file.exists(outpngabs), outpngabs, ''),
               #log =  paste0(intCMD, '-- ', read.delim(logname)) ) )
               log = paste0("", intCMD), cmd = cmd_  ) )
}


#' @title  Add values to raster layers
#' @description Rasterize a polygon and sum it to an existing raster. Both layers need to be in the same projection.
#' @param polPath String. Location of the vector layer
#' @param burnval String. Value to burn. Can be a number or a attribute/column name
#' @param rastPath String. Location of the raster layer
#' @param colu Logical/String. Column with the numeric value to rasterize. if FALSE is ignored.
#' @param att Logical. Should be 'all-the-touched' pixels be considered? Default TRUE
#' @param lineBuffW Number. How many pixels should be used as buffer width for line geometries?
#' @param rastCRS String. CRS as string, required when raster has no projection
#' @return Path of the resulting raster layer. Same as rastPath with the '_rasterized' suffix.
#' @examples
#' library(cola)
#' library(terra)
#' intif1 <- tempfile(fileext = '.tif')
#' file.copy(system.file(package = 'cola', 'sampledata/sampleSR.tif'), intif1)
#' rasterizedPol1 <- burnShp(
#'   polPath = system.file(package = 'cola', 'sampledata/samplePolygon.shp'),
#'   burnval = 'val2burn', colu = TRUE,
#'   rastPath = intif1
#' )
#' if (FALSE) {
#'   plot(terra::rast(rasterizedPol1), main = 'Added: Different value per polygon')
#' }
#'
#' intif2 <- tempfile(fileext = '.tif')
#' file.copy(system.file(package = 'cola', 'sampledata/sampleSR.tif'), intif2)
#' rasterizedPol2 <- burnShp(
#'   polPath = system.file(package = 'cola', 'sampledata/samplePolygon.shp'),
#'   burnval = 200,
#'   rastPath = intif2
#' )
#' if (FALSE) {
#'   plot(terra::rast(rasterizedPol2), main = 'Added: Same value for all the polygons')
#'}
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export

burnShp <- function(polPath, burnval = 'val2burn',
                    colu = FALSE,
                    rastPath, rastCRS = NA,  att = FALSE, lineBuffW = 1){
  # test <- burnShp(polDraw, burnval, rastPath, rastCRS)
  # rastPath <- '/data/temp/XZ2024041911393405file9c152374e9a2/in_edit_DJ2024041911410705file9c15429f450d.tif'
  # rast <-terra::rast(rastPath)
  # burnval = -10
  # (load(file = '/data/tempR/draw.RData')) # polDraw

  #if( burnval != 0 & is.numeric(burnval) & !is.na(burnval) ){

  #(polPath <- gsub(x = rastPath, '.tif$', '_pol.shp'))
  (rasterizedPath <- gsub(x = rastPath, '.tif$', '_sceadd.tif'))

  file.copy(rastPath, rasterizedPath, overwrite = TRUE)

  #load(file = '/data/temp/2lines.RData') # polDraw #load(file = '/data/temp/4geom.RData') # polDraw
  #str(polDraw) #polDraw$type # FeatureCollection

  # rt <- terra::rast(rastPath)
  # rastRes <- res(rt)

  if( is.na(rastCRS)){
    ## rastPath <- '/home/shiny/connecting-landscapes/docs/HS_size5_nd_squared.tif'
    #gi <- rgdal::GDALinfo(rastPath)
    #gi2 <- sf::gdal_crs(rastPath)
    #gi <- strsplit(x = gdalUtilities::gdalinfo(rastPath), '\n')
    #prj <- attr(x = gi, "projection")

    # prj <- terra::crs(rt, proj = TRUE)
    # (rastCRS <- st_crs(rt))

    # if(!is.na(prj)){
    #   pol2save@proj4string@projargs <- prj
    # }
    #ogr2ogr -f "ESRI Shapefile" -t_srs EPSG:NEW_EPSG_NUMBER -s_srs EPSG:OLD_EPSG_NUMBER output.shp input.shp
    #EPSG:4326
  }

  # polPath <- '/data/tempR//colaQMX2024101612582905//Aproj_ADB_FeasibilityAlignment.shp'
  # rasterizedPath <- '/data/tempR//colaQMX2024101612582905//in_edit_fixed_RKS2024101613001505_rasterized.tif'
  # att = TRUE; burnval = '200'

  if( colu ) {
    print(' Add vals -- column')
    err <- tryCatch(
      gdalUtilities::gdal_rasterize(
        src_datasource = polPath,
        at = att,
        dst_filename = rasterizedPath,
        add = TRUE,
        a = burnval) #as.numeric(burnval)
      , error = function(e) e$message)

  } else {
    print(' Add vals -- value')
    err <- tryCatch(
      gdalUtilities::gdal_rasterize(
        src_datasource = polPath,
        at = att,
        dst_filename = rasterizedPath,
        add = TRUE,
        burn = burnval) #as.numeric(burnval)
      , error = function(e) e$message)
  }

  #file.remove(rasterizedPath); file.copy(rastPath, rasterizedPath, overwrite = TRUE)
  # rasteri <- gdalUtils::gdal_rasterize(src_datasource = polPath, at = T,
  #                                      dst_filename = rastPath,
  #                                      add = TRUE, a = 'val2burn')
  # plot(raster(rastPath))
  # plot(raster(rasterizedPath), main = 'Rasterized')
  # plot(sf::read_sf(polPath), add = TRUE)
  # file.remove(rasterizedPath); file.copy(rastPath, rasterizedPath, overwrite = TRUE)

  return(rasterizedPath)
  # } else {
  #   return(NA)
  # }
}


#' @title  Replace pixel values based on polygons
#' @description Rasterize a polygon and sum it to an existing raster. Both layers need to be in the same projection.
#'  Not working on Windows at the moment.
#' @param polPath String. Location of the vector layer
#' @param burnval String. Value to burn. Can be a number or a attribute/column name
#' @param rastPath String. Location of the raster layer
#' @param colu Logical/String. Column with the numeric value to rasterize. if FALSE is ignored.
#' @param att Logical. Should be 'all-the-touched' pixels be considered? Default TRUE
#' @param att Logical. Should be 'all-the-touched' pixels be considered? Default TRUE
#' @param gdal Logical. Use GDAL to perform the rasterization? Default FALSE
#' @param rastCRS Logical. Use GDAL to perform the rasterization? Default FALSE
#' @import terra
#' @return Path of the resulting raster layer. Same as rastPath with the '_replaced ' suffix.
#' @examples
#' if (FALSE){
#' library(cola)
#' ibrary(terra)
#' usegdal <- ifelse(Sys.info()['sysname'] == 'Windows', FALSE, TRUE)
#' intif1 <- tempfile(fileext = '.tif')
#' file.copy(system.file(package = 'cola', 'sampledata/sampleSR.tif'), intif1)
#'
#' replacedPol1 <- replacePixels(
#'  polPath = system.file(package = 'cola', 'sampledata/samplePolygon.shp'),
#'  burnval = 'val2burn', colu = TRUE,
#'  gdal = usegdal,
#'  rastPath = intif1
#' )
#' plot(terra::rast(replacedPol1), main = 'Replaced: Different value per polygon')
#'
#' intif2 <- tempfile(fileext = '.tif')
#' file.copy(system.file(package = 'cola', 'sampledata/sampleSR.tif'), intif2)
#' replacedPol2 <- replacePixels(
#'  polPath = system.file(package = 'cola', 'sampledata/samplePolygon.shp'),
#'  burnval = 200,  gdal = usegdal,
#'  rastPath = intif2
#' )
#' plot(terra::rast(replacedPol2), main = 'Replaced: Same value for all the polygons')
#' }
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export

replacePixels <- function(polPath, burnval = 'val2burn', rastPath, colu = FALSE,
                          att = FALSE, rastCRS = NA, gdal = TRUE){

  #test <- replacePixels(polDraw, burnval, rastPath, rastCRS)

  # polPath <- '/data/tempR/colaBMJ2024101517341605/proj_ADB_FeasibilityAlignment.shp'
  # rastPath <- '/data/tempR/colaBMJ2024101517341605/in_edit_fixed_TKG2024101517383805.tif'
  # rastPath <- 'C:/cola/colaKAR2025110310475405/out_surface_RRA2025110310480805_rasterized.tif'
  # rasterizedPath <- NA
  # if(Sys.info()['sysname'] == 'Windows'){
  #   stop(' This function is not available in Windows yet')
  # } else{ }
  #if( burnval != 0 & is.numeric(burnval) & !is.na(burnval) ){
  ## Polygon to write
  #(polPath <- gsub(x = rastPath, '.tif$', '_pol.shp'))

  ## Raster with new features
  (rasterizedPath <- gsub(x = rastPath, '.tif$', '_scefeat.tif'))
  ## Raster to create
  (replacedPath <- gsub(x = rastPath, '.tif$', '_scerpld.tif'))

  rtp <- terra::rast(rastPath)
  # (rastRes <- res(rt))

  # rastPath <- '/data/tempR//colaZTL2024101522171205//in_edit_fixed_ILK2024101522172305.tif'
  suppressWarnings( gi <- gdalUtilities::gdalinfo(rastPath, quiet = TRUE))
  rastRes0 <- grep('Pixel Size', strsplit(gi, '\n')[[1]], value = TRUE)
  base::options(scipen = 999)
  (rastRes <- (strsplit(x = gsub(pattern = '.+\\(|\\)|-', '', rastRes0), ',')[[1]]))
  ts0 <- grep('Size is', strsplit(gi, '\n')[[1]], value = TRUE)
  (ts <- (strsplit(x = gsub(pattern = 'Size is | ', '', ts0), ',')[[1]]))
  base::options(scipen=0, digits=7)

  if( is.na(rastCRS)){
    #prj <- terra::crs(rt, proj = TRUE)
    #(rastCRS <- st_crs(rt))
  }

  # pol2Rast <- draws2Features(polDraw, distLineBuf = min(rastRes), rastCRS = rastCRS)
  # # pol2Rastx <- st_sf(data.frame(a = 1:length(pol2Rast), pol2Rast))
  # pol2Rastx <- st_as_sf( pol2Rast)
  # # plot(pol2Rastx, add = TRUE, border = 'blue', col = NA)
  #
  # pol2Rastx$val2burn <- as.numeric(burnval)
  # sf::st_write( obj = pol2Rastx, dsn = dirname(polPath),
  #               layer = tools::file_path_sans_ext(basename(polPath)),
  #               driver = 'ESRI Shapefile',
  #               append = FALSE,
  #               overwrite_layer = TRUE)


  ## Rasterize polygons
  rastExtent <- as.character(as.vector(terra::ext(rtp))[c('xmin', 'ymin', 'xmax', 'ymax')])

  # cat('--- GdalRasterize: \n ++ te:', rastExtent)
  # cat('\n ++ tr ', rastRes)
  # cat('\n ++ ts ', ts)
  # cat('\n ++ polPath ', polPath)
  # cat('\n ++ rasterizedPath ', rasterizedPath)
  # cat('\n ++ burnval ', burnval)
  if (colu){
    ## Use a column/attribute
    err <- tryCatch(
      gdalUtilities::gdal_rasterize(
        te = rastExtent, # -te <xmin> <ymin> <xmax> <ymax>
        #tr = rastRes,
        ts = ts, # c(terra::ncol(rt), terra::nrow(rt)), # <width> <height>
        src_datasource = polPath,
        at = att,
        init = 0,
        a_nodata = -999,
        dst_filename = rasterizedPath,
        add = FALSE,
        a = burnval) #as.numeric(burnval)
      , error = function(e) {
        print('Error rast pol for replacing');
        print(e);
        return(e)
      })

  } else{
    ## Use a single value
    err <- tryCatch(
      gdalUtilities::gdal_rasterize(
        te = rastExtent, # -te <xmin> <ymin> <xmax> <ymax>
        #tr = rastRes,
        ts = ts, # c(terra::ncol(rt), terra::nrow(rt)), # <width> <height>
        src_datasource = polPath,
        at = att,
        a_nodata = -999,
        init = 0,
        dst_filename = rasterizedPath,
        add = FALSE,
        burn = burnval) #as.numeric(burnval)
      , error = function(e) {print('Error rast pol for replacing'); print(e);e})
  }

  if (! file.exists(rasterizedPath) ){
    cat (' Error at rasterizing')
  } else {

    # rasterizedPath <- 'C:/cola/colaGLO2024121820390005/out_crk_EGL2024121820455305.tif'
    suppressWarnings( g2 <- gdalUtilities::gdalinfo(rasterizedPath, quiet = TRUE))
    # cat(g2)
    # rft <- rast(rasterizedPath); plot(rft)

    if (gdal){
      cat('--- Rasterizing with gdal_calc.py')
      # Use gdal calc in linux
      (cmdCalc <- paste0('gdal_calc.py --overwrite ',
                         ' -A ', rastPath, # original
                         ' -B ', rasterizedPath,
                         ' --calc "((B == 0 ) * A ) + ((B != 0 ) * B )"',
                         ' --outfile ', replacedPath))

      runCMD <- tryCatch(system(cmdCalc, intern = TRUE), error = function(e) NA)
    } else {
      cat('\n --- Rasterizing with terra\n')

      ## GDAL calc
      ## works on win> C:\Users\gonza>C:\Users\gonza\AppData\Local\r-miniconda\envs\cola\python.exe C:\Users\gonza\AppData\Local\r-miniconda\envs\cola\Scripts\gdal_calc.py --help


      # gdalCalc <- file.path(dirname(Sys.getenv('COLA_PYTHON_PATH')), 'Scripts', 'gdal_calc.py')
      # if (file.exists(gdalCalc)){
      #
      #   testFile <- gsub('\\\\', '/', paste0(tempfile(), '.tif'))
      #   (gc_cmd <- paste0(gdalCalc, ' -A ',
      #                     system.file(package = 'cola', 'sampledata/sampleTif.tif'),
      #                     ' --outfile=', testFile, ' --calc="(A*2)"' ))
      #   cat(gc_cmd)
      #
      #   out_gc <- (system(gc_cmd, intern = TRUE, show.output.on.console = TRUE))
      #
      #   (a <- system2(gc_cmd, timeout = 10, wait = TRUE))
      #   (b <- system(gc_cmd, timeout = 10, wait = TRUE, intern = TRUE))
      # }

      ## Run analysis on Windows
      # Use terra::rast

      # rastPath  <- '/data/tempR//colaRFY2024100813020705/out_surface_GZO2024100813024405_rasterized2replace.tif'
      # rasterizedPath <- '/data/tempR//colaRFY2024100813020705/out_surface_GZO2024100813024405_replaced.tif'
      # rastPath  <- 'C:/cola/colaKAR2025110310475405/out_surface_RRA2025110310480805_rasterized.tif'
      # rasterizedPath <- 'C:/cola/colaKAR2025110310475405/out_surface_RRA2025110310480805_rasterized_rasterized2replace.tif'

      A <- terra::rast(rastPath)
      B <- terra::rast(rasterizedPath)
      # plot(A)
      # plot(B, add = TRUE)
      # plot(B)

      newRast <- ((B == 0 | is.na(B)) * A ) + ((B != 0 | !is.na(B)) * B )
      # plot(newRast)

      terra::writeRaster(newRast, filename = replacedPath)
    }
  }

  if (file.exists(replacedPath) ){
    cat (' Correct rasterizing\n')
  } else {
    cat (' Error at rasterizing\n')
  }

  # plot(rast(rastPath))
  # plot(rast(rasterizedPath), main = 'Rasterized')
  # plot(sf::read_sf(polPath), add = TRUE, col = NA, border = 'red')
  # plot(rast(replacedPath), main = 'Replaced')
  # file.remove(rasterizedPath); file.copy(rastPath, rasterizedPath, overwrite = TRUE)

  return(replacedPath)

  #} else { return(NA) }
}

### Orig fitRaster2cola, cell size and nodata

#' @title  Fit rasters to CoLa formats
#' @description Adjust pixels to squared shape and assigns
#' @param inrasterpath String. Path of the input raster
#' @param outrasterpath String. Optional. Path of the fixed raster.If no provided will be
#' same as input with the prefix out_
#' @importFrom terra res
#' @importFrom raster raster extent
#' @return Path of the resulting raster layer. Will be same as input if no change was made
#' @examples
#' if (FALSE) {
#'     newRast <- fitRaster2cola(
#'           inrasterpath = system.file(package = 'cola', 'sampledata/sampleSR.tif'),
#'           outrasterpath = tempfile(fileext = '.tif'))
#'      }
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export
fitRaster2cola <- function(inrasterpath, outrasterpath = NULL){
  # setwd('/home/shiny')
  # inrasterpath = 'orig_tifs/size6.tif'
  # outrasterpath = 'size6.tif'
  # inrasterpath = '/data/tempR/colaELU2024080412561105//in_points_JLT2024080412564005.tif'
  # outrasterpath = '/data/tempR/colaELU2024080412561105//in_points_fixed_JLT2024080412564005.tif'

  inraster <- inrasterpath
  outraster <- outrasterpath

  outraster0 <- NA

  if( ! (file.exists(inraster) | is.na(inraster) | is.null(inraster)) ){
    stop( print(paste('  >>> Infile not found - ', inraster)))
  }

  if( is.null(outraster) ){
    outraster <- paste0(tools::file_path_sans_ext(inraster), 'out',
                        basename(tempfile()) ,'.tif')
  } else {
    if( !file.exists(inraster)){
      stop( print(paste('  >>> Outfile not found - ', inraster)))
    }
  }


  if (!isProjected(inraster)){
    print(' Raster MUST have proceted coordinate system. Please update your layer.')
    return(NA)
  } else {

    if( requireNamespace('gdalUtilities') ){
      # options(scipen = 999)
      # options(scipen = 9)

      gi <- utils::capture.output(gdalUtilities::gdalinfo(inraster))
      (nd0 <- as.numeric(gsub('^.+\\=', '', grep('NoData Value=', gi, value = TRUE))))
      if (length(nd0) == 0) { nd0 <- 0}
      nd <- (length(nd0) == 1) & (nd0 == -9999)
      if ( is.nan(nd0) | is.na(nd0)){ nd <- FALSE }

      pixsize0 <- unlist(strsplit(split = ',', gsub('Pixel Size = \\(|\\)', '',
                                                    grep('Pixel Size', gi, value = TRUE))))
      options(digits = max(nchar(pixsize0)))
      (pixsize <- abs(as.numeric(pixsize0 )))
      (ps <- (length(pixsize) == 2 & pixsize[1]==pixsize[2] ))

      #if( !( nd & ps ) ) {
      if( !( ps ) ) {
        gdalUtilities::gdalwarp(srcfile = inraster, dstfile = outraster,
                                # ot = 'Float64',
                                #srcband  = 1,
                                tr = rep(max(pixsize), 2)
                                #, dstnodata = -9999
        )
        outraster0 <- outraster
        # }
        # else if( nd & !ps ){
        #   cat ( ' \n Converting raster: Changing no data \n' )
        #   gdalUtilities::gdalwarp(srcfile = inraster, dstfile = outraster,
        #                           #srcband  = 1,
        #                           #srcnodata = nd0,
        #                           ot = 'Float64',
        #                           tr = rep(max(pixsize), 2)
        #                           )
        #   outraster0 <- outraster
        #
        # } else if (!nd & ps ){
        #   cat ( ' \n Converting raster: Changing no data \n' )
        #   gdalUtilities::gdalwarp(srcfile = inraster,
        #                           dstfile = outraster,
        #                           #b = 1,
        #                           ot = 'Float64'
        #                           #, srcnodata = nd0 ,
        #                           #dstnodata = -9999
        #   )
        #   outraster0 <- outraster
        # } else if (!ps ){
        #   cat ( '  Making pixel squared' )
        #   gdalUtilities::gdalwarp(srcfile = inraster,
        #                           dstfile = outraster,
        #                           #b = 1,
        #                           ot = 'Float64'
        #                           #, srcnodata = nd0 ,
        #                           #dstnodata = -9999
        #   )
        #   outraster0 <- outraster
      } else{
        outraster0 <- inraster
      }

    } else if(requireNamespace('raster')){
      # print(3)

      options(digits = 20)
      rx <- raster::raster(inraster)
      nd0 <- rx@file@nodatavalue
      if (length(nd0) == 0) { nd0 <- 0}
      nd0 <- nd0 == -9999

      (pixsize <- terra::res(rx))
      ps <- (length(pixsize) == 2 & pixsize[1]==pixsize[2] )
      if( !( nd & ps ) ) {
        templ <- raster::raster(  crs = rx@crs, res = rep(max(raster::res(rx)), 2), ext = raster::extent(rx))
        raster::resample(x = rx, y = templ, filename = outraster,
                         # NAflag = -9999,
                         overwrite = FALSE)
        outraster0 <- outraster
      } else{
        outraster0 <- inraster
      }
      # } else if(require('raster')){
      #     # print(3)
      #
      #     options(digits = 20)
      #     rx <- raster(inraster)
      #     nd <- rx@file@nodatavalue == -9999
      #
      #     (pixsize <- res(rx))
      #     ps <- (length(pixsize) == 2 & pixsize[1]==pixsize[2] )
      #     if( !( nd & ps ) ) {
      #       templ <- raster(  crs = rx@crs, res = rep(max(res(rx)), 2), ext = extent(rx))
      #       raster::resample(x = rx, y = templ, filename = outraster, NAflag = -9999, overwrite = FALSE)
      #       outraster0 <- outraster
      #     } else{
      #       outraster0 <- inraster
      #     }
      #   }
    }
    options(digits = 5)
    return(outraster0) # file path
  }
}




#' @title  Check if the raster layer is projected
#' @description Rasterize a polygon and sum it to an existing raster. Both layers need to be in the same projection.
#'  Not working on Windows at the moment.
#' @param rastPath String. Location of the raster layer
#' @param details Logical. Print the details? Defult FALSE
#' @import terra
#' @return Path of the resulting raster layer. Same as rastPath with the '_replaced ' suffix.
#' @examples
#' isProjected(system.file(package = 'cola', 'sampledata/sampleHS.tif'))
#'
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export

## Evals if the raster is GEO or PROJ -----
isProjected <- function(rastPath, details = FALSE){
  #rastPath = 'C:/temp/cola/colaRKW2024081218272505//in_points_CHL2024081218292405.tif'

  # cat(' +++ Evaluaring if is proj: ', rastPath, '\n')

  if (requireNamespace('gdalUtilities')){
    gi <- gdalUtilities::gdalinfo(rastPath, quiet = TRUE)
    #gi <- capture.output(gdalUtilities::gdalinfo(rastPath))

    if (details){
      print(gi)
    }
    g2 <- strsplit(x = gi, split = '\n')[[1]]
    (isProj <- (length( grep('^GEOGCRS', g2) ) == 0) & any( grep('PROJCRS', g2) ))
  } else{
    isGEO <- terra::is.lonlat(rastPath);
    (isProj <- !isGEO)
  }
  return(isProj)
}



#' @title  Compile TIFS from path and pattern
#' @description Compile tifs from a path and pattern, specially from cola::batch_lczB( )
#' @param pathh String. Folder path
#' @param patt String. Pattern
#' @param outt String. TIF path
#' @param del0 Logical. Replace 0 by NA. Default TRUE
#' @param ow Logical. Overwrite? Default TRUE
#' @import terra
#' @importFrom terra rast app writeRaster
#' @return Path of the resulting raster layer. Will be same as input if no change was made
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export
compileTifs <- function(pathh, patt, outt, del0 = TRUE, ow = TRUE){
  # (tifs = list.files(path = '/scratch/ig299/', pattern = 'rsv2.+tif', full.names = TRUE))
  (tifs = list.files(path = pathh, pattern = patt, full.names = TRUE))
  stk <- terra::rast(tifs)
  if(del0){
    r <- terra::app(stk, 'sum')
    r[r[] == 0] <- NA
    terra::writeRaster(r, filename = outt, overwrite = ow)
  } else {
    sumstk <- terra::app(stk, 'sum', filename = outt, overwrite = ow)
  }
}


#' @title  Create and submit BASH task for second part of Zarr FLCC
#' @description Only runs on Linux cluster.
#' Create and submit BASH task for second part of Zarr FLCC. Takes the number of the
#' resulting order csv file (number of pairs FLCC to run) and divide it by the nBatches, creating
#' different bash files for lcc_hpc2_zarr.py. Each bash file is intended to create a raster tif
#' with the name "[outFolder]/[prefTif]_[pref]_[i].tif"
#' @param py String. Python executable location
#' @param src String. Python script location
#' @param nBatches Integer. Number of batches.
#' @param shFolder String. Path where to save the sh.
#' @param shFolder String. Path where to save the logs.
#' @param outFolder String. Path where to save tif file
#' @param logFolder String. Path where to save jobs logs
#' @param pref String. Prefix name to incluide into job, log, and tif file.
#' @param prefTif String. Out TIF prefix. Default is 'out_lczB'. Usefull to sum all layers with cola::compileTifs( )
#' @param sr String. Full path to surface resistance raster layer
#' @param smt Integer. Smooth as lcc_py( )
#' @param tole Integer. Tolerance as lcc_py( )
#' @param dzarr String. Full path to distance zarr file/folder.
#' @param idcsv String. Full path to nodes ids csv file.
#' @param ordcsv String. Full path to pairs order csv file
#' @param hours Integer. Hours assigned to the task in the cluster
#' @param ncores Integer. Number of cores assigned to the task in the cluster
#' @param ramGB Integer. RAM in GB assigned to the task in the cluster
#' @param RUN Logical. Submit the sh job? If FALSE, only creates sh file. If TRUE, only runs if out tif file not exists.
#' @return Path of the resulting raster layer. Will be same as input if no change was made
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export

batch_lczB <- function(nBatches = 10, shFolder, logFolder, outFolder, RUN = FALSE,
                       pref, prefTif = 'outlczB',
                       py = Sys.getenv("COLA_PYTHON_PATH"),
                       # py = '/home/ig299/.conda/envs/cola/bin/python',
                       #src = '/home/ig299/cola/inst/python/lcc_hpc2_zarr.py',
                       src = system.file(package = 'cola', 'python/lcc_hpc2_zarr.py'),
                       sr,  dzarr, smt = 0, tole = 0,
                       ncores, ordcsv, idcsv, ramGB, hours){
  # (ocsv <- '/scratch/ig299/kuching/temp/asian_palm_civet_i5.csv')
  cat('\n\n--  This only works on linux cluster -- \n\n')
  if ( ! all( unlist(sapply(c(dzarr, ordcsv, idcsv), file.exists)))  ){
    stop(' Some files not existing')
  }
  (maxi <- as.numeric(system(paste0('cat ', ordcsv, ' | wc -l'), intern = TRUE)))
  cat ( '   Max rows: ', maxi, '\n')
  (bsize = as.numeric(ceiling(maxi/nBatches))) #74918
  for (i in 1:(nBatches)){
    # i = 1
    out_bsh <- paste0(shFolder, '/', pref, '_',i,'.sh')
    (ei <- i*bsize);
    (si <- ei-bsize)
    (ei <-  min(maxi,ei))

    # if (ei >= maxi){ cat(" - Last batch \n"); (ei <-  maxi); break }
    outtif <- paste0(outFolder, '/', prefTif ,'_', pref, '_', i, '.tif')
    jb <- paste0('#!/bin/bash\n#SBATCH --job-name=',pref,'_', i, '\n#SBATCH --output=',
                 logFolder, '/', pref,'_', i, '_%A.log\n#SBATCH --time=',hours,
                 ':00:00\n#SBATCH --partition=core\n#SBATCH --cpus-per-task=',
                 ncores,'\n#SBATCH --mem ', ramGB, '000\nsrun ',
                 py,' ', src ,' ', sr ,' ', outtif, ' ', dzarr, ' ', smt, ' ', tole, ' ', ncores, ' None ',
                 ordcsv, ' ', idcsv,' ', si,' ', ei,'\n\n')
    # cat(jb)
    base::writeLines(text = jb, con = out_bsh)

    if ( RUN & !file.exists(outtif)) {
      cat('\t', si,ei, out_bsh ,'\n', sep = ' ')
      system(paste0('sbatch ', out_bsh))
    }
  }
}



## CoLa 2 -------------------------

#' @title Upload local point layer to EE assets
#' @description Use local points file and submit an upload task to EE
#' @param py String. Python executable location. No spaces allowed
#' @param pyscript String. Python script location. No spaces allowed
#' @param ee_project String. Google Earth Engine project or username
#' @param point_path String. Local path of the point layer
#' @param presence_col String. Column containing the presences [1] and absences [0]
#' @param ee_layer String. EE layer to be created. Use the full EE path
#' @param num_abs String. Number of total absences or percentage of presences in the dataset. Could be 50, or 100[percent symbol] for using the same amount of point in the layer
#' @param abs_meth String. If num_abs different to 0 or 0[percent symbol], method to calculate the absences
#' @param block_size Float. Block size in meters to create the absences
#' @param show_cml Logical. Print the back-end command line? Default TRUE
#' @param show_result Logical. Print the command line result? Default TRUE
#' @param dry_run Logical. Only create the command line and not run it. Default FALSE
#' @return List with log slot. Folder with resulting assets in GEE are created in OUTPUT_FOLDER "[GEE_ASSETS]/[MODEL_ID]_prediction_[TARGET_YEAR]"
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export

localPoints2ee_py <- function(
    py = Sys.getenv("COLA_PYTHON_PATH"),
    pyscript = system.file(package = 'cola', 'ee/cml_uploadFeature.py'),
    ee_project,
    point_path,
    ee_layer,
    presence_col = NULL,
    num_abs = 0,
    abs_meth = 'background',
    block_size = NULL,
    show_cml = TRUE, show_result = TRUE,
    dry_run = FALSE){

  if( !file.exists(py)){
    stop('Python not found')
  }
  if( !file.exists(pyscript)){
    stop('Script not found')
  }

  ### Create CMD
  aargs <- na.omit(c(
    cola::adaptFilePath(pyscript),
    '--ee_project', ee_project,
    '--point_path', cola::adaptFilePath(point_path),
    '--ee_layer', ee_layer,
    if (!is.null(presence_col)) c('--presence_col', presence_col),
    '--number_abs', num_abs,
    '--abs_method',  abs_meth,
    if(!is.null(block_size)) c('--block_size', block_size)
  ))

  (cmd_ <- paste0(
    adaptFilePath(py), ' ', paste(aargs, collapse = ' '), collapse = ''))

  cat('\n\n ==== CoLa START ', paste(rep('=', 40), collapse = ''), '\n')

  cat('\n   - CoLa2 Feature upload  - \n  Uploading points as: ', ee_layer, ' \n', sep = '')

  if (show_cml | dry_run){
    cat('\n\t CMD Raster export: \n')
    cat(cmd_ <- gsub(fixed = TRUE, '\\', '/', cmd_))
    cat('\n\n  Check the progress of the tasks in: \n    https://code.earthengine.google.com/#\n\n')
  }

  if (!dry_run){
    argss <-  c('-u',  aargs)
    (intCMD <- catandcapt( adaptFilePath(py), argss,
                           docat = show_result) )

  } else {
    intCMD <- 'Dry run. Only the system command is shown. Use dry_run = FALSE for executing the function'
  }
  # cat('\n\n ==== CoLa START ', paste(rep('=', 40), collapse = ''), '\n')
  cat(' ==== CoLa END   ', paste(rep('=', 40), collapse = ''), '\n')

  return( list(log = paste0("", intCMD), cmd = cmd_ ) )
}


## Native resolution (m) of each SDM predictor source; the scripts default
## --scale to it. Must match SOURCES in predictors.py.
.sdm_native_scale <- c(modis = 250, hls_l30 = 30, hls_s30 = 30, embed = 10)

## GEE folder tag the scripts use, e.g. 'modis_250m' (predictors.source_tag)
.sdm_tag <- function(predictor_source, scale = NULL){
  if (is.null(scale) || identical(as.character(scale), '')) {
    scale <- .sdm_native_scale[[predictor_source]]
  }
  paste0(predictor_source, '_', scale, 'm')
}

## Arguments the SDM scripts no longer take (scaleosdm_gee, Oct 2026). The
## wrappers still accept them so existing calls keep working; any value given
## is reported and not passed on.
.sdm_unused <- function(...){
  given <- Filter(function(x) !is.null(x), list(...))
  if (length(given)) {
    cat('\n  Note: no longer used by the SDM scripts, ignored: ',
        paste(names(given), collapse = ', '), '\n', sep = '')
  }
}

#' @title SDM MODIS Export Pipeline
#' @description OPTIONAL step. Exports gap-filled MODIS NDVI/EVI metric tiles
#' as EE assets for sdm_prediction_py(use_exported_metrics = TRUE). Prediction
#' computes the same metrics in memory by default; exporting first is cheaper
#' only when two or more models map the same species and year.
#' @param py String. Python executable location. No spaces allowed.
#' @param pyscript String. Python script location. No spaces allowed.
#' @param ee_project String. Google Earth Engine project or username
#' @param species String. Species name, used a prefix label of folders and layers
#' @param target_year Integer. Year to project the prediction.
#' @param stage String. Desired output. Needs to run in this  order: 'export_annual' is first step,
#'  'gap_fill' second, and 'reduce_to_metrics' the last.
#' @param run_mode String. Mode of running. 'test' for trying functionality or 'full', default for actual execution
#' @param max_concurrent Integer. Default is 3.
#' @param gap_years Integer. Prior years used for gap-fill; should match extraction. Default is 2.
#' @param scale Integer. Pixel size in metres. Default is 250 (MODIS native)
#' @param tile_degrees Numeric. Tile size in degrees; must match prediction. 0 chooses it
#' from the scale (2 at 250 m). Default is 2
#' @param gee_assets String. EE path to the root assets folder
#' @param range_asset String. EE path for the feature collection with the spatial extent
#' @param estimate_only Logical. Only print the cost estimate. Default FALSE
#' @param keep_intermediate Logical. Keep the annual, merged and gap-filled assets in
#' [BASE_FOLDER]/temp instead of deleting each once used (uses GEE storage). Default FALSE
#' @param working_dir String. Local folder for the EECU log
#' (eecu_export_[SPECIES]_modis_[SCALE]m_[TARGET_YEAR].csv, each task's measured cost).
#' NULL writes it to R's working directory. Skip spaces.
#' @param min_year,max_year,crs No longer used (CRS is fixed to EPSG:4326; years
#' are checked against the data coverage). Accepted and ignored.
#' @param show_cml Logical. Print the back-end command line? Default TRUE
#' @param show_result Logical. Print the command line result? Default TRUE
#' @param dry_run Logical. Only create the command line and not run it. Default FALSE
#' @return List with log slot. Creates multiband assets per tile and year in the GEE folders:
#' BASE_FOLDER    = "[GEE_ASSETS]/[SPECIES]_SDM_modis_[SCALE]m_[TARGET_YEAR]"
#' TEMP_FOLDER    = "[BASE_FOLDER]/temp"
#' METRICS_FOLDER = "[BASE_FOLDER]/metrics"
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export

sdm_modis_export_py <- function(py = Sys.getenv("COLA_PYTHON_PATH"),
                         pyscript = system.file(package = 'cola', 'ee/sat_ts_fusion/fusion/sdm_modis_export.py'),
                         ee_project, species, target_year,
                         scale = 250,
                         stage = '', # ['export_annual', 'gap_fill', 'reduce_to_metrics']
                         run_mode = 'full', # test or full
                         max_concurrent = 3,
                         gap_years = 2,
                         tile_degrees = 2,
                         gee_assets,
                         range_asset,
                         estimate_only = FALSE,
                         keep_intermediate = FALSE,
                         working_dir = NULL,
                         min_year = NULL, max_year = NULL, crs = NULL,
                         show_cml = TRUE, show_result = TRUE,
                         dry_run = FALSE){

  if( !file.exists(py)){
    stop('Python not found')
  }
  if( !file.exists(pyscript)){
    stop('Script not found')
  }

  if( !run_mode %in% c('test', 'full')){
    stop('Not valid method. It must be test or full')
  }
  if( !stage %in% c('export_annual', 'gap_fill', 'reduce_to_metrics')){
    stop('Not valid method. It must be export_annual, gap_fill,  or reduce_to_metrics')
  }

  aargs <- c('--ee_project', ee_project,
             '--species', species,
             '--target_year', target_year,
             '--stage', stage,
             '--run_mode', run_mode,
             '--max_concurrent', max_concurrent,
             '--gap_years', gap_years,
             '--scale', scale,
             '--tile_degrees', tile_degrees,
             '--gee_assets', gee_assets,
             '--range_asset', range_asset,
             if (isTRUE(estimate_only)) '--estimate_only',
             if (isTRUE(keep_intermediate)) '--keep_intermediate',
             if (!is.null(working_dir)) c('--working_dir', working_dir))

  ### Create CMD
  (cmd_ <- paste0(quotepath(py), ' ', quotepath(pyscript), ' ',
                  paste0(aargs, collapse = ' '), collapse = ''))

  cat('\n\n ==== CoLa START ', paste(rep('=', 40), collapse = ''), '\n')
  .sdm_unused(min_year = min_year, max_year = max_year, crs = crs)

  base_folder <- paste0(gee_assets, '/', species, '_SDM_', .sdm_tag('modis', scale), '_', target_year)
  cat('\n   - CoLa2 Covariates imagery export - \n\t Creating GEE results in: \n',
      '  [GEE_ASSETS]/[SPECIES]_SDM_modis_[SCALE]m_[TARGET_YEAR] \n  ',
      base_folder, '\n',
      ' The assets will be named as: tile_{LON}_{LAT}_y{TARGET-YEAR}_annual \n', sep = '')

  if (show_cml | dry_run){
    cat('\n\tCMD sdm MODIS (', stage, '-', run_mode ,'): \n')
    cat(cmd_ <- gsub(fixed = TRUE, '\\', '/', cmd_))
    cat('\n\n  Check the progress of the tasks in: \n    https://code.earthengine.google.com/#\n\n')
  }

  if (!dry_run){
    argss <- c('-u', quotepath(pyscript), aargs)
    (intCMD <- catandcapt(quotepath(py), argss, docat = show_result))

  } else {
    intCMD <- 'Dry run. Only the system command is shown. Use dry_run = FALSE for executing the function'
  }
  cat(' ==== CoLa END   ', paste(rep('=', 40), collapse = ''), '\n')

  ##++
  return( list(log = paste0("", intCMD), cmd = cmd_ ) )
}

#' @title SDM Predictor Extraction
#' @description Extracts predictor variables at species occurrence locations
#' from one imagery source (MODIS, HLS L30/S30 or Satellite Embeddings) plus
#' static layers. All outputs are named after SPECIES, source/scale and
#' MODEL_ID so multiple runs never overwrite each other. Stops before any task
#' if occurrence years fall outside the source's coverage.
#' Usage:    python sdm_extraction.py --species puma --model_id puma_modis_m2
#'  --run_mode full [--predictor_source modis] [--scale 250] ...
#' @param py String. Python executable location. No spaces allowed.
#' @param pyscript String. Python script location. No spaces allowed.
#' @param ee_project String. Google Earth Engine project or username
#' @param species String. Species name, e.g. puma
#' @param model_id String. Unique model run ID, e.g. puma_modis_m2
#' @param working_dir String. Local folder for the resume log
#' @param run_mode String. Execution mode, 'single', 'full', 'resume'
#' @param batch_year Integer. Year for single-batch test run
#' @param batch_num Integer. Batch number for single-batch test run
#' @param batch_size Integer. Points per batch. Default is 25
#' @param max_concurrent Integer. Max concurrent GEE tasks. Default is 3.
#' @param occurrence_asset String. GEE asset path for occurrence points.
#' Default: [GEE_ASSETS]/[SPECIES]_occurrences_batched
#' @param column_train String. Column with the presence/absence [0-1] values.
#' Only this column and year are kept from the occurrence asset. Default 'presence'
#' @param gee_assets String. Root GEE assets folder (no trailing slash).
#' @param predictor_source String. 'modis' (250 m, 2001+), 'hls_l30' (30 m),
#' 'hls_s30' (30 m) or 'embed' (10 m, 2017+). Default 'modis'
#' @param scale Integer. Analysis scale in metres; NULL for the source's native
#' resolution. Can only be coarser than native. Must match fitting.
#' @param gap_years Integer. Prior years used for gap-fill. Default is 2.
#' @param estimate_only Logical. Only print the cost estimate. Default FALSE
#' @param target_scale Old name for scale, used when scale is NULL.
#' @param min_year,max_year,point_buffer No longer used (years are checked
#' against the source's coverage; the buffer follows the largest kernel).
#' Accepted and ignored.
#' @param show_cml Logical. Print the back-end command line? Default TRUE
#' @param show_result Logical. Print the command line result? Default TRUE
#' @param dry_run Logical. Only create the command line and not run it. Default FALSE
#' @return List with log slots. In GEE will create this folder: [GEE_ASSETS]/[SPECIES]_SDM_[SOURCE]_[SCALE]m_exports_[MODEL-ID]
#'  The assets will be named as: SDM_[SOURCE]_[SPECIES]_[YEAR]_b01
#'  The local log file is saved here: [WORKING_DIR]/completed_batches_[SPECIES]_[SOURCE]_[SCALE]m_[MODEL_ID].txt
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export

sdm_extract_py <- function(
    py = Sys.getenv("COLA_PYTHON_PATH"),
    pyscript = system.file(package = 'cola', 'ee/sat_ts_fusion/fusion/sdm_extraction.py'),
    ee_project, species,
    model_id,
    working_dir,
    run_mode = 'single', # 'single', 'full', 'resume'
    batch_year = 2015,
    batch_num = 1,
    max_concurrent = 3,
    batch_size = 25,
    occurrence_asset,
    column_train = 'presence',
    gee_assets,
    predictor_source = 'modis', scale = NULL,
    gap_years = 2,
    estimate_only = FALSE,
    target_scale = NULL,
    min_year = NULL, max_year = NULL, point_buffer = NULL,
    show_cml = TRUE, show_result = TRUE,
    dry_run = FALSE){

  if( ! file.exists(py) ){
    stop('Python not found')
  }
  if( ! file.exists(pyscript) ){
    stop('Script not found')
  }

  if( ! run_mode %in% c('single', 'full', 'resume')){
    stop('Not valid method. It must be single, resume or full')
  }
  if( ! predictor_source %in% names(.sdm_native_scale)){
    stop('Not valid predictor_source. It must be one of: ',
         paste(names(.sdm_native_scale), collapse = ', '))
  }
  if (is.null(scale)) scale <- target_scale

  ## Fix working directory
  working_dir <- cola::quotepath(working_dir)
  if (!dir.exists(working_dir)){
    dir.create( working_dir, recursive = TRUE )
  }


  ### Create CMD

  cat('\n\n ==== CoLa START ', paste(rep('=', 40), collapse = ''), '\n')
  .sdm_unused(min_year = min_year, max_year = max_year, point_buffer = point_buffer)

  tag <- .sdm_tag(predictor_source, scale)
  cat('\n   - CoLa2 Covariates + points extract - \n\t Creating GEE results in: \n',
      '\t [GEE_ASSETS]/[SPECIES]_SDM_[SOURCE]_[SCALE]m_exports_[MODEL-ID] \n\t',
      gee_assets,'/', species, '_SDM_', tag, '_exports_', model_id, '\n\t',
      ' The assets will be named as: SDM_', toupper(predictor_source), '_[SPECIES]_[YEAR]_b01 \n',
      ' The local log file is saved here: [WORKING_DIR]/completed_batches_[SPECIES]_[SOURCE]_[SCALE]m_[MODEL_ID].txt \n',
      '       ', working_dir, '/completed_batches_', species, '_', tag, '_', model_id, '.txt \n',
      sep = '')

  aargs <- c('--ee_project', ee_project,
    '--species', species,
    '--model_id', model_id,
    '--working_dir', working_dir,
    '--run_mode', run_mode,
    '--batch_year', batch_year,
    '--batch_num', batch_num,
    '--batch_size', batch_size,
    '--max_concurrent', max_concurrent,
    '--occurrence_asset', occurrence_asset,
    '--column_train', column_train,
    '--gee_assets', gee_assets,
    '--predictor_source', predictor_source,
    if (!is.null(scale)) c('--scale', scale),
    '--gap_years', gap_years,
    if (isTRUE(estimate_only)) '--estimate_only')

    (cmd_ <- paste0(quotepath(py), ' ', quotepath(pyscript), ' ',
                   paste0(aargs, collapse = ' ' ), collapse = '' ) )

  if (show_cml | dry_run){
  cat('\n\tCMD SDM extraction (', run_mode,'): \n')
    cat('\n', cmd_, '\n')
    cat('\n\n  Check the progress of the tasks in: \n    https://code.earthengine.google.com/#\n\n')
  }

  if (!dry_run){
      argss <- c('-u', quotepath(pyscript), aargs)
    (intCMD <- catandcapt(quotepath(py), argss, docat = show_result))
  } else {
    intCMD <- 'Dry run. Only the system command is shown. Use dry_run = FALSE for executing the function'
  }
  cat(' ==== CoLa END   ', paste(rep('=', 40), collapse = ''), '\n')

  # projects/gonzalezivan/assets/cola2/A1_SDM_modis_250m_exports_A1m1
  return( list(log = intCMD, cmd = cmd_,
               result = paste0("EE files created in '",
                               gee_assets,"/",
                               species , "_SDM_",predictor_source, "_",
                               scale , "m_exports" , model_id,
                               "' . " ) ) )
}



#' @title SDM RF Model Fitting Pipeline
#' @description All outputs named after MODEL_ID — multiple runs never overwrite each other.
#' Usage: python sdm_model_fitting.py --species species --model_id speciesmodid
#       --working_dir C:/Users/.../...
#       [--ee_project geersprocessing] [--mode binary] ...
#' @param py String. Python executable location. No spaces allowed.
#' @param pyscript String. Python script location. No spaces allowed.
#' @param ee_project String. Google Earth Engine project or username
#' @param species String. Species name, e.g. puma
#' @param model_id String. Unique model run ID, e.g. puma_modis_m2
#' @param modex String. One option between 'binary', 'regression', 'multiclass'. Default is 'binary'
#' @param target_col String. Column with the absence/presence values, 0 and 1. Default is 'presence'
#' @param gee_assets String. Root GEE assets folder (no trailing slash)
#' @param working_dir String. Local working directory for model outputs. Skip spcaces.
#' @param local_csv String. Path to local training CSV to skip EE asset loading.
#' Default: [WORKING_DIR]/[MODEL_ID]_training.csv'
#' @param predictor_source String. Must match extraction. Default 'modis'
#' @param scale Integer. Must match extraction; NULL for the source's native resolution.
#' @param imp_thresh Float. Relative importance threshold for feature pruning. Default is 0.10
#' @param categorical_threshold Integer. Max unique values to treat a variable as categorical. Default is 20
#' @param cv_folds Integer. Folds for spatially blocked cross-validation of the final model
#' (reporting only; 0 skips it, and then held-out importance too). Default 5
#' @param cv_block_km Numeric. Block size (km) for the near-data blocked CV. Default 100;
#' fitting warns if the CV residuals stay spatially correlated beyond it
#' @param range_asset String. EE path of the polygon the model will map (pass the same
#' one as to sdm_prediction_py()). Used for a second, map-representative blocked CV
#' whose block size matches how far map locations are from training points. NULL uses
#' [GEE_ASSETS]/[SPECIES]_iucn_range; if that does not exist the step is skipped.
#' @param nested_cv Logical. Also run nested blocked CV, which re-runs variable selection
#' inside each fold: the honest accuracy estimate, but fitting takes about cv_folds times
#' longer. Reporting only. Default FALSE
#' @param cost_tiebreak Logical. Among highly correlated candidate predictors keep the one
#' cheapest to predict in GEE (MODIS: finer kernel scales). FALSE reproduces models fitted
#' before 2026-11-30. Default TRUE
#' @param show_cml Logical. Print the back-end command line? Default TRUE
#' @param show_result Logical. Print the command line result? Default TRUE
#' @param dry_run Logical. Only create the command line and not run it. Default FALSE
#' @param overwrite Logical. Replace this model's existing outputs (GEE classifier,
#' strings and features assets; local .pkl/.csv). If FALSE and any exist, fitting stops
#' at the start. Default FALSE
#' @return List with log slot. In Google Earth Engine these assets are created:
#' GEE_CLASSIFIER_ID = f'[GEE_ASSETS]/[MODEL_ID]_RF_classifier'
#' GEE_STRINGS_ID    = f'[GEE_ASSETS]/[MODEL_ID]_RF_classifier_strings'
#' GEE_FEATURES_ID   = f'[GEE_ASSETS]/[MODEL_ID]_selected_features'
#' These files are written locally:
#' OUTPUT_MODEL    = [WORKING_DIR]/[MODEL_ID]_rf_final.pkl
#' OUTPUT_FEATURES = [WORKING_DIR]/[MODEL_ID]_selected_features.csv
#' OUTPUT_SIZING   = [WORKING_DIR]/[MODEL_ID]_rf_sizing.csv
#' OUTPUT_SUMMARY  = [WORKING_DIR]/[MODEL_ID]_rf_summary.csv
#' OUTPUT_IMPORTANCE = [WORKING_DIR]/[MODEL_ID]_rf_importance.csv (one row per predictor:
#'   readable label, unit, theme, held-out importance share, effect shape)
#' OUTPUT_IMP_GROUPS = [WORKING_DIR]/[MODEL_ID]_importance_groups.csv (by theme, scale, variable)
#' OUTPUT_ALE      = [WORKING_DIR]/[MODEL_ID]_ale.csv and _ale.png (effect curves)
#' OUTPUT_CV       = [WORKING_DIR]/[MODEL_ID]_cv_predictions.csv (train/test folds and
#'   held-out predictions, near-data and map-representative)
#' OUTPUT_NESTED_FEATURES = [WORKING_DIR]/[MODEL_ID]_nested_cv_features.csv (nested_cv only)
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export

sdm_model_fitting_py <- function(
    py = Sys.getenv("COLA_PYTHON_PATH"),
    pyscript = system.file(package = 'cola', 'ee/sat_ts_fusion/fusion/sdm_model_fitting.py'),
    ee_project,
    species,
    model_id,
    gee_assets,
    working_dir,
    local_csv = NULL,
    modex = 'binary',
    target_col = 'presence',
    predictor_source = 'modis',
    scale = NULL,
    imp_thresh = 0.1,
    categorical_threshold = 20,
    cv_folds = 5,
    cv_block_km = 100,
    range_asset = NULL,
    nested_cv = FALSE,
    cost_tiebreak = TRUE,
    overwrite = FALSE,
    show_cml = TRUE, show_result = TRUE,
    dry_run = FALSE){

  if( !file.exists(py)){
    stop('Python not found')
  }
  if( !file.exists(pyscript)){
    stop('Script not found')
  }
  if( !modex %in% c('binary', 'regression', 'multiclass')){
    stop("Not valid method. It must be s'binary', 'regression', or 'multiclass'")
  }

  aargs <- c('--ee_project', ee_project,
    '--species', species,
    '--model_id', model_id,
    '--mode', modex,
    '--target_col', target_col,
    '--gee_assets', gee_assets,
    '--working_dir', working_dir,
    if (!is.null(local_csv)) c('--local_csv', local_csv),
    '--predictor_source', predictor_source,
    if (!is.null(scale)) c('--scale', scale),
    '--imp_thresh', imp_thresh,
    '--categorical_threshold', categorical_threshold,
    '--cv_folds', cv_folds,
    '--cv_block_km', cv_block_km,
    if (!is.null(range_asset)) c('--range_asset', range_asset),
    if (isTRUE(nested_cv)) '--nested_cv',
    if (!isTRUE(cost_tiebreak)) '--no_cost_tiebreak',
    if (isTRUE(overwrite)) '--overwrite'
  )

  (cmd_ <- paste0(
    quotepath(py), ' ', quotepath(pyscript),' ',
    paste0(aargs, collapse = ' '),
    collapse = '' ) )

    # GEE_CLASSIFIER_ID = f'[GEE_ASSETS]/[MODEL_ID]_RF_classifier
    # GEE_STRINGS_ID    = f'[GEE_ASSETS]/[MODEL_ID]_RF_classifier_strings
    # GEE_FEATURES_ID   = f'[GEE_ASSETS]/[MODEL_ID]_selected_features
    # These files are written locally:
  cat('\n\n ==== CoLa START ', paste(rep('=', 40), collapse = ''), '\n')

  cat('\n   - CoLa2 Model fitting - \n\t  Creating local results in [WORKING_DIR] - ', working_dir ,' \n   Files are:  ',
      model_id, '_rf_final.pkl, ', model_id, '_selected_features.csv, ',
      model_id, '_rf_sizing.csv,  ', model_id, '_rf_summary.csv \n', sep = '')

  cat('\n Creating GEE results in [GEE_ASSETS] - ', gee_assets ,' \n  Assets are:  ',
      model_id, '_RF_classifier, ', model_id, '_RF_classifier_strings, ',
      model_id, '_selected_features \n\n', sep = '')


  if (show_cml | dry_run){
    ### Create CMD
    cat('\n\t CMD SDM model fitting: \n')
    cat(cmd_ <- gsub(fixed = TRUE, '\\', '/', cmd_))
    cat('\n\n  Check the progress of the tasks in: \n    https://code.earthengine.google.com/#\n\n')
  }

  if ( !dry_run ){
    # print('ARGS')
    # print(argss)
    argss <- c('-u', quotepath(pyscript), aargs )
    (intCMD <- catandcapt( quotepath(py), argss, docat = show_result, log_file = NULL) )
  } else {
    intCMD <- 'Dry run. Only the system command is shown. Use dry_run = FALSE for executing the function'
  }
  cat(' ==== CoLa END   ', paste(rep('=', 40), collapse = ''), '\n')

  # Local outputs:
  #   C:/cola/cola2/A1m1\A1m1_rf_final.pkl
  #   C:/cola/cola2/A1m1\A1m1_selected_features.csv
  #   C:/cola/cola2/A1m1\A1m1_rf_summary.csv
  #
  # GEE outputs:
  #   projects/gonzalezivan/assets/cola2/A1m1_RF_classifier
  #   projects/gonzalezivan/assets/cola2/A1m1_RF_classifier_strings
  #   projects/gonzalezivan/assets/cola2/A1m1_selected_features

  return( list(log = paste0("", intCMD), cmd = cmd_ ,
          result = paste0('')) )
}



#' @title SDM wall-to-wall prediction script
#' @description Applies a pre-trained RF classifier tile by tile to produce a
#' wall-to-wall habitat suitability map. The predictor source and scale are
#' read from the model (MODEL_ID); predictors are built with the same code as
#' extraction. Imagery metrics are computed in memory unless
#' use_exported_metrics = TRUE, which reads the MODIS metric tiles from
#' sdm_modis_export_py() (MODIS models only).
#' Usage:
#'   python sdm_wall_to_wall.py --species puma --model_id puma_modis_m2 \
#'   --target_year 2025 [--run_mode full] [--ee_project geersprocessing] ...
#'
#' This function requires the classifier from sdm_model_fitting_py( ), and the
#' metrics from sdm_modis_export_py( ) only with use_exported_metrics = TRUE.
#'
#' @param py String. Python executable location. No spaces allowed.
#' @param pyscript String. Python script location. No spaces allowed.
#' @param ee_project String. Google Earth Engine project or username
#' @param species String. Species name, e.g. puma
#' @param model_id String. Unique model run ID, e.g. puma_modis_m2
#' @param target_year Integer. Year to map
#' @param run_mode String. Execution mode, 'test', 'full'
#' @param max_concurrent Integer. Max concurrent GEE batch tasks. Leave headroom for other work (default 3).
#' @param tile_degrees Numeric. Tile size in degrees; must match the export when
#' use_exported_metrics = TRUE. NULL or 0 chooses it from the model's scale.
#' @param gee_assets String. EE path to the root assets folder
#' @param range_asset String. EE path for the feature collection with the spatial extent
#' @param use_exported_metrics Logical. Read exported MODIS metric tiles instead
#' of computing them in memory. Default FALSE
#' @param estimate_only Logical. Only print the cost estimate. Default FALSE
#' @param working_dir String. Local folder for the EECU log
#' (eecu_prediction_[MODEL_ID]_[TARGET_YEAR].csv, each task's measured cost).
#' NULL writes it to R's working directory. Skip spaces.
#' @param crs,scale,min_year,max_year No longer used (source and scale come from
#' the model; CRS is fixed). Accepted and ignored.
#' @param gee_plot_code Logical. Print the code to visualize the final raster in Google Earth Engine? Default TRUE
#' @param show_cml Logical. Print the back-end command line? Default TRUE
#' @param show_result Logical. Print the command line result? Default TRUE
#' @param dry_run Logical. Only create the command line and not run it. Default FALSE
#' @return List with log slot. Folder with resulting assets in GEE are created in OUTPUT_FOLDER [GEE_ASSETS]/[MODEL_ID]_prediction_[TARGET_YEAR]
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export

sdm_prediction_py <- function(
    py = Sys.getenv("COLA_PYTHON_PATH"),
    pyscript = system.file(package = 'cola', 'ee/sat_ts_fusion/fusion/sdm_wall_to_wall.py'),
    ee_project,
    species,
    model_id,
    gee_assets,
    range_asset,
    target_year,
    use_exported_metrics = FALSE,
    run_mode = 'full', # test full
    max_concurrent = 3,
    tile_degrees = NULL,
    estimate_only = FALSE,
    working_dir = NULL,
    crs = NULL, scale = NULL,
    min_year = NULL, max_year = NULL,
    show_cml = TRUE, show_result = TRUE,
    gee_plot_code = TRUE,
    dry_run = FALSE){

  if( !file.exists(py)){
    stop('Python not found')
  }
  if( !file.exists(pyscript)){
    stop('Script not found')
  }

  if( !run_mode %in% c('test', 'full')){
    stop("Not valid method. It must be 'test', or 'full'")
  }

  ### Create CMD
  aargs <- c(
    adaptFilePath(pyscript),
    '--ee_project', ee_project,
    '--species', species,
    '--model_id', model_id,
    '--target_year', target_year,
    '--run_mode', run_mode,
    '--max_concurrent', max_concurrent,
    if (!is.null(tile_degrees)) c('--tile_degrees', tile_degrees),
    '--gee_assets', gee_assets,
    '--range_asset', range_asset,
    if (isTRUE(use_exported_metrics)) '--use_exported_metrics',
    if (isTRUE(estimate_only)) '--estimate_only',
    if (!is.null(working_dir)) c('--working_dir', working_dir))

  (cmd_ <- paste0(
    adaptFilePath(py), ' ', paste(aargs, collapse = ' '), collapse = ''))

  cat('\n\n ==== CoLa START ', paste(rep('=', 40), collapse = ''), '\n')
  .sdm_unused(crs = crs, scale = scale, min_year = min_year, max_year = max_year)

  cat('\n   - CoLa2 model prediction  - \n\t   Creating GEE results in: [GEE_ASSETS]/[MODEL_ID]_prediction_[TARGET_YEAR]\n',
      '  ', gee_assets, '/', model_id, '_prediction_', target_year, ' \n', sep = '')

  if (show_cml | dry_run){
    cat('\n\t CMD sdm model prediction: \n')
    cat(cmd_ <- gsub(fixed = TRUE, '\\', '/', cmd_))
    cat('\n\n  Check the progress of the tasks in: \n    https://code.earthengine.google.com/#\n\n')
  }

  if (!dry_run){
      argss <-  c('-u',  aargs)
    (intCMD <- catandcapt( adaptFilePath(py), argss,
                           docat = show_result) )

  } else {
    intCMD <- 'Dry run. Only the system command is shown. Use dry_run = FALSE for executing the function'
  }

  if (gee_plot_code){

    # gee_assets <- 'projects/gonzalezivan/assets/cola2'
    # model_id <- 'A1m1'
    # target_year <- 2025

    outLayer <- paste0(gee_assets, "/", model_id, "_prediction_", target_year, "/", model_id, "_suitability_", target_year, "_tile_p*")
    # [GEE_ASSETS]/[MODEL_ID]_prediction_[TARGET_YEAR]
    # projects/gonzalezivan/assets/cola2/A1m1_prediction_2025/A1m1_suitability_2025_tile_p092_p24

    gee_cmd <- paste0(' // Check if there is tiles and adapt the path
    var image = ee.Image("', outLayer,'");
    var stats = image.reduceRegion({
      reducer: ee.Reducer.percentile([1, 99]),
      geometry: image.geometry(),
      scale: 200,
      maxPixels: 1e9,
      bestEffort: true // Automatically scales up if the region is too large
    });

    print(stats)

    var visParams = {
      min: [stats.get("suitability_p2").getInfo()],
      max: [stats.get("suitability_p99").getInfo()],
      palette: ["00FFFF", "0000FF"]
    }
    Map.centerObject(image, 8);
    Map.addLayer(image, visParams, "1-99% Percentile Stretch");
  }\n')

    cat('\n //////   Paste in Google Earth Engine Code Editor ', paste(rep('/', 20), collapse = ''), '\n')
    cat(gee_cmd)
    cat('\n ////// End  ', paste(rep('/', 40), collapse = ''), '\n')

  }

    # cat('\n\n ==== CoLa START ', paste(rep('=', 40), collapse = ''), '\n')
  cat(' ==== CoLa END   ', paste(rep('=', 40), collapse = ''), '\n')

  return( list(log = paste0("", intCMD), cmd = cmd_ ,
          result = paste0('Results are inside the folder: ',
                          gee_assets, "/", model_id , "_prediction_", target_year )) )
  # projects/gonzalezivan/assets/cola2/A1m1_prediction_2025
}




#' @title Batch exporting Google Earth Engine rasters to Google Drive
#' @description Export all the rasters inside a Google Earth Ranger folder
#' Usage:
#'   python cml_EEtoGD.py --species puma --model_id puma_modis_m2 \
#'   --target_year 2025 [--run_mode full] [--ee_project geersprocessing] ...
#'
#' This function requires the inputs of sdm_modis_export_py( ) [Metrics] and
#' sdm_model_fitting_py( ) [Classifier] function
#'
#' @param py String. Python executable location. No spaces allowed.
#' @param pyscript String. Python script location. No spaces allowed.
#' @param ee_project String. Google Earth Engine project or username
#' @param ee_folder String. Path in Google Earth Engine with the assets
#' @param gd_folder String. Path in Google Drive to be created and where files will be stored
#' @param prefix String. String to add to the layers in Google Drive
#' @param region String. GEE asset containing the area of interest
#' @param crs String. Year for single-batch test run
#' @param scale Integer. Pixel size in meters. Default is 250m
#' @param show_cml Logical. Print the back-end command line? Default TRUE
#' @param show_result Logical. Print the command line result? Default TRUE
#' @param dry_run Logical. Only create the command line and not run it. Default FALSE
#' @return List with log slot. Folder with resulting assets in GEE are created in OUTPUT_FOLDER [GEE_ASSETS]/[MODEL_ID]_prediction_[TARGET_YEAR]
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export

export_ee2gd_py <- function(
    py = Sys.getenv("COLA_PYTHON_PATH"),
    pyscript = system.file(package = 'cola', 'ee/cml_EEtoGD.py'),
    ee_project,
    ee_folder,
    gd_folder,
    prefix,
    region,
    scale = 250,
    crs = 'EPSG:4326',
    show_cml = TRUE, show_result = TRUE,
    dry_run = FALSE){


  if( !file.exists(py)){
    stop('Python not found')
  }
  if( !file.exists(pyscript)){
    stop('Script not found')
  }

  ### Create CMD
  aargs <- c(
    adaptFilePath(pyscript),
    '--ee_project', ee_project,
    '--ee_folder', ee_folder,
    '--gd_folder', gd_folder,
    '--prefix', prefix,
    '--scale',  scale,
    '--crs',  crs,
    '--region', region)

  (cmd_ <- paste0(
    adaptFilePath(py), ' ', paste(aargs, collapse = ' '), collapse = ''))

  cat('\n\n ==== CoLa START ', paste(rep('=', 40), collapse = ''), '\n')

  cat('\n   - CoLa2 Rasters export  - \n\t   Looking GEE rasters in: ', ee_folder, ' \n', sep = '')

  if (show_cml | dry_run){
    cat('\n\t CMD Raster export: \n')
    cat(cmd_ <- gsub(fixed = TRUE, '\\', '/', cmd_))
    cat('\n\n  Check the progress of the tasks in: \n    https://code.earthengine.google.com/#\n\n')
  }

  if (!dry_run){
    argss <-  c('-u',  aargs)
    (intCMD <- catandcapt( adaptFilePath(py), argss,
                           docat = show_result) )

  } else {
    intCMD <- 'Dry run. Only the system command is shown. Use dry_run = FALSE for executing the function'
  }
  # cat('\n\n ==== CoLa START ', paste(rep('=', 40), collapse = ''), '\n')
  cat(' ==== CoLa END   ', paste(rep('=', 40), collapse = ''), '\n')

  return( list(log = paste0("", intCMD), cmd = cmd_ ) )
}




#' @title Submit a console task printing report and saving it
#' @description Submit a console task printing report and saving it. Requires processx library
#' @param comm String. Path of the executable. No spaces allowed.
#' @param argss String. Vector of arguments to pass. No spaces allowed.
#' @param log_file String. File with the log
#' @param docat Logical. Print live result?. Default TRUE
#' @import processx
#' @return List with log slot
#' @examples
#' catandcapt( comm = Sys.getenv("COLA_PYTHON_PATH"),
#'        c('-u', system.file(package = 'cola', 'ee/sat_ts_fusion/fusion/tenseconds.py')) )
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export

catandcapt <- function( comm, argss, log_file = NULL, docat = TRUE ) {
  # comm = adaptFilePath(py)

  # sepp = '\n', delay = 0.5, docat = TRUE
  # Print results
  # if (docat){
  #   proc <- processx::process$new(..., stdout = "|")
  #   on.exit(if (isTRUE(proc$is_alive())) { message("killing"); try(proc$kill(), silent = TRUE); })
  #   out <- character(0)
  #   while (TRUE) {
  #     newout <- proc$read_output()
  #     if (nzchar(newout)) {
  #       cat(newout)
  #       out <- c(out, newout)
  #     }
  #     if (!proc$is_alive()){
  #       break
  #     }
  #     Sys.sleep( delay )
  #   }
  #   # Do not print
  # } else {
  #   out <- tryCatch(
  #     system2( ... , intern = stdout),
  #     error = function(e) e$message)
  # }

  if(is.null(log_file)){
    (log_file <- tempfile(fileext = '.txt', pattern = 'colalog_'))
  }

  (log_con <- file(log_file, open = "a"))
  ##### OPT A No Verbose ---------
  if (!docat){
    out <- tryCatch(system2( command = comm,
                             args = argss , stdout = TRUE), error = function(e) e$message)
    # out <- tryCatch( system2(  quotepath(py), args = argss , stdout = TRUE), error = function(e) e$message)
  } else {

    ##### OPT B Verbose ---------
    out <- tryCatch({processx::run( command = comm,
                                    args = argss,
                                    # out <- tryCatch({ processx::run( command = quotepath(py), args = argss , wd = '',

                                    # command = python, args = c("-u", script),
                                    stdout_line_callback = function(line, proc) {
                                      # msg <- sprintf("[%s] OUT: %s", format(Sys.time(), "%H:%M:%S"), line)
                                      msg <- line  # not sprintf(line): R errors on a bare '%' in script output
                                      if (docat) cat(msg, "\n")
                                      writeLines(msg, log_con)
                                    },
                                    stderr_line_callback = function(line, proc) {
                                      #msg <- sprintf("[%s] ERR: %s", format(Sys.time(), "%H:%M:%S"), line)
                                      msg <- sprintf("ERR: %s", line)
                                      if (docat) cat(msg, "\n")
                                      writeLines(msg, log_con)
                                    }
    ); close(log_con)}, error = function(e){  close(log_con); e } )

    # on.exit(  )

    if( any(c('error', 'simpleError') %in% is(out) )){
      try(close(log_con), silent = TRUE)
      out <- readLines(log_file)
    }
  }
  return(out)
}
# python = 'C:/Users/gonza/AppData/Local/r-miniconda/envs/cola/python.exe'
# script = 'C:/Users/gonza/AppData/Local/R/win-library/4.5/cola/ee/tenseconds.py'
# ab <- catandcapt( python, c('-u', script) , log_file = 'C:/cola/try2.txt' )



#' @title Connects with EarthRanger API to download information
#' @description Download species occurrences and Kernel density estimation (KDE)
#' @param py String. Python executable location. No spaces allowed. Must have installed
#' @param pyscript String. Python script location. No spaces allowed.
#' @param server String. Organisation server URL, including the 'https://' prefix
#' @param username String. Username
#' @param pwd String. Password. Not stored locally
#' @param datefrom String. Date-from, format YYYY-mm-dd
#' @param dateto String. Date-to, format YYYY-mm-dd
#' @param subject String. The subject group to analyse (species + study area, as defined in EarthRanger)
#' @param outshp String. Output full UTM shapefile name
#' @param crs String. Projection code. If empty string or NULL, is ignored. Default is estimated from shapefile points 'EPSG:32[ABC]'
#' @param outshpll String. Output full latlon shapefile name
#' @param outtif String. Output full raster file name
#' @param spatresinmeters String. Raster resolution in meters of the Kernel density estimation (KDE)
#' @param dokde Integer. Calculate density kernel raster?  1: yes, 0: no
#' @param show_cml Logical. Print the back-end command line? Default TRUE
#' @param show_result Logical. Print the command line result? Default TRUE
#' @param dry_run Logical. Only create the command line and not run it. Default FALSE
#' @return List with log slot. The resulting layer will be saved in the outdir
#' @author Courtney Marneweck <courtney@@giraffeconservation.org>
#' @author Ivan Gonzalez <ig299@@nau.edu>
#' @author Patrick Jantz <Patrick.Jantz@@gmail.com>
#' @export

earthRanger_py <- function(
    py = Sys.getenv("ER_PYTHON_PATH"),
    pyscript = system.file(package = 'cola', 'ee/cml_connectER.py'),
    server, username, pwd,
    datefrom, dateto,
    subject,
    outtif,
    outshp,
    crss = '""',
    outshpll = NULL,
    dokde = 0,
    spatresinmeters = 10000,
    show_cml = TRUE, show_result = TRUE,
    dry_run = FALSE){

  if( !file.exists(py)){
    stop('Python not found')
  }
  if( !file.exists(pyscript)){
    stop('Script not found')
  }
  # if( is.null(outshpll)){
  #   outshpll <- paste0(tools::file_path_sans_ext(outshp),
  #                      ".", tools::file_ext(outshp))
  # }

  if( dokde %in% c(1, TRUE)){
    dokde <- 1
  } else {
    dokde <- 0
  }

  ### Create CMD
  aargs <- c(
    quotepath(adaptFilePath(pyscript)),
    '--server', server,
    '--username', username,
    '--pwd', pwd,
    '--datefrom', datefrom,
    '--dateto', dateto,
    '--subject', subject,
    '--outtif', outtif,
    '--outshp', outshp,
    if (!is.null(crss)) c('--crs', crss),
    if (!is.null(outshpll)) c('--outshplatlon', outshpll),
    '--dokde', dokde,
    '--spatresinmeters', spatresinmeters)

  (cmd_ <- paste0(
    adaptFilePath(py), ' ', paste(aargs, collapse = ' '), collapse = ''))

  cat('\n\n ==== CoLa START ', paste(rep('=', 40), collapse = ''), '\n')

  if (show_cml | dry_run){
    cat('\n\t CMD EarthRanger: \n')
    cat(cmd_ <- gsub(fixed = TRUE, '\\', '/', cmd_), '\n\n')
  }

  if ( !dry_run ){
    argss <-  c('-u',  aargs)
    (intCMD <- catandcapt( adaptFilePath(py), argss,
                           docat = show_result) )
  } else {
    intCMD <- 'Dry run. Only the system command is shown. Use dry_run = FALSE for executing the function'
  }
  # cat('\n\n ==== CoLa START ', paste(rep('=', 40), collapse = ''), '\n')
  cat(' ==== CoLa END   ', paste(rep('=', 40), collapse = ''), '\n')

  return( list(log = paste0("", intCMD), cmd = cmd_ ) )
}
