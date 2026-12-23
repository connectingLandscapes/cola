### COLA web app.
### Ivan Gonzalez - Ivan.Gonzalez@nau.edu | gonzalezgarzonivan@gmail.com
### Patrick Jantz - Patrick.Jantz@nau.edu | jantzenator@gmail.com

{
  # same time library vs require
  library(cola)

  #library(bit) #
  library(digest)
  library(dplyr)
  library(ggplot2)
  library(gdalUtilities)
  library(highcharter)
  library(htmlwidgets)
  library(htmltools)
  library(leaflet)
  library(leaflet.extras)
  library(knitr)
  library(magrittr)
  # library(maptools) # deprecated
  # library(raster) # deprecated
  library(RColorBrewer)
  # library(rgdal) # deprecated
  # library(rgeos) # deprecated
  library(rmarkdown)
  library(sf)
  library(shiny)
  library(shinyalert)
  library(shinyBS)
  library(shinydashboard)
  library(shinydashboardPlus)
  library(shinyFiles)
  library(shinyjs)
  library(shinyWidgets)
  #library(dashboardthemes)
  library(shinycssloaders)
  library(tidyverse)
  library(shiny)
  library(reshape2)
  library(DT)
  library(tibble)
  library(terra)
  library(viridis)
}

## Init A
{
  ## Initials ---

  os <- Sys.info()[c("sysname")]
  os <<- os

  ## Check internals file.edit( file.path(Sys.getenv("HOME"), ".Renviron") )

  ## Is COLA a server
  (COLA_SERVER <- as.numeric(Sys.getenv('COLA_SERVER')))
  (COLA_SERVER <- as.numeric(
    ifelse( COLA_SERVER == 1 & !is.na(COLA_SERVER),
            yes = 1, no = 0) ))
  base::options('COLA_SERVER' = COLA_SERVER)

  (COLA_NCORES <- as.numeric(Sys.getenv('COLA_NCORES')))
  (COLA_NCORES <- as.numeric(
    ifelse( is.numeric(COLA_NCORES) & !is.na(COLA_NCORES),
            yes = COLA_NCORES, no = 1) ))

  (COLA_RAMGB <- as.numeric(Sys.getenv('COLA_RAMGB')))
  (COLA_RAMGB <- as.numeric(
    ifelse( is.numeric(COLA_RAMGB) & !is.na(COLA_RAMGB),
            yes = COLA_RAMGB, no = 4) ))

  (COLA_DSS_UPL_MB <- as.numeric(Sys.getenv('COLA_DSS_UPL_MB')))
  (COLA_DSS_UPL_MB <- as.numeric(
    ifelse( is.numeric(COLA_DSS_UPL_MB) & !is.na(COLA_DSS_UPL_MB),
            yes = COLA_DSS_UPL_MB, no = 250) ))
  base::options('shiny.maxRequestSize' = COLA_DSS_UPL_MB * 1024^2)

  (COLA_DATA_PATH <- Sys.getenv('COLA_DATA_PATH'))
  warntemp <- ifelse(COLA_DATA_PATH != '' & dir.exists(COLA_DATA_PATH), no = 1, yes = 0)
  (dataFolder <<- ifelse( COLA_DATA_PATH != '' & dir.exists(COLA_DATA_PATH),
                          no = paste0(tempdir(), '/'), yes = COLA_DATA_PATH));
  # Keep last slash
  # /data/temp/'; dir.create(dataFolder)

  base::options(scipen = 999)

  (COLA_VIZ_THREs_PIX <- as.numeric(Sys.getenv('COLA_VIZ_THREs_PIX')))
  (COLA_VIZ_THREs_PIX <- as.numeric(
    ifelse( is.numeric(COLA_VIZ_THREs_PIX) & !is.na(COLA_VIZ_THREs_PIX),
            yes = COLA_VIZ_THREs_PIX, no = 1000000) ))
  base::options('COLA_VIZ_THREs_PIX' = COLA_VIZ_THREs_PIX)

  (COLA_VIZ_RES_NCOL <- as.numeric(Sys.getenv('COLA_VIZ_RES_NCOL')))
  (COLA_VIZ_RES_NCOL <- as.numeric(
    ifelse( is.numeric(COLA_VIZ_RES_NCOL) & !is.na(COLA_VIZ_RES_NCOL),
            yes = COLA_VIZ_RES_NCOL, no = 1000) ))
  base::options('COLA_VIZ_RES_NCOL' = COLA_VIZ_RES_NCOL)

  (COLA_VIZ_RES_NROW <- as.numeric(Sys.getenv('COLA_VIZ_RES_NROW')))
  (COLA_VIZ_RES_NROW <- as.numeric(
    ifelse( is.numeric(COLA_VIZ_RES_NROW) & !is.na(COLA_VIZ_RES_NROW),
            yes = COLA_VIZ_RES_NROW, no = 1000) ))
  base::options('COLA_VIZ_RES_NROW' = COLA_VIZ_RES_NROW)

  (COLA_VERSION <- system.file(package = 'cola', 'DESCRIPTION'))
  if( file.exists(COLA_VERSION)){
    COLA_VERSION <- readLines(COLA_VERSION)
    COLA_VERSION <- gsub('Version: ', '', grep(pattern = 'Version:', COLA_VERSION, value = TRUE))
  } else {
    COLA_VERSION <- ''
  }

  ## EE
  (COLA_EE <- as.numeric(Sys.getenv('COLA_EE')))
  (COLA_EE <- as.numeric(
    ifelse( COLA_EE == 1 & !is.na(COLA_EE),
            yes = 1, no = 0) ))
  base::options('COLA_EE' = COLA_EE)

  ## ER
  (COLA_ER <- as.numeric(Sys.getenv('COLA_ER')))
  (COLA_ER <- as.numeric(
    ifelse( COLA_ER == 1 & !is.na(COLA_ER),
            yes = 1, no = 0) ))
  base::options('COLA_ER' = COLA_ER)

  ## DEBUG
  (COLA_DEBUG <- as.numeric(Sys.getenv('COLA_DEBUG')))
  (COLA_DEBUG <- as.numeric(
    ifelse( COLA_DEBUG == 1 & !is.na(COLA_DEBUG),
            yes = 1, no = 0) ))


  #(rootPath <- find.package('cola'))
  (rootPath <- system.file(package = 'cola'))
  path_error <<- '/var/log/shiny-server/'
  #

  cola_tools <- system.file(package = 'cola', 'app/cola_tools.R')
  if ( file.exists( cola_tools ) & !COLA_DEBUG ){
    source( cola_tools )
  } else {
    if (COLA_DEBUG){
      source('N:/My Drive/git/cola/inst/app/cola_tools.R')
    }
  }

  (hs2rs_samp_file <- system.file(package = 'cola', 'sampledata/sampleTif.tif'))
  # file.exists(hs2rs_file)

  # py <- '/home/shiny/anaconda3/envs/cola3/bin/python'
  (py <- Sys.getenv("COLA_PYTHON_PATH"))
  # Sys.getenv("COLA_SCRIPTS_PATH")

  devug <<- ifelse(COLA_DEBUG, TRUE, FALSE)

  (showcasePath <<- base::paste0(rootPath, '/sampledata')); dir.exists(showcasePath)

  uper <- cola::uper ## Unique performance table
  per <- cola::per ## Performance table
  crs_df <- cola::crs_df ## CRS available

  ## Showcase -----
  sh_object <- base::paste0(rootPath, '/docs/showcase/showcase.RData')


  get_roots <- function() {
    roots <- c(Home = path.expand("~"))
    if (.Platform$OS.type == "windows") {
      drives <- paste0(LETTERS, ":/")
      drives <- drives[dir.exists(drives)]
      roots <- c(roots, setNames(drives, sub("/$", "", drives)))
    } else {
      roots <- c(roots, Root = "/")
    }
    roots
  }

}

## Init B
{
  (sessionID <<- sessionIDgen(folder = TRUE))
  tempFolder <<- paste0(dataFolder, '/', sessionID, '/')
  # dir.create(tempFolder, recursive = TRUE, showWarnings = TRUE)
  if (COLA_EE == 1){
    eeLogFolder <<- paste0(dataFolder, '/eetimelog/')
    dir.create(eeLogFolder, recursive = TRUE, showWarnings = FALSE)
  }
  # (cat(' >> COLA_DATA_PATH: ', COLA_DATA_PATH, '\n'))
  # (cat(' >> tempFolder: ', tempFolder, '\n'))
  # (cat(' >> R-tempdir(): ', cola::adaptFilePath(tempdir()), '\n\n'))
}

# https://convertico.com/image-to-ascii/
cat(paste0('\n\n
                                 =++==+++=            ------------------------
           -=-               ==+*#**==+*##+=-=
         =++=--:::::---------=+*#///####+#%####=-      Welcome to CoLa ',COLA_VERSION,'
       ==%%%%%%%@@@@@=+@@@%%%"#////########*+++++
      +=%%%%%%%%@@@@@@@@%%%%%#||||||++######*0****    ------------------------
     ++%%%%%%%%%@@@@@@@@%%%%%%#||||||+=*#######****
    *#*%%   %%   %%  %%%   %%%%#||||||++*#%####*+=++   getwd():', '
   +###%  %%%  @  %  %%  @  %%%%%%%%%%%%+--++%%*+==+     ', getwd(),'
  /+##%%%   %%   %%   %  %  %%%#####%%%%    |  *#==+   COLA_DATA_PATH: ', '
 |   #%%%%%%%%%%%%%%%%%%%%%%%%#####%%%##=   |_   +=-     ', COLA_DATA_PATH, '
 |   %#%%%%%%%%%%%%%%%%%%%%%###########++         #*   tempFolder:', '
 |   #%%%%%%%@%%#:::::::::::#####===#####         **     ', tempFolder, '
 #   #####=-####-::::::::::#####=::::=####        **   R-tempdir():', '
 #   #####=--###-:::::::::-#####::::::####        +*     ', cola::adaptFilePath(tempdir()), '
     #####=--####----------#####-------####
\n'))
if(COLA_EE) {
  cat(' COLA_EE: ', ifelse(COLA_EE == 1, 'Active', 'Not ready'), '\n')
}
if(COLA_ER) {
  cat(' COLA_ER: ', ifelse(COLA_ER == 1, 'Active', 'Not ready'), '\n')
}




# >> SERVER ---------------------------------------------------------------------------
server <- function(input, output, session) {

  # COLA DEBUG ----

  if(COLA_DEBUG == 1){
    message(' == Debugging CoLa. You should not seen this == ')
    updateTextInput( inputId = 'ee_eeptspath', value = 'projects/gonzalezivan/assets/cola2/tiger50',
                     session = session, label = 'Layer to create in EE:', placeholder = 'projects/USER/assets/LAYER')
    updateTextInput( inputId = 'in_eefull_localpath', value = 'C:/cola/cola2/A1m1',
                     session = session, label = 'Local path:', placeholder = 'Local path')
    updateTextInput( inputId = 'in_eefull_geepath', value = 'projects/gonzalezivan/assets/cola',
                     session = session, label = 'EE path:', placeholder = '')
    updateTextInput( inputId = 'in_eefull_occasset', value = 'projects/gonzalezivan/assets/cola2/tiger50',
                     session = session, label = 'Points file path:', placeholder = '')
    updateTextInput( inputId = 'in_eefull_aoi', value = 'projects/gonzalezivan/assets/cola2/tiger50_box',
                     session = session, label = 'Area of interest / region:', placeholder = '')
    updateTextInput( inputId = 'in_eefull_colname', value = 'preabs',
                     session = session, label = 'Column name:', placeholder = '')
    updateTextInput( inputId = 'in_eefull_label', value = 'A1',
                     session = session, label = 'Label:', placeholder = '')
    updateTextInput( inputId = 'in_eefull_modelid', value = 'A1m1',
                     session = session, label = 'Model ID:', placeholder = '')
    updateTextInput( inputId = 'in_eefull_gdfolder', value = 'cola2',
                     session = session, label = 'Google Drive folder:', placeholder = '')
    updateTextInput( inputId = 'in_eefull_gdprefix', value = 'cola3',
                     session = session, label = 'Files prefix:', placeholder = '')
    updateTextInput( inputId = 'in_ee_project', value = 'gonzalezivan',
                     session = session, label = 'EE project:', placeholder = '')
    updateNumericInput( inputId = 'in_eefull_targetyear', value = 2025,
                        session = session, label = 'Target year:')
    # updateNumericRangeInput(inputId = 'in_eefull_yy', value = c(2019, 2025),
    #                         session = session, label = 'Extraction range:')
    updateNumericInput( inputId = 'in_eefull_gap', value = 2,
                        session = session, label = 'Gap years:')
    updateTextInput( inputId = 'in_eemos_localpath', value = 'G:/My Drive/',
                     session = session, label = 'Local path:', placeholder = '')
    updateTextInput( inputId = 'in_eemos_prefix', value = 'cola.+tif$',
                     session = session, label = 'Files pattern:', placeholder = '')
    updateTextInput( inputId = 'in_eemos_outfile', value = 'C:/cola/mosaic/merge1.tif',
                     session = session, label = 'Final mosaic:', placeholder = '')

    updateTextInput( inputId = 'in_er_server', value = 'https://twiga.pamdas.org',
                     session = session, label = 'Server:', placeholder = '')
    updateTextInput( inputId = 'in_er_username', value = 'IGonzalez',
                     session = session, label = 'Username:', placeholder = '')
    updateTextInput( inputId = 'in_er_pwd', value = 'temp12345',
                     session = session, label = 'Password:', placeholder = '')
    updateTextInput( inputId = 'in_er_subject', value = 'NAM_test',
                     session = session, label = 'Subject:', placeholder = '')

    updateTextInput( inputId = 'in_er_localpath', value = 'C:/cola/earthranger',
                     session = session, label = 'Local results path:', placeholder = '')
    ##
    updateTextInput( value = 's.shp', placeholder = 'Similar to points.shp',
                     label = 'Point file name:', inputId = 'in_er_localshp')
    updateTextInput(value = 'kde.tif', placeholder = 'Similar to raster.tif',
                    label = 'Raster file name:', inputId = 'in_er_localtif')

    updateCheckboxInput(label = 'Do KDE?', inputId = 'in_er_dokde', value = TRUE )
    updateCheckboxInput(label = 'Load to Cola?', inputId = 'in_er_loadcola', value = TRUE )

    updateTextInput( inputId = 'in_er_sh', value = 'sh.shp',
                     session = session, label = 'points:', placeholder = '')

    updateNumericInput( inputId = 'in_er_resmeters', value = 10000,
                        session = session, label = 'KDE pixel in meters:')

    updateDateInput( inputId = 'in_er_datestart', value = '2020-12-16')
    updateDateInput( inputId = 'in_er_dateend', value = '2026-12-16')

    #input$in_er_datestart
    # in_er_datestart in_er_dateend

  }

  (eeparamscov <- system.file(package = 'cola', 'ee/params_extcov.csv'))
  (eeparamsccd <- system.file(package = 'cola', 'ee/params_ccdc.csv'))

  shinyalert(html = TRUE, #type = "info",
             # imageHeight = 1000,
             imageUrl = 'https://github.com/connectingLandscapes/cola/blob/main/inst/docs/logoA_bgNA.jpg?raw=true',
             #system.file(package = 'cola', 'docs/logoA_bgNA.jpg'),

             title = paste0('Welcome to CoLa<br><span class="paragraph2"><b>', sessionID, '</b></span>'),

             text = paste0('Please save this sessionID in your records.<br>',
                           'This ID will be on the log box in the tools tabs.<br>',
                           ifelse(COLA_SERVER == 0, yes =
                                    '<br> Check your R console for processing details.<br>', no = ''),
                           paste0('<br> The max. raster upload size is ', COLA_DSS_UPL_MB, 'MB.'),
                           ifelse(COLA_SERVER == 0, yes =
                                    paste0('Your system is using ', COLA_NCORES, ' cores, and ', COLA_RAMGB, 'GB as RAM. You can change those',
                                           ' parameters in this file: ',
                                           cola::adaptFilePath(file.path(Sys.getenv("HOME"), ".Renviron"))),
                                  no = ''),
                           ifelse(warntemp == 1 & COLA_SERVER == 0,
                                  yes = paste0(
                                    '<br> Your temporal folder could ',
                                    'disappear after the session is closed, and the restoring ',
                                    'session feature may not wotk. Consider create a ',
                                    'folder in an exiting folder. Write that folder path ',
                                    'in this file: "',
                                    cola::adaptFilePath(file.path(Sys.getenv("HOME"), ".Renviron")),
                                    '"'), no = ''))
  )

  if ( Sys.getenv('COLA_PYTHON_PATH') == ''){
    shinyalert(html = TRUE, type = "error",
               title = paste0("Error in the backend"),
               text = paste0('The python executable CoLa file is not defined.<br>',
                             "`Sys.getenv('COLA_PYTHON_PATH')` is empty, <br> ",
                             'Check your installation logs ',
                             'in details given by `cola::setup_cola( )` and refer to the known-issues',
                             'page (https://github.com/connectingLandscapes/cola/blob/main/inst/docs/md_known_issues.md)')
    )
  }

  # Disable buttons ----
  #shinyjs::disable("out_name_sur") # out_par_surA
  #shinyjs::disable("in_tif_hs") # out_par_surA
  #shinyjs::disable("in_name_hs") # out_par_surA
  # shinyjs::disable("out_name_pts") #
  # shinyjs::disable("out_name_dst") #
  # shinyjs::disable("in_name_sur_crk") #
  # shinyjs::disable("out_name_crk") #
  # shinyjs::disable("in_name_sur_lcc") #
  # shinyjs::disable("out_name_lcc") #
  # shinyjs::disable("name_pri") #
  # shinyjs::disable("in_name_crk_pri") #
  # shinyjs::disable("in_name_lcc_pri") #
  shinyjs::disable("cdpop_ans_yy") #
  shinyjs::disable("mapcdpop") #
  shinyjs::disable("addcolumn") #
  shinyjs::disable("removecolumn") #
  shinyjs::disable("Splitcolumn") #
  shinyjs::disable("ee_fcupload")
  shinyjs::disable("in_eeruncovs")
  shinyjs::disable("in_eeruncovs")

  status <- reactiveVal('ready')

  # # output$out_status <- renderUI({
  #   tags$span(" Ready! ", style = "color: gray;")
  # })


  output$out_status <- output$out_status2 <- renderUI({
    # req(status())  # don't render anything until first click
    # cat( ' status(): ', status(), '\n')
    if (       status() == "ready") {
      tags$span(icon("wifi", class = "fa-spin"), " Ready", style = "color: royalblue; font-weight: bold;")
    } else if (status() == "running") {
      tags$span(icon("spinner", class = "fa-spin"), " Running...", style = "color: orange; font-weight: bold;")
    } else if (status() == "finished") {
      tags$span(icon("check", class = "fa-spin"), " Finished", style = "color: green; font-weight: bold;")
    } else {
      tags$span(icon("warning"), " Error", style = "color: red; font-weight: bold;")
    }
  })

  ## Enable diable buttons when running buttons
  showStartStop <- function( start = TRUE ){
    # TRUE if starts, or FALSE for finishing
    if (start){
      ## Start process
      # # output$out_status <- renderUI({
      #   tags$span(" Running, wait... ", style = "color: red; font-weight: bold;")
      # })
      #status("running")

      disable("restoreSession")
      disable("removeUserData")
      disable("in_ee_connect")
      disable("ee_fcupload")
      disable("in_eefull_goexp")
      disable("in_eefull_gogap")
      disable("in_eefull_goexp")
      disable("in_eefull_goexp")
      disable("in_eefull_gomet")
      disable("in_eefull_goext")
      disable("in_eefull_gofit")
      disable("in_eefull_gopre")
      disable("in_eefull_godow")

      disable("in_eefull_go")
      disable("in_eeexp_gomodistest")
      disable("in_eeexp_gomodis")
      disable("in_eeexp_gogaptest")
      disable("in_eeexp_gogaps")
      disable("in_eeexp_gometricstest")
      disable("in_eeexp_gometrics")
      disable("in_eeext_go")
      disable("in_eetra_go")
      disable("in_eepre_go")
      disable("in_eedow_go")
      disable("in_eemos_go")
      disable("h2rsample")
      disable("h2r")
      disable("edi")
      disable("rpl")
      disable("points_py")
      disable("dist_py")
      disable("run_cdpop")
      disable("mapcdpop")
      disable("in_cdpop_pardef")
      disable("in_cdpop_save")
      disable("crk")
      disable("crk2")
      disable("lcc")
      disable("lcc2")
      disable("pri")
      disable("com_py")
      disable("coo_tif")
      disable("coo_pts")

      disable("tifDwn")
      disable("editifDwn")
      disable("ptsDwn")
      disable("csvDwn")
      disable("cdpDwn")
      disable("crkDwn")
      disable("lccDwn")
      disable("priDwn")
      disable("comDwn")
      disable("crkDwn")
      disable("newtifDwn")
      disable("newshpDwn")


    } else {
      ## end process, activate all
      # # output$out_status <- renderUI({
      #   tags$span("Finished", style = "color: green; font-weight: bold;")
      # })
      # status("finished")

      enable("restoreSession")
      enable("removeUserData")
      enable("in_ee_connect")
      enable("ee_fcupload")

      # Only if source is modis
      if( input$in_eefull_source == 'modis' ){
        enable("in_eefull_goexp")
        enable("in_eefull_gogap")
        enable("in_eefull_gomet")
      }

      enable("in_eefull_goext")
      enable("in_eefull_gofit")
      enable("in_eefull_gopre")
      enable("in_eefull_godow")

      enable("in_eefull_go")
      enable("in_eeexp_gomodistest")
      enable("in_eeexp_gomodis")
      enable("in_eeexp_gogaptest")
      enable("in_eeexp_gogaps")
      enable("in_eeexp_gometricstest")
      enable("in_eeexp_gometrics")
      enable("in_eeext_go")
      enable("in_eetra_go")
      enable("in_eepre_go")
      enable("in_eedow_go")
      enable("in_eemos_go")
      enable("h2rsample")
      enable("h2r")
      enable("edi")
      enable("rpl")
      enable("points_py")
      enable("dist_py")
      enable("run_cdpop")
      enable("mapcdpop")
      enable("in_cdpop_pardef")
      enable("in_cdpop_save")
      enable("crk")
      enable("crk2")
      enable("lcc")
      enable("lcc2")
      enable("pri")
      enable("com_py")
      enable("coo_tif")
      enable("coo_pts")

      enable("tifDwn")
      enable("editifDwn")
      enable("ptsDwn")
      enable("csvDwn")
      enable("cdpDwn")
      enable("crkDwn")
      enable("lccDwn")
      enable("priDwn")
      enable("comDwn")
      enable("crkDwn")
      enable("newtifDwn")
      enable("newshpDwn")
    } # close else end
  }


  getRastVal <- function(clk, grp){
    #clk <- list(lat = 5.9999, lng = 116.89)
    # $lat [1] 5.9999 | $lng   [1] 116.89
    # grp <- c("OpenStreetMap", "draw" )
    # grp <- c("Habitat suitability", "OpenStreetMap", "draw" )

    (avgrp <- length(setdiff(grp, c("OpenStreetMap", "Esri.WorldImagery", "draw")))>0)
    if(!is.null(clk) & !is.null(grp) & avgrp ){

      rw2add <- NULL
      #if( any( c("Habitat suitability", "Surface resistance", "Corridors", "Kernels", "Prioritization") %in% grp)) {
      coords <- cbind(clk$lng, clk$lat)
      pt0 <- st_sfc(st_point(coords), crs = 4326) # coords = c("x","y")
      #grp <- 'Habitat suitability'
      # <- <- list(hs = '/home/shiny/connecting-landscapes/docs/HS_size5_nd_squared.tif')
      # rv$tiforig <- '/data/temp/XC2024012300322305file1392143e34bb6//out_surface_PF2024012300322605file13921692a78bb.tif'
      # # rv$hs_sp <- terra::rast(rv$h)
      # sapply(X = c(rv$hs_sp, rv$tif_sp, rv$lcc_sp, rv$crk_sp, rv$pritif_sp), FUN = is.null)
      #}

      if("Habitat suitability" %in% grp){
        rast_sp <- rv$hs_sp
        rast_prj <- terra::crs(rast_sp, proj = TRUE)
        pt_ <- sf::st_transform(pt0, crs = rast_prj)
        rw2add <- rbind.data.frame(
          rw2add,
          cbind.data.frame(
            lay='Habitat suitability',
            val = as.numeric(terra::extract(rast_sp, st_coordinates(pt_) ) ) )
        )
      }

      if("Surface resistance" %in% grp){
        rast_sp <- rv$tif_sp

        rast_prj <- terra::crs(rast_sp, proj = TRUE)
        pt_ <- sf::st_transform(pt0, crs = rast_prj)
        rw2add <- rbind.data.frame(
          rw2add,
          cbind.data.frame(lay='Surface resistance',
                           val = as.numeric(terra::extract(rast_sp,
                                                           st_coordinates(pt_) ) ) )
        )
      }

      if("Corridors" %in% grp){
        rast_sp <- rv$lcc_sp

        rast_prj <- terra::crs(rast_sp, proj = TRUE)
        pt_ <- sf::st_transform(pt0, crs = rast_prj)
        rw2add <- rbind.data.frame(
          rw2add,
          cbind.data.frame(lay='Corridors',
                           val = as.numeric(terra::extract(rast_sp,
                                                           st_coordinates(pt_) ) ) )
        )
      }

      # "Habitat suitability" = rv$hs; "Surface resistance" : rv$tiforig; 'Corridors' rv$lcc; 'Kernels' : rv$crk; 'Prioritization' rv$pritif;
      if("Kernels" %in% grp){
        rast_sp <- rv$crk_sp

        rast_prj <- terra::crs(rast_sp, proj = TRUE)
        pt_ <- sf::st_transform(pt0, crs = rast_prj)
        rw2add <- rbind.data.frame(
          rw2add,
          cbind.data.frame(lay='Kernels',
                           val = as.numeric(terra::extract(rast_sp,
                                                           st_coordinates(pt_) ) ) )
        )
      }

      if("Prioritization" %in% grp){
        rast_sp <- rv$pritif_sp

        rast_prj <- terra::crs(rast_sp, proj = TRUE)
        pt_ <- sf::st_transform(pt0, crs = rast_prj)
        rw2add <- rbind.data.frame(
          rw2add,
          cbind.data.frame(lay='Prioritization',
                           val = as.numeric(terra::extract(rast_sp,
                                                           st_coordinates(pt_) ) ) )
        )
      }

      text <- 'none'
      if(!is.null(rw2add)){
        if( nrow(rw2add) > 0){
          text<-paste0('<strong>', rw2add$lay, ':</strong> ', round(rw2add$val, 3), collapse = '<br>')
        }
      }
    } else {
      text <- 'none'
    }
    return(text)
  }

  observeEvent(input$ll_map_lcc_click,{
    clk <- input$ll_map_lcc_click; grp <- input$ll_map_lcc_groups;
    text <- getRastVal(clk, grp)
    # rastVal <- getRastVal(clk, grp)
    # text<-paste(rastVal$lay, ':', round(rastVal$val, 3), '\n')
    if (text != 'none') {
      leafletProxy("ll_map_lcc") %>% clearPopups() %>% addPopups(clk$lng, clk$lat, text)
    }
  })

  observeEvent(input$ll_map_crk_click,{
    clk <- input$ll_map_crk_click; grp <- input$ll_map_crk_groups;
    text <- getRastVal(clk, grp)
    # rastVal <- getRastVal(clk, grp)
    # text<-paste(rastVal$lay, ':', round(rastVal$val, 3), '\n')
    if (text != 'none') {
      leafletProxy("ll_map_crk") %>% clearPopups() %>% addPopups(clk$lng, clk$lat, text)
    }
  })

  observeEvent(input$ll_map_pri_click,{
    clk <- input$ll_map_pri_click; grp <- input$ll_map_pri_groups;
    text <- getRastVal(clk, grp)
    # rastVal <- getRastVal(clk, grp)
    # text<-paste(rastVal$lay, ':', round(rastVal$val, 3), '\n')
    if (text != 'none') {
      leafletProxy("ll_map_pri") %>% clearPopups() %>% addPopups(clk$lng, clk$lat, text)
    }
  })

  observeEvent(input$ll_map_edi_click,{
    clk <- input$ll_map_edi_click;
    grp <- input$ll_map_edi_groups;
    #print('--------------------------------------------')
    #print(' > clk '); print(clk)
    #print(' > grp '); print(grp)
    # grp: "OpenStreetMap" "Esri.WorldImagery" "draw" || 'none'
    text <- getRastVal(clk, grp)
    # rastVal <- getRastVal(clk, grp)
    # text<-paste(rastVal$lay, ':', round(rastVal$val, 3), '\n')
    if (text != 'none') {
      leafletProxy("ll_map_edi") %>% clearPopups() %>% addPopups(clk$lng, clk$lat, text)
    }
  })

  observeEvent(input$ll_map_h2r_click,{
    clk <- input$ll_map_h2r_click; grp <- input$ll_map_h2r_groups; ##
    # print(' ---- clk')
    # print(clk)
    # print(' ---- grp')
    # print(grp)
    text <- getRastVal(clk, grp)
    #print(text)
    if (text != 'none') {
      leafletProxy("ll_map_h2r") %>% clearPopups() %>% addPopups(clk$lng, clk$lat, text)
    }
  })

  observeEvent(input$ll_map_dist_click,{ ##
    clk <- input$ll_map_dist_click; grp <- input$ll_map_dist_groups; ##
    text <- getRastVal(clk, grp)
    # rastVal <- getRastVal(clk, grp)
    # text<-paste(rastVal$lay, ':', round(rastVal$val, 3), '\n')
    if (text != 'none') {
      leafletProxy("ll_map_dist") %>% clearPopups() %>% addPopups(clk$lng, clk$lat, text)
    }
  })

  observeEvent(input$ll_map_points_click,{ ##
    clk <- input$ll_map_points_click; grp <- input$ll_map_points_groups; ##
    text <- getRastVal(clk, grp)
    # rastVal <- getRastVal(clk, grp)
    # text<-paste(rastVal$lay, ':', round(rastVal$val, 3), '\n')
    if (text != 'none') {
      leafletProxy("ll_map_points") %>% clearPopups() %>% addPopups(clk$lng, clk$lat, text)
    }
  })

  observeEvent(input$ll_map_comp_click,{ ##
    clk <- input$ll_map_comp_click; grp <- input$ll_map_comp_groups; ##
    text <- getRastVal(clk, grp)
    # rastVal <- getRastVal(clk, grp)
    # text<-paste(rastVal$lay, ':', round(rastVal$val, 3), '\n')
    if (text != 'none') {
      leafletProxy("ll_map_points") %>% clearPopups() %>% addPopups(clk$lng, clk$lat, text)
    }
  })

  # clk <- input$ll_map_pri_click; grp <- input$ll_map_pri_groups;
  # clk <- input$ll_map_crk_click; grp <- input$ll_crk_pri_groups;
  # clk <- input$ll_map_edi_click; grp <- input$ll_edi_pri_groups;
  # clk <- input$ll_map_dist_click; grp <- input$ll_map_dist_groups;
  # clk <- input$ll_map_points_click; grp <- input$ll_map_points_groups;
  # clk <- input$ll_map_h2r_click; grp <- input$ll_map_h2r_groups;

  # observe({
  #  # https://stackoverflow.com/questions/41468538/is-it-possible-to-access-r-leaflet-layer-controls-in-shiny-outside-of-leaflet
  #  # selected_groups <- req(input$my_map_groups)
  #
  #  #https://stackoverflow.com/questions/33575321/how-to-create-an-event-when-pressing-on-a-leaflet-popup-in-r/33575567#33575567
  #  # do whatever ...
  #  #event <- input$myMap_shape_click #Critical Line!!!
  #
  #  # print(list(input$MAPID_click)
  #  # selected_groups <- req(input$my_map_groups)
  #
  #
  #  print(list(input$ll_map_pri_click, input$ll_map_lcc_click,
  #       input$ll_map_crk_click,
  #       input$ll_map_plot_click,
  #       input$ll_map_edi_click, input$ll_map_dist_click,
  #       input$ll_map_points_click, input$ll_map_h2r_click
  #  ))
  #
  #  print(' Groups ' )
  #  print(list(input$ll_map_pri_groups, input$ll_map_lcc_groups,
  #       input$ll_map_crk_groups, input$ll_map_map_groups,
  #       input$ll_map_plot_groups,
  #       input$ll_map_edi_groups, input$ll_map_dist_groups,
  #       input$ll_map_points_groups, input$ll_map_h2r_groups
  #  ))
  #  # selected_groups <- req(input$my_map_groups)
  # })


  output$pdfviewer <- renderText({
    #return(paste('<iframe style="height:600px; width:100%" src="', input$pdfurl, '"></iframe>', sep = ""))
    #pdfManFile <- system.file(package = 'cola', 'docs/pdf.pdf')
    #pdfManFile <- 'docs/pdf.pdf'
    pdfManFile <- 'pdf.pdf' # located in 'www/pdf.pdf'
    return(paste0(
      '<iframe style="height:600px; width:100%" src="',pdfManFile,'"></iframe>'))
    # "/home/shiny/connecting-landscapes/R/pdf_logoA.pdf"
  })


  # Restore session ----

  isolate(observeEvent(input$restoreSession, {
    # action starts here >>>
    showStartStop( );  status("running")

    restPath <<- input$session2restore
    cat('Restoring session: ',restPath , ' ',
        file.path(dataFolder, restPath, 'colaLayers.csv'),'\n')
    myLayersList <- tryCatch(
      read.csv(file.path(dataFolder, restPath, 'colaLayers.csv'))[, c('id', 'inout', 'type', 'internal', 'public')],
      error = function(e) NULL)
    # myLayersList <- tryCatch(
    #   myLayersList[, c('id', 'inout', 'type', 'internal', 'public')],
    #   error = function(e) NULL)

    if(!is.null(myLayersList)){

      # print(head(myLayersList))
      #myLayersList <<- rv$layersList
      shinyalert(title = "Trying to restore your session. Please wait",
                 #text = paste0('Your session ID now is:', restPath ),
                 type = "info", text = ' Checking if the folder and the layers exists'
      )
      if(!is.null(myLayersList) & nrow(myLayersList)>0){
        myLayersList$X <- NULL
        restoreTry <- updateColaLayersLists(myLayersList)
        if(restoreTry) {
          rv$layersList <<- myLayersList
          makeLL()
          delFiles(tempFolder, recursive = TRUE)
          (cat(' >>>> tempFolder: ', restPath, '\n'))
          (sessionID <<- sessionIDgen(folder = TRUE))

          rv$sessionID <<- sessionID <<- restPath
          rv$tempFolder <<- tempFolder <<- paste0(dataFolder, '/', sessionID, '/')

          shinyalert(title = "The session was restored",
                     text = paste0('Your session ID now is: ', restPath ),
                     type = "success")

        }else{
          shinyalert(title = "The session wasn't restored",
                     text = paste0('Check if the folder ', file.path(dataFolder, restPath),
                                   ' exists. Also check if the file "colaLayers.csv" exists, as the layers listed there'),
                     type = "error")
        }
      }
    } else {
      shinyalert(title = "The session wasn't restored",
                 text = paste0('Check if the folder ', file.path(dataFolder, restPath),
                               ' exists. Also check if the file "colaLayers.csv" exists, as the layers listed there'),
                 type = "error")
    }

    showStartStop( start = FALSE ); status("finished")
  }))

  ## Updates Selectize ids widgets. Used inside "updateColaLayersLists"
  colaUpdateSelectizeInput <- function(dfx = rv$layersList,
                                       ids, # widgets id to update
                                       typex,  # type of layer
                                       field,  # field to look in df
                                       valx = NULL # Vall to add. If null use last
                                       ){  # Existing layers
    # colaUpdateSelectizeInput(c('in_name_hs', 'in_name_hs'),
    #   type = 'Resistance', field = 'public', val = newOutput)
    if(is.null(dfx)){
      dfx <<- rv$layersList
    }
    valOpts <-(subset(dfx, type %in% typex)[,field])
    valOpts <- valOpts[valOpts != '']
    # cat(' valOpts typex:', typex, '   field:',  field, '\n')
    #  print(valOpts)
    #  print('ids:')
    #  print(ids)
    # print('valx')
    # print(valx)#

    # valx must be null, so no layers outside the LayerList is used
    valx <- ifelse(is.null(valx), yes = last(valOpts), no = valx)
    # print('valx')
    # print(valx)
    sapply(ids, FUN = function(ii){
      updateSelectizeInput(
        session, ii,
        choices = unlist(valOpts),
        selected = valx
        #, server = TRUE
      )
    })
  }

  # Update CoLa layers based on a new table.
  # Updates widgets
  updateColaLayersLists <- function(layersList){
    # input$restoreSession
    # layersList <- read.csv(file.path(tempFolder, sessionID, 'colaLayers.csv'))
    # layersList <- read.csv('C:/cola/colaLXO2025072217492405//colaLayers.csv')

    # layersList: is a data frame with the fields internal, public, typex
    layersListx <- subset(layersList, file.exists(internal))
    summLayers <- as.data.frame(table(layersListx$type))
    if(nrow(layersListx) > 0){
      logmessage <- paste0(
        as.character(summLayers[, 1]), ': ',
        as.character(summLayers[, 2]), '\n')
      isRestored <- FALSE
      # cat('\n --- Available layers: \n', logmessage, '\n')

      # print(layersListx)
      # cat(' - Updating: ')

      if (any(layersList$type %in% 'Suitability') ){
        cat(' - Suitability - ')
        lastx <- last(subset(layersList, type == 'Suitability'))
        rv$hsready <<- TRUE
        rv$hs <<- lastx$internal
        colaUpdateSelectizeInput(
          df = layersListx,
          c('in_name_hs'), typex = 'Suitability', field = 'public')

        colaUpdateSelectizeInput(
          df = layersListx,
          c('in_points_ly'), typex = c('Suitability', 'Resistance'), field = 'public')
        params_txt <- updateParamsTEXT(params_txt = params_txt, hs = TRUE)
      }

      if (any(layersList$type %in% 'Resistance') ){
        cat(' - Resistance - ')
        lastx <- last(subset(layersList, type == 'Resistance'))
        rv$tifready <<- TRUE
        rv$tif <<- lastx$internal

        # print("lastx$internal")
        # print(lastx$internal)

        # tiforig = NULL, # path
        # editready = FALSE,
        # edi = NULL, # path

        colaUpdateSelectizeInput(
          df = layersListx,
          ids = c('in_name_sur_edi', 'in_name_sur_dis', 'in_name_sur_cdp',
                  'in_name_sur_crk', 'in_name_sur_lcc', 'in_name_sur_pri'),
          typex = 'Resistance', field = 'public')

        colaUpdateSelectizeInput(
          df = layersListx, c('in_points_ly'),
          typex = c('Suitability', 'Resistance'), field = 'public')

        params_txt <- updateParamsTEXT(params_txt = params_txt, sr = TRUE)
      }

      if (any(layersList$type %in% 'Points') ){
        cat('- Points -')
        # shp = NULL, # spatial object
        lastx <- last(subset(layersList, type == 'Points'))
        rv$pts <<- lastx$internal
        rv$pts_sp <<- sf::read_sf(rv$pts)
        rv$pts_sp$sortID <<- 1:nrow(rv$pts_sp)
        rv$ptsready <<- TRUE
        params_txt <- updateParamsTEXT(params_txt = params_txt, pts = TRUE)
      }

      if (any(layersList$type %in% 'Kernels') ){
        cat(' - Kernels - ')
        lastx <- last(subset(layersList, type == 'Kernels'))
        rv$crkready <<- TRUE
        rv$crk <<- lastx$internal
        colaUpdateSelectizeInput(
          df = layersListx,
          ids = c('in_name_crk_pri'),
          typex = 'Kernels', field = 'public')
        params_txt <- updateParamsTEXT(params_txt = params_txt, crk = TRUE)
      }

      if (any(layersList$type %in% 'Corridors') ){
        cat(' - Corridors - ')
        lastx <- last(subset(layersList, type == 'Corridors'))
        rv$lccready <<- TRUE
        rv$lcc <<- lastx$internal
        colaUpdateSelectizeInput(
          df = layersListx,
          ids = c('in_name_lcc_pri'),
          typex = 'Corridors', field = 'public')
        params_txt <- updateParamsTEXT(params_txt = params_txt, lcc = TRUE)
      }

      if (any(layersList$type %in% 'Distance') ){
        cat(' - Distance - ')
        lastx <- last(subset(layersList, type == 'Distance'))
        rv$cdm <- lastx$internal
        rv$cdm_sp <- headMat <- tryCatch(data.table::fread(rv$cdm, header = F),
                                         error = function(e) NULL)

        if ( !is.null(headMat)){
          colaUpdateSelectizeInput(
            df = layersListx,
            ids = c('in_name_dis_cdp'),
            typex = 'Distance', field = 'public')
          params_txt <- updateParamsTEXT(params_txt = params_txt, dst = TRUE)
        }
      }

      if (any(layersList$type %in% 'CDPOP') ){

      }
      # cdm = NULL, # csv
      # cdmready = FALSE,

      # com = NULL, # csv
      # comready = FALSE,

      # sceready = FALSE,

      if (any(layersList$type %in% 'Prioritization') ){
        # pritif = NULL, # spatial object
        # prishp = NULL, # spatial object
        # priready = FALSE,
        cat(' - Prioritization - ')
        lastxp <- last(subset(layersList, type == 'Prioritization'))
        rv$priready <<- TRUE
        # rv$pritif <- out_pri$tif
        # rv$prishp <- out_pri$shp
        rv$pritif <<- lastxp$internal
        rv$pritif_sp <<- terra::rast(lastxp$internal)
        rv$prishp <<- gsub('.tif', '.shp',lastxp$internal)
        rv$prishp_sp <<- sf::read_sf(gsub('.tif', '.shp',lastxp$internal))
        # rv$pritif_sp <- terra::rast(rv$pritif); #plot(newtif)
        # rv$prishp_sp <- sf::read_sf(rv$prishp); #plot(newtif)


        # out_pri_tif <- paste0(tempFolder, '/out_pri_', rv$inpriSessID, '.tif')
        # out_pri_tif_patch <- paste0(tempFolder, '/out_pri_patch_', rv$inpriSessID, '.tif')
        # out_pri_shp <- paste0(tempFolder, '/out_pri_', rv$inpriSessID, '.shp')
        # out_pri_shp_pol <- paste0(tempFolder, '/out_pri_pol_', rv$inpriSessID, '.shp')
        # out_pri_shp_patch <- paste0(tempFolder, '/out_pri_patch_', rv$inpriSessID, '.shp')
      }
      cat('\n ')

      isRestored <-  TRUE
    } else {
      print( ' ---- No valid layers to restore')
      isRestored <- FALSE
    }

    {
      # ## Spatial file 2 show (2s) paths --- resampled file path
      # tiforig2s = NULL, # path
      # tif2s = NULL, # path
      # edi2s = NULL, # path
      # pts2s = NULL, # path
      # shp2s = NULL, # path
      # lcc2s = NULL, # path
      # crk2s = NULL, # path
      # pritif2s = NULL, # path
      # cdm2s = NULL, # csv
      #
      # ## Original spatial file 2 show (2s) paths -- for avoid overt
      # hs0 = "", # path
      # tiforig0 = "", # path
      # tif0 = "", # path
      # edi0 = "", # path
      # pts0 = "", # path
      # shp0 = "", # path
      # lcc0 = "", # path
      # crk0 = "", # path
      # pritif0 = "", # path
      # com0 = "", # path
      # cdm0 = "", # csv
      #
      # ## Spatial objects -- sf objects
      # hs_sp = NULL, # spatial object
      # edi_sp = NULL, # spatial object
      # tif_sp = NULL, # spatial object
      # pts_sp = NULL, # spatial object
      # lcc_sp = NULL, # spatial object
      # crk_sp = NULL, # spatial object
      # pritif_sp = NULL, # spatial object
      # cdm_sp = NULL, # csv
      # cdp_sp = NULL,
      #
      # ## Spatial objects to show -- sf objects
      # hs2s_sp = NULL, # spatial object
      # edi2s_sp = NULL, # spatial object
      # tif2s_sp = NULL, # spatial object
      # pts2s_sp = NULL, # spatial object
      # lcc2s_sp = NULL, # spatial object
      # crk2s_sp = NULL, # spatial object
      # pritif2s_sp = NULL, # spatial object
      # cdm2s_sp = NULL, # csv
      #
      # ## Color pal
      # hs_pal = NULL, # color pallete
      # tif_pal = NULL, # color pallete
      # shp_pal = NULL, # color pallete
      # lcc_pal = NULL, # color pallete
      # pritif_pal = NULL, # color pallete
      # crk_pal = NULL, # color pallete
      # crk_pal2 = NULL, # color pallete
      # crk_quan = NULL, # color pallete
    }
    return(isRestored)

  }

  checkEnv <- function(){
    cat('\n\n\tNames rv: \n')
    cat(names(rv), sep = ' - ')
    cat('\n\n\trv:' )
    print(str(rv))
    # sapply(1:length(rv), function(x){ cat('\n\t', names(rv)[x]); cat(rv[[x]])   })
  }

  suggestName <- function(df, type){
    nexisting <- length(which(df$type %in% type))
    optA <- paste0(type, nexisting+1)
  }
  getLast <- function(df, type, field){
    #getLast(rv$layersList, 'Siutability', 'internal or public')
    unlist(last(df[df$type == type, field]))
  }
  # print()


  funLayersList <- function(df, tempFolder, inout, type, internal, public){
    ## funLayersList(rv$layersList, inout, type, internal, public)
    # inout: in, out
    # type: crk, lcc, hs, sr, cdmat, etc,
    # internal: internal name with stamp
    # public: name for public
    # funLayersList(df = rv$layersList,
    #               inout = 'in', type =  'hs',
    #               internal = newtifPath, public = input$in_sui_name)
    if(FALSE){
      cat('++++\n')
      print(df)
      cat('tempFolder: ', tempFolder, " inout: ", inout,
          " type: ", type, " internal: ", internal, " public: ", public, '\n')
    }

    if(nrow(df) != 0){
      pub2 <- ifelse(public %in% df$public,
                     yes = paste0(public, sample(LETTERS, 1)),
                     no = public)
    } else {
      pub2 <- public
    }

    df2 <- data.frame(id = nrow(df)+1, inout = inout,
                      type = type,
                      internal = internal,
                      public = pub2)
    #
    #     cat(' ++ Row to add: \n')
    #     print(df2)

    nll <- rbind.data.frame(df, df2)
    write.csv(nll, file.path(tempFolder, 'colaLayers.csv'), row.names = FALSE )

    if(COLA_DEBUG | devug){
      cat(' \n  Layer List: \n')
      print(nll[, c('id', 'inout', 'type', 'public', 'internal')])
    }
    return(nll)
  }



  makeLLExtent <- function(new  = NULL, old = NULL){
    # -72, 40, -70, 43
    if (is.null(old)){
      old <- c(xx = NA, xn = NA, yx = NA, yn = NA, crs = NA, NA)
    }

    old[1:4] <- as.numeric(old[1:4])
    if(!is.null(new)){
      new[1:4] <- as.numeric(new[1:4])
      newbb <- c(xx = max(old[1], new[1], na.rm = TRUE), xn = min(old[2], new[2], na.rm = TRUE),
                 yx = max(old[3], new[3], na.rm = TRUE), yn = min(old[4], new[4], na.rm = TRUE),
                 crs = na.omit(unique(c(old[5], new[5] )))[1])
      #cat(' LL extent - OLD: ', as.character(newbb), '\n')
      return(as.character(newbb))
    } else {
      #cat(' LL extent - OLD: ', as.character(old), '\n')
      return(as.character(old))
    }
  }

  makeLL <- function(lastLL = NULL, restore = FALSE){
    # https://rstudio.github.io/leaflet/morefeatures.html
    ll0 <- leaflet::leaflet()

    #"Habitat suitability", "Surface resistance", 'Kernels', 'Corridors', 'Prioritization', 'Points'
    grps <- c()
    bounds <<- makeLLExtent()
    {
      pdebug(devug = devug, sep = '\n-', pre = '\n Make LL\n',
             'rv$hs', 'file.exists(rv$hs)', 'rv$hsready',
             'rv$tif', 'file.exists(rv$tif)', 'rv$tifready', 'bounds'
      )

      ## Debug
      # rv <- list(path = '/data/temp/OK2024011614464605file3f679747355/')
      # rv$tif <- paste0(rv$path, 'in_lcc_fixedPQ2024011614471405file3f66bce19da.tif')
      # rv$crk <- paste0(rv$path, 'out_crk_PS2024011614474105file3f64ad67212.tif')
      # rv$prishp <- paste0(rv$path, 'out_pri_VL2024011614475305file3f6175e5eb2.shp')
      # rv$pritif <- paste0(rv$path, 'out_pri_VL2024011614475305file3f6175e5eb2.tif')

      hs_pal_name <- "viridis"
      sr_pal_name <- "magma"
      tif_pal_name <- "viridis"
      crk_pal_name <- "inferno"
      lcc_pal_name <- "plasma"

      # hs = "viridis" | sr "magma" | crk "inferno" | lcc "plasma"
      #leaflet::colorNumeric(palette = "magma", reverse = TRUE,
      #             domain= getMnMx(sh_sr[], na.rm = TRUE)+ 0.0,
      #             na.color = "transparent")

      if( (rv$hsready) ){
        pdebug(devug=devug,pre='\n  <-  HS\n',sep='\n-','rv$hs_pal','rv$hs_rng')

        grps <- c(grps, "Habitat suitability")

        if (rv$hs0 != rv$hs){
          rv$hs2s <- resampIfNeeded(rv$hs)
          rv$hs0 <- rv$hs
        }
        #rv <- list(hs2s = "/data/tempR//colaRDB2025012818465505//out_surface_SPY2025012818474205.tif")
        # rv <- list(hs2s = "C:/Users/gonza/AppData/Local/R/win-library/4.5/cola/sampledata/sampleTif.tif")
        rv$hs2s_sp <- terra::rast(rv$hs2s)
        rv$hs_rng2 <- c(0, max(getMnMx(rv$hs2s)))# hs = "viridis" | sr "magma" | crk "inferno" | lcc "plasma"
        rv$hs_pal2 <- leaflet::colorNumeric(palette = hs_pal_name, reverse = TRUE,
                                            domain = rv$hs_rng2 + c(0.001, 0.0),
                                            na.color = "transparent")
        bounds <<- makeLLExtent(old = bounds,
                                new = c(rv$hs2s_sp %>% st_bbox() %>% as.character() %>% as.numeric(),
                                        terra::crs(rv$hs2s_sp, proj = TRUE))
        )

        # pdebug(devug = devug, sep = '\n-', pre = '-', '(rv$hs)', 'rv$hs2s')

        suppressWarnings(
          ll0 <- ll0 %>% addRasterImage(x = rv$hs2s_sp,
                                        colors = rv$hs_pal2,
                                        opacity = .7,
                                        group = "Habitat suitability",
                                        layerId = "HabitatSuitability") %>%
            addLegend(pal = rv$hs_pal2, values = rv$hs_rng2 + c(0.001, 0.0),
                      group = "Habitat suitability", layerId = "Habitat suitability",
                      position = 'bottomleft', title = "Suitability"#, opacity = .3
                      #, labFormat = labelFormat(transform = function(x) sort(x, decreasing = TRUE))
            )
        )

        #inPoints <<- input$in_points_ly
        #pdebug(devug = devug, pre = '\n', sep = '\n-', '(rv$hs)', 'rv$hs2s', 'rv$point_choices', "input$in_points_ly", 'inPoints')
        # rv$point_choices <<- unique(c(rv$point_choices, 'HabitatSuitability'))
        # updateSelectizeInput(session, inputId = "in_points_ly",
        #                      selected = 'HabitatSuitability',
        #                      choices = rv$point_choices,
        #                      server = TRUE)
        pdebug(devug = devug, pre = 'HS PRE \n', sep = '\n-', 'rv$point_choices', 'bounds')
      }

      if(rv$tifready){
        grps <- c(grps, "Surface resistance")

        pdebug(devug=devug,pre='\n MakeLL - TIF PRE', sep='\n',
               'rv$tiforig','rv$tif0', 'rv$tif0 != rv$tiforig', 'rv$tif2s', 'rv$tif_rng2')

        if (!(rv$tif0 == rv$tif)){
          rv$tif2s <- resampIfNeeded(rv$tif)
          rv$tif0 <- rv$tif
        }
        #rv <- list(tif2s = "/data/tempR//colaRDB2025012818465505//out_surface_SPY2025012818474205.tif")
        rv$tif2s_sp <- terra::rast(rv$tif2s)
        rv$tif_rng2 <- getMnMx(rv$tif2s) + 0.0 # hs = "viridis" | sr "magma" | crk "inferno" | lcc "plasma"
        #
        rv$tif_rng2 <- c(max(0, rv$tif_rng2[1]), rv$tif_rng2[2])

        rv$tif_pal2 <-leaflet::colorNumeric(palette = tif_pal_name, reverse = TRUE,
                                            domain = rv$tif_rng2 + 0.0,
                                            na.color = "transparent")
        #pdebug(devug=devug,pre='\n MakeLL - TIF', sep='\n','rv$tiforig','rv$tif0', ' rv$tif0 != rv$tiforig', 'rv$tif2s', 'rv$tif_rng2')
        bounds <<- makeLLExtent(old = bounds,
                                new = c(rv$tif2s_sp %>% st_bbox() %>% as.character() %>% as.numeric(),
                                        terra::crs(rv$tif2s_sp, proj = TRUE)))

        suppressWarnings(

          ll0 <- ll0 %>%
            addRasterImage(rv$tif2s_sp, colors = rv$tif_pal2,
                           opacity = .7,
                           group = "Surface resistance",
                           layerId = "Surfaceresistance") %>%

            addLegend(pal = rv$tif_pal2, values = rv$tif_rng2,
                      group = "Surface resistance",
                      layerId = "Surfaceresistance",
                      position = 'bottomleft', title = "Resistance"#, opacity = .3
                      #, labFormat = labelFormat(transform = function(x) sort(x, decreasing = TRUE))
            )
        )

        #pdebug(devug = devug, pre = '\n', sep = '\n-', 'rv$tif', 'rv$point_choices', "input$in_points_ly", 'bounds')
        # rv$point_choices <- unique(c(rv$point_choices, 'SurfaceResistance'))
        # updateSelectizeInput(session, "in_points_ly",
        #                      choices = rv$point_choices,
        #                      selected = 'SurfaceResistance',
        #                      server = TRUE)
        # pdebug(devug = devug, pre = '\n', sep = '\n-', 'rv$point_choices')
        #pdebug(devug = devug, pre = '\n', sep = '\n-', 'rv$tif', 'rv$point_choices', "input$in_points_ly", 'bounds')
        pdebug(devug=devug,pre='\n MakeLL - TIF POST', sep='\n',
               'rv$tiforig','rv$tif0', 'rv$tif0 != rv$tiforig', 'rv$tif2s', 'rv$tif_rng2')
      }

      if((rv$crkready)){
        grps <- c(grps, 'Kernels')

        pdebug(devug=devug,pre='\n MakeLL - KERNELS PRE', sep='\n',
               'rv$crk','rv$crk0')

        if (rv$crk0 != rv$crk){
          rv$crk2s <- resampIfNeeded(rv$crk)
          rv$crk0 <- rv$crk
        }
        rv$crk2s_sp <- terra::rast(rv$crk2s)
        rv$crk_rng2 <- getMnMx(rv$crk2s) + 0.000 # hs = "viridis" | sr "magma" | crk "inferno" | lcc "plasma"
        #print(rv$crk_rng2)
        rv$crk_pal2 <-leaflet::colorNumeric(palette = crk_pal_name, reverse = TRUE,
                                            domain = rv$crk_rng2 + c(0.001, 0),
                                            na.color = "transparent")
        # bounds <<- makeLLExtent(old = bounds,
        #                         new = c(rv$crk2s_sp %>% st_bbox() %>% as.character() %>% as.numeric(),
        #                                 terra::crs(rv$crk2s_sp, proj = TRUE)))

        suppressWarnings(
          ll0 <- ll0 %>% addRasterImage(rv$crk2s_sp, colors = rv$crk_pal2, opacity = .7,
                                        group = "Kernels", layerId = "Kernels") %>%
            addLegend(pal = rv$crk_pal2, values = rv$crk_rng2 + c(0.001, 0),
                      layerId = "Kernels", group = "Kernels",
                      position = 'bottomleft', title = "Kernels"#, opacity = .3
                      #, labFormat = labelFormat(transform = function(x) sort(x, decreasing = TRUE))
            )
        )
        pdebug(devug=devug,pre='\n MakeLL - KERNELS POST', 'bounds')
      }

      if((rv$lccready)){

        pdebug(devug=devug,pre='\n MakeLL - LCC ',sep='\n','rv$lcc')
        # rv <- list(lcc = '/data/temp/YM2024011518570905file1a4cf94fe3cee0//out_lcc_XL2024011518571705file1a4cf962d6830f.tif')

        grps <- c(grps, 'Corridors')

        if (rv$lcc0 != rv$lcc){
          rv$lcc2s <- resampIfNeeded(rv$lcc)
          rv$lcc0 <- rv$lcc
        }
        rv$lcc2s_sp <- terra::rast(rv$lcc2s)
        rv$lcc_rng2 <- getMnMx(rv$lcc2s) + 0.001 # hs = "viridis" | sr "magma" | crk "inferno" | lcc "plasma"
        rv$lcc_pal2 <-leaflet::colorNumeric(palette = 'plasma', reverse = TRUE,
                                            domain = rv$lcc_rng2 + c(0.001, 0),
                                            na.color = "transparent")
        # bounds <<- makeLLExtent(old = bounds,
        #                         new = c(rv$lcc2s_sp %>% st_bbox() %>% as.character() %>% as.numeric(),
        #                                 terra::crs(rv$lcc2s_sp, proj = TRUE)))

        suppressWarnings(
          ll0 <- ll0 %>% addRasterImage(rv$lcc2s_sp, colors = rv$lcc_pal2, opacity = .7,
                                        group = "Corridors", layerId = "Corridors") %>%
            addLegend(pal = rv$lcc_pal2, values = rv$lcc_rng2 + c(0.001, 0),
                      layerId = "Corridors", group = "Corridors",
                      position = 'bottomleft', title = "Corridors"#, opacity = .3
                      #, labFormat = labelFormat(transform = function(x) sort(x, decreasing = TRUE))
            )
        )
        pdebug(devug=devug,pre='\n MakeLL - LCC POST',sep='\n','rv$lcc', 'bounds')
      }

      if((rv$priready)){

        #rv$pritif <- out_crk
        #rv$pritif_sp <- terra::rast(rv$pritif); #plot(newtif)
        #rv$prishp_sp <- sf::read_sf(rv$prishp); #plot(newtif)

        grps <- c(grps, 'Prioritization')

        if (rv$pritif0 != rv$pritif){
          rv$pritif2s <- resampIfNeeded(rv$pritif)
          rv$pritif0 <- rv$pritif
        }
        rv$pritif2s_sp <- terra::rast(rv$pritif2s)
        rv$pritif_rng2 <- getMnMx(rv$pritif2s) + 0.001 # hs = "viridis" | sr "magma" | crk "inferno" | lcc "plasma"
        rv$pritif_pal2 <- leaflet::colorNumeric(palette = 'Blues', reverse = FALSE,
                                                domain = rv$pritif_rng2 + 0.0,
                                                na.color = "transparent")

        if(is.null(rv$prishp_sp$cp1)){
          rv$prishp_sp$cp1 <- 1:nrow(rv$prishp_sp)
        }
        rv$prishp_sp$ID <- order(rv$prishp_sp$cp1)
        if(any(class(rv$prishp_sp) %in% 'SpatVector')){
          rv$prishp_sp <- sf::st_as_sf(rv$prishp_sp)
        }
        rv$prishp_wgs <- st_transform(rv$prishp_sp, '+proj=longlat +datum=WGS84')
        patchTif <- (gsub('out_pri_', 'out_pri_patch_', rv$pritif))
        patchTifR <- rast(patchTif)
        bounds <- makeLLExtent(old = bounds,
                               new = c(rv$pritif2s_sp %>% st_bbox() %>% as.character() %>% as.numeric(),
                                       terra::crs(rv$pritif2s_sp, proj = TRUE)))


        patchpal <- colorBin(palette = "Dark2", domain = c(1, max(getMnMx(patchTif))), bins = c( 1, 43),
                             reverse = FALSE, na.color = "transparent")

        ll0 <- ll0 %>%
          addRasterImage(rv$pritif_sp, colors = rv$pritif_pal2, opacity = .5,
                         group = "Prioritization", layerId = "Priorit. corr") %>%
          addRasterImage(patchTifR, colors = patchpal,
                         opacity = .5, group = "Prioritization", layerId = "Priorit. patch") %>%
          addCircleMarkers(data = rv$prishp_wgs, label = ~ID, group = 'Prioritization', radius = 5, color = 'red') %>%
          addLegend(pal = rv$pritif_pal2, values = rv$pritif_rng2,
                    layerId = "Prioritization", group = "Prioritization",
                    position = 'bottomleft', title = "Prioritization"#, opacity = .3
                    #, labFormat = labelFormat(transform = function(x) sort(x, decreasing = TRUE))
          )
      }

      if((rv$ptsready)){
        grps <- c(grps, 'Points')
        #rv$pts_sp$ID <- 1:nrow(rv$pts_sp)
        # if(is.null(rv$pts_sp$sortID)) {
        #   rv$pts_sp$sortID <- 1:nrow(rv$pts_sp)
        #   }
        # points_shp <- sf::read_sf('C:/cola/colaYBD2025080720231805//out_simpts_GAN2025080720234205.shp')
        # points_shp <- sf::read_sf('C:/cola/Anoa/Anoa_present_ardianti.shp')
        # points_shp$sortID <- 1:nrow(points_shp)
        # bbWGS <- 9999999
        if( is.null(rv$pts_sp_gcs) ){
          #if ( !any(grepl('ID\\["EPSG",4326\\]\\]', sf::st_crs(points_shp))) ){
          cat(' Projecting points to EPSG4326 -- \n')
          rv$pts_sp_gcs <<- sf::st_transform(rv$pts_sp, crs = sf::st_crs("+proj=longlat +datum=WGS84"))
          #}
        }
        # print('8888  rv$pts_sp_gcs in makeLL' )
        # print(sf::st_crs(rv$pts_sp_gcs))
        # print(rv$pts_sp_gcs)
        # #outshp$shp <- st_transform(outshp$shp, crs = sf::st_crs(rastTemp))
        # print(9999)
        bounds <- makeLLExtent(old = bounds,
                               new = c(rv$pts_sp_gcs %>% st_bbox() %>% as.character() %>% as.numeric(),
                                       terra::crs(rv$pts_sp_gcs, proj = TRUE)))
        ll0 <- ll0 %>% addCircleMarkers(data = rv$pts_sp_gcs, #label = ~sortID,
                                        group = 'Points', radius = 5)
      }
    }

    pdebug(devug=devug,pre='\n end groups - pre  ',
           sep='\n','rv$lcc', 'grps', 'bounds')

    grps <<- rev(grps)
    if( length(grps) != 0){

      ll0 <- ll0 %>%leaflet::addTiles() %>% #clearBounds() %>%
        leaflet::addLayersControl(baseGroups = c("OpenStreetMap", "Esri.WorldImagery"),
                                  overlayGroups = rev(grps),
                                  options = leaflet::layersControlOptions(collapsed = FALSE)) %>%
        leaflet::addProviderTiles( "Esri.WorldImagery", group = "Esri.WorldImagery" ) %>%
        leaflet::addMeasure( position = "topright",
                             primaryLengthUnit = "kilometers", primaryAreaUnit = "sqkilometers",
                             activeColor = "#3D535D",completedColor = "#7D4479") %>%
        leaflet::addMiniMap( tiles = leaflet::providers$Esri.WorldStreetMap, toggleDisplay = TRUE)

      # grps <- c("Habitat suitability", "Surface resistance", "Corridors", "Kernels", 'Points')
      # grps <- c("Surface resistance", "Corridors", "Kernels", 'Points')
      # grps <- c("Surface resistance", "Kernels", 'Points')

      (grpTIF <<- rev(grps[grps != 'Points'])) # Layers to hide
      if(length(grpTIF) > 1){
        #(hideGr <<- grpTIF[2:(length(grpTIF))])
        if(!is.null(lastLL)){
          hideGr <<- setdiff(grpTIF, lastLL)
          ll0 <- ll0 %>% hideGroup(hideGr)
        } else {
          ll0
        }
      }
      pdebug(devug = devug, sep = '\n', pre = '\n', 'grps', 'grpTIF', 'hideGr')
    }

    if (FALSE){

      # if(TRUE){
      #  setwd('/data/temp/DE2023090812244005file12665b147993/')
      #  pts_sp = sf::read_sf('out_simpts_TV2023090812282705file126638a90d5c.shp') # path
      #  pts_sp@data$ID <- 1:nrow(pts_sp)
      #  pts_sp <- spTransform(pts_sp, crs = sf::st_crs("+proj=longlat +datum=WGS84"))
      #  rv <<- list(
      #   hs_sp = terra::rast('in_surface_TV2023090812282705file126638a90d5c.tif'), # path
      #   tif_sp =terra::rast('out_surface_TV2023090812282705file126638a90d5c.tif'), # path
      #   lcc_sp =terra::rast('out_lcc_LV2023090813140005file12667acee23d.tif'), # spatial object
      #   crk_sp =terra::rast('out_crk_PM2023090813154705file126665ed88ec.tif') # spatial object
      #  )

      #  setwd('/data/temp/LG2023100214170305file84944f27902c/')
      # rv <<- list( edi_sp =terra::rast('in_edit_fixed_KN2023100214171605file849445dd4363c.tif'))

      #  rv$pts_sp <- pts_sp
      #  #rv$hs_sp <- 100 - rv$tif_sp
      #
      #  rv$hs_rng <- range(rv$tif_sp[], na.rm = TRUE)
      #  rv$tif_rng <- range(rv$tif_sp[], na.rm = TRUE)
      #  rv$lcc_rng <- range(rv$lcc_sp[], na.rm = TRUE)
      #  rv$crk_rng <- range(rv$crk_sp[], na.rm = TRUE)
      #
      #  ## Color pal
      #  rv$hs_pal <-leaflet::colorNumeric(palette = "Accent", reverse = TRUE,
      #               domain = rv$hs_rng, na.color = "transparent")
      #  rv$tif_pal <-leaflet::colorNumeric(palette = "RdYlBu", reverse = TRUE,
      #               domain = rv$tif_rng, na.color = "transparent")
      #  rv$lcc_pal <-leaflet::colorNumeric(palette = "magma", reverse = TRUE,
      #               domain = rv$lcc_rng+0.0, na.color = "transparent")
      #  rv$crk_pal <-leaflet::colorNumeric(palette = "magma", reverse = TRUE,
      #               domain = rv$crk_rng+0.0, na.color = "transparent")
      #  rv$hs <- rv$tif <- rv$lcc <- rv$crk <- rv$pts <- 1
      #  makeLL(rv)
      # }
    }

    if(restore){

      cat('  ||| MakeLL Bounds:', bounds, '\n')
      # bounds <- c(-1011502.66075314, 2189890.4949304, -626929.084803771, 2466617.55189242, terra::crs(rast('C:/cola/colaLXO2025072217492405/out_crk_CAB2025072217513605.tif'), proj = TRUE))
      CN <- matrix(as.numeric(bounds[1:4]), nrow = 2, byrow = T)
      pt0 <- st_sfc(st_point(cbind(CN[1], CN[2])),
                    st_point(cbind(CN[3], CN[4])),
                    crs = bounds[5]) #
      bbWGS <- sf::st_transform(pt0, crs = 4326)
      ll0 <- ll0 %>% fitBounds( bbWGS[[1]][1], bbWGS[[1]][2], bbWGS[[2]][1], bbWGS[[2]][2])
    }
    #cat('  ||| MakeLL Bounds:', bbWGS, '\n')

    rv$ll <- ll0
    updateLL(ll0)
    return(ll0)
  } # llz <- makeLL()



  updateLL <- function(ll){
    output$ll_map_cdp <- output$ll_map_ear <- output$ll_map_pri <- output$ll_map_lcc <-
      output$ll_map_crk <- output$ll_map_map <- output$ll_map_plot <-
      output$ll_map_edi <- output$ll_map_dist <-
      output$ll_map_points <- output$ll_map_h2r <- leaflet::renderLeaflet({
        ll
      })

    ## add draw tools to scenarios and comparisson
    output$ll_map_com <- output$ll_map_edi <- leaflet::renderLeaflet({ ll %>%
        leaflet.extras::addDrawToolbar(singleFeature = FALSE,
                                       targetGroup='draw', polylineOptions = T,
                                       rectangleOptions = T, circleOptions = T,
                                       markerOptions = T, circleMarkerOptions = F,
                                       editOptions = leaflet.extras::editToolbarOptions())
    })
  }

  output$ll_map_eeu <- output$ll_map_pri_prev <- leaflet::renderLeaflet({ leaflet::leaflet() %>% leaflet::addTiles() })
  output$ll_map_show <- leaflet::renderLeaflet({ ll_sh })
  output$ll_map_showPriv <- leaflet::renderLeaflet({ llmap })

  updateParamsTEXT <- function(params_txt = params_txt,
                               start = FALSE, pprint = FALSE,
                               hs = FALSE, sr = FALSE,
                               pts = FALSE, dst = FALSE,
                               lcc = FALSE, crk = FALSE){
    # hs = FALSE; sr = FALSE; pts = FALSE; lcc = FALSE; crk = FALSE

    color_darkgreen_hex <- '#006400'
    color_darkred_hex <- '#FF0000'

    readyMsg <- paste0("<font color=\"", color_darkgreen_hex,"\"><b> Ready</b></font>")
    notReadyMsg <- paste0("<font color=\"", color_darkred_hex,"\"><b> Not ready</b></font>")


    # if( pprint){
    #  print('======== Params Before')
    #  print(rbind(do.call(cbind, params_txt),do.call(cbind, params_txt_loc)))
    # }

    if (start){
      output$out_par_surA <- renderText({ paste0("Input: Habitat suitability", notReadyMsg)})
      output$out_par_ptsA <- renderText({paste0("Input: Raster ", notReadyMsg)})
      output$out_par_prioA <<- output$out_par_ediA <<- output$out_par_lccB <<- output$out_par_crkB <<-
        renderText({paste0("Input: Surface resistance", notReadyMsg)})
      output$out_par_lccA <- output$out_par_crkA <- renderText({ paste0("Input: Points", notReadyMsg)})
      output$out_par_prioB <- renderText({ paste0("Input: Corridors", notReadyMsg)})
      output$out_par_prioC <- renderText({ paste0("Input: Kernels", notReadyMsg)})


      output$out_par_distA <- renderText({ paste0("Input: Surface resistance", notReadyMsg)})
      output$out_par_distB <- renderText({ paste0("Input: Points", notReadyMsg)})
      output$out_par_distC <- renderText({ paste0("Output: Distance", notReadyMsg)})

      output$out_par_cdpoA <- renderText({ paste0("Input: Points", notReadyMsg)})
      output$out_par_cdpoB <- renderText({ paste0("Input: Distance matrix", notReadyMsg)})
    }

    params_txt_loc <- params_txt
    hs <<- params_txt_loc$hs <- (hs | params_txt_loc$hs)
    sr <<- params_txt_loc$sr <- (sr | params_txt_loc$sr)
    params_txt <<- params_txt_loc

    ## Turn labels to 'ready'
    if( hs ){
      output$out_par_surA <- renderText({ paste0("Input: Habitat suitability", readyMsg)})
      output$out_par_ptsA <- renderText({paste0("Input: Raster ", readyMsg)})
    }

    if( sr ){
      output$out_par_distA <<- output$out_par_prioA <<- output$out_par_ediA <<- output$out_par_lccB <<- output$out_par_crkB <<-
        renderText({paste0("Input: Surface resistance", readyMsg)})
      output$out_par_ptsA <- renderText({paste0("Input: Raster ", readyMsg)})
    }

    if( pts ){
      output$out_par_cdpoA <- output$out_par_distB <- output$out_par_lccA <- output$out_par_crkA <- renderText({ paste0("Input: Points", readyMsg)})
    }

    if( dst ){
      output$out_par_cdpoB <- renderText({ paste0("Input: Distance", readyMsg)})
      output$out_par_distC <- renderText({ paste0("Output: Distance", readyMsg)})
    }

    if( lcc ){
      output$out_par_prioB <- renderText({ paste0("Input: Corridors", readyMsg)})
    }

    if( crk ){
      output$out_par_prioC <- renderText({ paste0("Input: Kernels", readyMsg)})
    }

    return(params_txt_loc)
    # paste0("Input: Habita
  }

  output$vout_com <- renderText({isolate('Waiting for inputs')})

  updateVTEXT <- function(txt, devug = FALSE){
    if(devug){print(txt)}
    output$vout_era <- output$vout_cdp <- output$vout_h2r <- output$vout_pri <- output$vout_points <-
      output$vout_dist <- output$vout_crk <- output$vout_cdpop <- output$vout_com1 <-
      output$vout_lcc <- output$vout_edi <- renderText({isolate(txt)})
  }

  output$distPlot <- renderPlot({
    x  <- faithful[, 2]
    bins <- seq(min(x), max(x), length.out = input$bins + 1)
    hist(x, breaks = bins, col = "darkgray", border = "white", main = input$title)
  })

  output$vout_eeinfo <- renderText({isolate('Connect to EE to see your consumption')})



  # RV Reactive VALUES ------------
  rv <<- reactiveValues(
    layersList = data.frame(
      # id = NULL, inout = NULL, type = NULL,
      # internal = NULL, public = NULL
    ),
    sessionID = sessionID,
    tempFolder = tempFolder,

    data = NULL,
    orig = NULL,

    refresh = 0,
    cdpopRun = NULL, out_cdpop_files = c(''),

    log = paste0('Your session ID: ', sessionID, '\nWaiting for inputs ... '),

    llmap0 = leaflet::leaflet() %>%leaflet::addTiles(),

    surfmap = NULL, pointsmap = NULL,
    distmap = NULL, distrast = NULL, distshp = NULL,

    point_choices = NULL,

    ## Check readyness ... T or F
    hsready = FALSE,
    editready = FALSE,
    tifready = FALSE,
    ptsready = FALSE,
    cdmready = FALSE,
    lccready = FALSE,
    crkready = FALSE,
    priready = FALSE,
    sceready = FALSE,
    comready = FALSE,

    ## Spatial file paths
    hs = NULL, # path
    tiforig = NULL, # path
    tif = NULL, # path
    edi = NULL, # path
    pts = NULL, # path
    shp = NULL, # spatial object
    lcc = NULL, # spatial object
    crk = NULL, # spatial object
    pritif = NULL, # spatial object
    prishp = NULL, # spatial object
    cdm = NULL, # csv
    com = NULL, # csv

    ## Spatial file 2 show (2s) paths --- resampled file path
    hs2s = NULL, # path
    tiforig2s = NULL, # path
    tif2s = NULL, # path
    edi2s = NULL, # path
    pts2s = NULL, # path
    shp2s = NULL, # path
    lcc2s = NULL, # path
    crk2s = NULL, # path
    pritif2s = NULL, # path
    cdm2s = NULL, # csv

    ## Original spatial file 2 show (2s) paths -- for avoid overt
    hs0 = "", # path
    tiforig0 = "", # path
    tif0 = "", # path
    edi0 = "", # path
    pts0 = "", # path
    shp0 = "", # path
    lcc0 = "", # path
    crk0 = "", # path
    pritif0 = "", # path
    com0 = "", # path
    cdm0 = "", # csv

    ## Spatial objects -- sf objects
    hs_sp = NULL, # spatial object
    edi_sp = NULL, # spatial object
    tif_sp = NULL, # spatial object
    pts_sp = NULL, # spatial object
    pts_sp_gcs = NULL, # spatial object
    lcc_sp = NULL, # spatial object
    crk_sp = NULL, # spatial object
    pritif_sp = NULL, # spatial object
    cdm_sp = NULL, # csv
    cdp_sp = NULL,

    ## Spatial objects to show -- sf objects
    hs2s_sp = NULL, # spatial object
    edi2s_sp = NULL, # spatial object
    tif2s_sp = NULL, # spatial object
    pts2s_sp = NULL, # spatial object
    lcc2s_sp = NULL, # spatial object
    crk2s_sp = NULL, # spatial object
    pritif2s_sp = NULL, # spatial object
    cdm2s_sp = NULL, # csv

    ## Color pal
    hs_pal = NULL, # color pallete
    tif_pal = NULL, # color pallete
    shp_pal = NULL, # color pallete
    lcc_pal = NULL, # color pallete
    pritif_pal = NULL, # color pallete
    crk_pal = NULL, # color pallete
    crk_pal2 = NULL, # color pallete
    crk_quan = NULL, # color pallete

    # SessionIDs
    inLccSessID = NULL,
    incrkSessID = NULL,
    inDistSessID = NULL,
    inPointsSessID = NULL,
    inSurSessID = NULL,
    inProjSessID = NULL,

    newtifPath = NULL,
    newtifPath_pts = NULL,
    newtifPath_dist = NULL,
    newshpPath_dist = NULL,

    tifpathlcc = NULL,
    tifpathcrk = NULL,
    tifpathlccfix = NULL,
    tifpathcrkfix = NULL,

    # Projection
    # inProjSessID
    crs_db = NULL,
    crs_pts_temp = "",
    crs_pts = "",
    crs_tif_temp = "",
    crs_tif = "",

    # EE
    eecola = COLA_EE == 1,
    eeparamsccdtable = NULL,
    eecovstable = NULL,

    last = NULL)

  # rv <- list()

  rv$sessionID <- sessionID
  rv$tempFolder <- tempFolder

  llmap <<- leaflet::leaflet() %>%leaflet::addTiles() %>%
    leaflet::addLayersControl(baseGroups = c("OpenStreetMap", "Esri.WorldImagery"),
                              options = leaflet::layersControlOptions(collapsed = FALSE)) %>%
    leaflet::addProviderTiles( "Esri.WorldImagery", group = "Esri.WorldImagery" ) %>%
    leaflet::addMeasure( position = "topright",
                         primaryLengthUnit = "kilometers", primaryAreaUnit = "sqkilometers",
                         activeColor = "#3D535D",completedColor = "#7D4479") %>%
    # leaflet.extras::addDrawToolbar(singleFeature = FALSE,
    #                targetGroup='draw', polylineOptions = TRUE,
    #                rectangleOptions = TRUE, circleOptions = TRUE,
    #                markerOptions = TRUE, circleMarkerOptions = F,
    #                editOptions = leaflet.extras::editToolbarOptions()) %>%
    leaflet::addMiniMap( tiles = leaflet::providers$Esri.WorldStreetMap, toggleDisplay = TRUE)


  rv$llmap0 <- rv$llmap <- llmap

  # rv$llmap rv$hsready rv$tifready rv$ptsready
  # ll_map_corr lcc vout_corr in_lcc_3 4 5
  # ll_map_crk crk vout_crk in_crk_3 4
  # ll_map_plot ll_map_map
  # rv$hsready = FALSE
  # rv$tifready = FALSE
  # rv$ptsready = FALSE
  output$ll_coord <- leaflet::renderLeaflet({ rv$llmap })
  updateLL(rv$llmap)
  updateVTEXT(rv$log) #'Waiting for inputs')
  params_txt <- list(hs = FALSE, sr = FALSE, pts = FALSE, lcc = FALSE, crk = FALSE)
  params_txt <- updateParamsTEXT(params_txt = params_txt, start = TRUE)

  output$hccdpop1 <- output$hccdpop2 <- output$hccdpop3 <- highcharter::renderHighchart({ highchart() })
  output$hccomp1 <- output$hccomp2 <- highcharter::renderHighchart({ highchart() })


  # output$ll_map_lcc <- output$ll_map_crk <- output$ll_map_map <- output$ll_map_plot <-
  #  output$ll_map_dist <- output$ll_map_points <- output$ll_map_h2r <- leaflet::renderLeaflet({
  #  rv$llmap
  # })

  # vtext <- "Waiting for the habitat sutiability TIF"
  # output$vout <- renderText({isolate(vtext)})
  #
  # vout_points <- "Waiting for the surface resistance TIF"
  # output$vout_points <- renderText({isolate(vout_points)})
  #
  # vout_dist <- "Waiting for the surface resistance TIF and points"
  # output$vout_dist <- renderText({isolate(vout_dist)})
  #
  # vout_crk <- "Waiting for the surface resistance TIF and points"
  # output$vout_crk <- renderText({isolate(vout_crk)})
  #
  # vout_lcc <- "Waiting for the surface resistance TIF and points"
  # output$vout_lcc <- renderText({isolate(vout_lcc)})


  # SRV FIX PROJ ------------------
  # in_uncrs_pts in_uncrs_tif coo_pts coo_pts ll_coord | pts_uncrs
  # selectizeInput("sel_crs", "Select", choices = NULL), #

  updateSelectizeInput(session, inputId = 'sel_crs',
                       choices = c("", crs_df$label),
                       selected = NA, server = TRUE)

  updateSelectizeInput(session, inputId = 'sel_crsvect',
                       choices = c("", crs_df$label),
                       selected = NA, server = TRUE)

  ## Load points layer
  observeEvent(input$in_uncrs_pts, {
    if (!dir.exists(tempFolder)) {dir.create(tempFolder)}

    invisible(suppressWarnings(
      tryCatch(file.remove(c(rv$crs_pts_orig, rv$crs_pts)),
               error = function(e) NULL)))
    tempID <-sessionIDgen()
    rv$crs_pts_orig <- input$in_uncrs_pts$datapath
    rv$crs_pts <- file.path(tempFolder, paste0('/in_uncrs_',
                                               tempID, '_', basename(rv$crs_pts_orig)))
    pdebug(devug=devug,pre='\n\t Load uncrs PTS\n', sep='\n','rv$crs_pts_orig', 'rv$crs_pts')
    file.copy(rv$crs_pts_orig, rv$crs_pts);
    #rv$log <- paste0(rv$log, '\nUpdating raster: making pixels squared,-9999 as no data and checking coordinates systems');updateVTEXT(rv$log) # _______

    #rv <- list(crs_pts = '~/small_test_10pts.xy')
    rv$pts_uncrs <- read.csv(rv$crs_pts)
    rv$pts_uncrs$lng <- rv$pts_uncrs[, grep('[xX]',colnames(rv$pts_uncrs))[1]]
    rv$pts_uncrs$lat <- rv$pts_uncrs[, grep('[yY]',colnames(rv$pts_uncrs))[1]]
    rv$pts_uncrs <- st_as_sf(rv$pts_uncrs, coords=c("lng","lat"))
    #coordinates(rv$pts_uncrs) =~ lng + lat
    rv$pts_uncrs_extent <- as.polygons(terra::ext(rv$pts_uncrs))
    #plot(rv$pts_uncrs)
    #plot(pts_uncrs_extent, add = TRUE)
  })

  ## Load raster layer
  observeEvent(input$in_uncrs_tif, {
    if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
    invisible(suppressWarnings(
      tryCatch(file.remove(c(rv$crs_tif_orig, rv$crs_tif)),
               error = function(e) NULL)))
    tempID <- sessionIDgen()
    rv$crs_tif_orig <- input$in_uncrs_tif$datapath
    rv$crs_tif <- file.path(tempFolder,
                            paste0('/in_uncrs_', tempID, '_', basename(rv$crs_tif_orig)))
    pdebug(devug=devug,sep='\n\t Load uncrs TIF', pre='','rv$crs_tif_orig', 'rv$crs_tif')
    file.copy(rv$crs_tif_orig, rv$crs_tif);

    #rv$log <- paste0(rv$log, '\nUpdating raster: making pixels squared,-9999 as no data and checking coordinates systems');updateVTEXT(rv$log) # _______
    rv$tif_uncrs <- terra::rast(rv$crs_tif)
    rv$tif_uncrs_extent <- as.polygons(terra::ext(rv$tif_uncrs))
    #plot(rv$pts_uncrs)
  })

  # ## FIX THIS ----
  # # upload uncrs tif
  observeEvent(input$coo_tif, {
    ## Create an ID
    if(input$sel_crs != '' | input$sel_crsvect != '') {
      if(is.null(rv$inProjSessID)){
        rv$inProjSessID <- sessionIDgen()
      }
      change <<- 0

      if(input$sel_crs != '') {
        crs_selected <<- crs_df$crs_code[crs_df$label %in% input$sel_crs]
      }
      if(input$sel_crsvect != '') {
        crs_selected2 <<- crs_df$crs_code[crs_df$label %in% input$sel_crsvect]
      }
      # (crs_selected <- crs_df$crs_code[grep('Asia_South_Albers_Equal_Area_Conic', crs_df$label)])
      # Asia_South_Albers_Equal_Area_Conic
      # print(crs_selected)
      pdebug(devug=devug,sep='\n',pre='\n---- uncrs_pts \n','crs_selected') # _____________

      output$ll_coord <- leaflet::renderLeaflet({

        llcrs <- llmap

        if(!is.null(rv$tif_uncrs_extent) & exists(crs_selected)){
          # tif_uncrs_extent_p <- SpatialPolygonsDataFrame(
          #  rv$tif_uncrs_extent, data.frame(ID = 1))
          tif_uncrs_extent_p <- sf::st_as_sf(rv$tif_uncrs_extent)
          # tif_uncrs_extent_p@proj4string <- CRS(crs_selected)
          st_crs(tif_uncrs_extent_p) <- crs_selected
          tif_uncrs_extent_p <- sf::st_transform(tif_uncrs_extent_p,
                                                 crs = sf::st_crs("+proj=longlat +datum=WGS84"))

          llcrs <- llcrs %>% leaflet::addPolygons(data = tif_uncrs_extent_p) %>%
            addLegend("bottomright", colors = c("blue"), labels = c("Raster"), opacity = 1)
        }


        if(!is.null(rv$pts_uncrs_extent) & exists('crs_selected2')){
          pts_uncrs_extent_p <- sf::st_as_sf(rv$pts_uncrs_extent)
          st_crs(pts_uncrs_extent_p) <- (crs_selected2)
          pts_uncrs_extent_p <- sf::st_transform(pts_uncrs_extent_p,
                                                 crs = sf::st_crs("+proj=longlat +datum=WGS84"))

          pts_uncrs_p <- rv$pts_uncrs
          #pts_uncrs_p@proj4string <- CRS(crs_selected)
          st_crs(pts_uncrs_p) <- (crs_selected2)
          pts_uncrs_p <- sf::st_transform(pts_uncrs_p, crs = sf::st_crs("+proj=longlat +datum=WGS84"))
          #pts_uncrs_p@data[, c('x0', 'y0')] <- st_coordinates(pts_uncrs_p)
          pts_uncrs_p$x0<- st_coordinates(pts_uncrs_p)[, 1]
          pts_uncrs_p$y0<- st_coordinates(pts_uncrs_p)[, 2]

          llcrs <- llcrs %>% addCircleMarkers(data = pts_uncrs_p,
                                              lng = ~x0, lat = ~y0, color = 'red') %>%
            addPolygons(data = pts_uncrs_extent_p,color = 'red', fillColor = 'red') %>%
            addLegend("bottomright", colors = c("red"), labels = c("Points"), opacity = 1)
        }

        llcrs
      })

      # crs_db = NULL, # crs_pts_temp = "", # crs_pts = "",
      # crs_tif_temp = "", # crs_tif = "",

      # input$sel_crs # "" # input$in_uncrs_pts # input$in_uncrs_tif
      # input$coo_pts # input$coo_pts
    }
  })

  ## Run the CRS assign button to a vect layer. Crate a projected raster
  observeEvent(input$coo_pts, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      if(!is.null(rv$pts_uncrs_extent) & exists('crs_selected2')){

      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })

  observeEvent(input$sel_crs, {
    # rv$crs_tif
    if(!is.null(rv$tif_uncrs_extent) & input$sel_crs != '' &
       (input$sel_crs %in% crs_df$label)) {

      output$ll_coord <- leaflet::renderLeaflet({

        message(input$sel_crs)
        # ESRI:102012

        # rv <- list(crs_tif = 'C:/cola/colaNHZ2026082508445005///in_uncrs_YVD2026082508462505_0.tif')
        # input <- list(sel_crs = "ESRI:102012  --  Asia_Lambert_Conformal_Conic  --  projected_crs")
        # tif_uncrs_extent_p <- SpatialPolygonsDataFrame(
        #  rv$tif_uncrs_extent, data.frame(ID = 1))

        # rv$tif_uncrs <- terra::rast(rv$crs_tif)
        # rv$tif_uncrs_extent <- as.polygons(terra::ext(rv$tif_uncrs))
        #plot(rv$pts_uncrs)
        # is.na( st_crs(rv$tif_uncrs) )
        # is.na( st_crs(rast('N:/My Drive/git/cola/inst/UNICOR/unicor/lake.rsg')) )

        tif_uncrs_extent_p <- sf::st_as_sf(rv$tif_uncrs_extent)
        crs_selected <<- crs_df$crs_code[crs_df$label %in% input$sel_crs]

        if( is.na( st_crs(rv$tif_uncrs) ) ){
          ## Assigning
          # tif_uncrs_extent_p@proj4string <- CRS(crs_selected)
          st_crs(tif_uncrs_extent_p) <- crs_selected
        } else {
          ## Convert to the selected one
          st_crs(tif_uncrs_extent_p) <- st_crs(rv$tif_uncrs)
          # st_crs(rv$tif_uncrs_extent) <- st_crs(rv$tif_uncrs) # Error
          tif_uncrs_extent_p <- sf::st_transform(tif_uncrs_extent_p,
                                                 crs = sf::st_crs(crs_selected))
        }

        tif_uncrs_extent_p <- sf::st_transform(tif_uncrs_extent_p,
                                               crs = sf::st_crs("+proj=longlat +datum=WGS84"))
        llcrs <- llmap %>% leaflet::addPolygons(data = tif_uncrs_extent_p) %>%
          addLegend("bottomright", colors = c("blue"), labels = c("Raster"), opacity = 1)


        ## add points if uplodaded and crs2 not empty
        if(!is.null(rv$pts_uncrs_extent) & input$sel_crsvect != ''){
          message('  Add points to map')

          # exists(crs_selected2)
          pts_uncrs_extent_p <- sf::st_as_sf(rv$pts_uncrs_extent)
          st_crs(pts_uncrs_extent_p) <- (input$sel_crsvect)
          pts_uncrs_extent_p <- sf::st_transform(pts_uncrs_extent_p,
                                                 crs = sf::st_crs("+proj=longlat +datum=WGS84"))

          pts_uncrs_p <- rv$pts_uncrs
          #pts_uncrs_p@proj4string <- CRS(crs_selected)
          st_crs(pts_uncrs_p) <- (input$sel_crsvect)
          pts_uncrs_p <- sf::st_transform(pts_uncrs_p, crs = sf::st_crs("+proj=longlat +datum=WGS84"))
          #pts_uncrs_p@data[, c('x0', 'y0')] <- st_coordinates(pts_uncrs_p)
          pts_uncrs_p$x0<- st_coordinates(pts_uncrs_p)[, 1]
          pts_uncrs_p$y0<- st_coordinates(pts_uncrs_p)[, 2]

          llcrs <- llcrs %>% addCircleMarkers(data = pts_uncrs_p,
                                              lng = ~x0, lat = ~y0, color = 'red') %>%
            addPolygons(data = pts_uncrs_extent_p,color = 'red', fillColor = 'red') %>%
            addLegend("bottomright", colors = c("red"), labels = c("Points"), opacity = 1)
        }

        llcrs
      })
    }
  })


  # ## Run the CRS assign button to a raster layer. Crate a projected raster
  # observeEvent(input$coo_tif, {
  #   status("running"); showStartStop(  ); delay(1,{ # actionherestart
  #   if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
  #   if(!is.null(rv$tif_uncrs)){
  #
  #     rv$tif_uncrs
  #     rv$tif_uncrs_extent
  #     st_crs(rv$tif_uncrs) <- crs_selected
  #
  #     if(is.null(rv$inLccSessID)){
  #      (inLccSessID <- sessionIDgen())
  #      rv$inLccSessID <- inLccSessID
  #     }
  #
  #     rv$tiforig <- paste0(tempFolder, '/in_lcc_', rv$inLccSessID, '.tif')
  #     file.copy(input$in_lcc_tif$datapath, rv$tiforig);
  #
  #     newtifPath_lcc <<- fitRaster2cola(inrasterpath = rv$tiforig,
  #                      outrasterpath = tifFixed)
  #
  #     rv$tif <- ifelse(is.na(newtifPath_lcc),
  #             yes = rv$tiforig, no = newtifPath_lcc)
  #
  #     rv$tif_sp <- terra::rast(rv$tif)
  #     params_txt <- updateParamsTEXT(params_txt = params_txt, sr = TRUE)
  #
  #     rv$tif_rng <- rng_newtif <- range(rv$tif_sp[], na.rm = TRUE)
  #     #rv$tif_rng <- rng_newtif <- range(minmax(rv$tif_sp)[1:2], na.rm = TRUE)
  #     rv$tif_pal <<- leaflet::colorNumeric(palette = "viridis", reverse = TRUE,
  #                       domain = rng_newtif+0.0, na.color = "transparent")
  #
  #     makeLL( )
  #   }
  #   showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  # })
  #


  ####### SRV PERFORMANCE ------------------

  output$perftable <- DT::renderDataTable(
    dat <- datatable(per, editable = F,
                     options = list(
                       paging =TRUE # , pageLength = nrow(rv$data)
                     )
    )
  )

  output$scetable <- DT::renderDataTable(
    dat <- datatable(
      uper , options = list(
        paging =TRUE # , pageLength = nrow(rv$data)
      )
    )
  )

  observe({

    logx <- input$logx
    logy <- input$logy
    factx <- input$factx
    xaxis <- c('npix', 'spix', 'size')[c('Total pixels', 'Side-pixels', 'Size order') %in% input$xaxis]
    soft <- c('lcc', 'crk', 'mat')[c('Least cost path',
                                     'Kernel density',
                                     'Distance matrix') %in% input$soft]
    # input <- list(xaxis = 'size')

    # factx logx logy xaxis: npix spix size | 'Total pixels', 'Side-pixels', 'Size order'

    # soft <- c('lcc', 'crk', 'mat')[1] #
    # xaxis <- c('npix', 'spix')[1]
    xlab <- input$xaxis# c('Number of total pixels', 'Number of side pixels')[1]
    ylabs <- c(ram = 'max RAM (GB)', cpu = 'CPU time (minutes)')

    # ram <- subset(per, variable == 'ramgb' & func == soft)
    # cpu <- subset(per, variable == 'mins' && func == soft)
    # which(per$variable == 'ramgb' & per$func == soft)

    per$xaxis <- per[, c(xaxis)]
    per$yaxis <- per$value

    # factx logx logy npix spix size

    if (logx){
      per$xaxis <- log(per$xaxis)
      xlab <- paste0('Log(', xlab, ')')
    }

    if (logy){
      per$yaxis <-log(per$yaxis)
      ylabs <- paste0('Log(', ylabs, ')')
    }

    if (factx & (xaxis != 'size') ){
      per$xaxis <- as.factor(per$xaxis)
    }


    ram <- per[which(per$variable == 'ramgb' & per$func == soft), ]
    cpu <- per[which(per$variable == 'mins' & per$func == soft), ]

    ram <- ram[order(ram$xaxis), ]
    cpu <- cpu[order(cpu$xaxis), ]

    # head(per)
    # tail(per)
    # tail(cpu)

    # https://rpubs.com/rsaidi/676158

    output$hcout1 <- highcharter::renderHighchart({ # cpu
      CPU_chart <<- highchart() %>% hc_exporting(enabled = TRUE) %>%
        hc_add_series(data = subset(cpu, soft == 'COLA'),
                      type = "line", dashStyle = "DashDot",
                      hcaes(x = xaxis,y = yaxis, #color = npts,
                            group = npts)) %>%
        hc_add_series(data = subset(cpu, soft != 'COLA'),
                      type = "line",
                      hcaes(x = xaxis,y = yaxis, #color = npts,
                            group = npts)) %>%
        hc_yAxis(title = list(text = as.character(ylabs['cpu']))) %>%
        hc_xAxis(title = list(text = xlab)) %>%
        hc_title(text = paste0('Performance in CPU time (mins) of ', input$soft) ) %>%
        hc_plotOptions(series = list(marker = list(symbol = "circle"))) %>%
        hc_plotOptions(series = list(marker = list(symbol = "circle"))) %>%

        hc_legend(align = "right", verticalAlign = "top") %>%
        hc_tooltip(shared = F, borderColor = "black",
                   pointFormat = paste0("Software: {point.soft}<br>",
                                        "Scenario: {point.scen}<br>",
                                        "N. pixels: {point.npix}<br>",
                                        "Side pixels: {point.spix}<br>",
                                        "N. points: {point.npts}<br>",
                                        "RAM: {point.value:.2f}<br>") # #pointFormat = paste0("Scenario: {point.scen}<br>")
        )%>% hc_add_theme(hc_theme(chart = list(backgroundColor = 'white')))
      CPU_chart
    }) #

    output$hcout2 <- highcharter::renderHighchart({ # ram

      RAM_chart <<- highchart() %>% hc_exporting(enabled = TRUE) %>%
        hc_add_series(data = subset(ram, soft == 'COLA'),
                      type = "line", dashStyle = "DashDot",
                      hcaes(x = xaxis,y = yaxis, #color = npts,
                            group = npts)) %>%
        hc_add_series(data = subset(ram, soft != 'COLA'),
                      type = "line",
                      hcaes(x = xaxis,y = yaxis, #color = npts,
                            group = npts)) %>%
        hc_yAxis(title = list(text = as.character(ylabs['ram']))) %>%
        hc_xAxis(title = list(text = xlab)) %>%
        hc_title(text = paste0('Performance in RAM (GB) of ', input$soft) ) %>%
        hc_plotOptions(series = list(marker = list(symbol = "circle"))) %>%
        hc_legend(align = "right", verticalAlign = "top") %>%
        hc_tooltip(shared = F, borderColor = "black",
                   pointFormat = paste0("Software: {point.soft}<br>",
                                        "Scenario: {point.scen}<br>",
                                        "N. pixels: {point.npix}<br>",
                                        "Side pixels: {point.spix}<br>",
                                        "N. points: {point.npts}<br>",
                                        "RAM: {point.value:.2f}<br>") # #pointFormat = paste0("Scenario: {point.scen}<br>")
        ) %>% hc_add_theme(hc_theme(chart = list(backgroundColor = 'white')))

      RAM_chart
    }) #

  })

  ####### SRV CDPOP ------------------
  # in_cdpop_cd
  # in_cdpop_age
  # in_cdpop_xy

  #  name size type datapath
  # input <- list(in_cdpop_par$datapath = "/data/temp/2023082820202105_file3c454758300e/",
  #        in_cdpop_age$datapath = "/tmp/Rtmp083gNo/9489e1ac4d4f142bb1718552/0.csv",
  #        in_cdpop_cd$datapath = "",
  #        in_cdpop_par$datapath = "")

  if(FALSE){
    #tempFolder <- '/data/temp/2023082821124805_file5762732c645'
    #setwd(tempFolder)

    cdpop_path_invars <- paste0(tempFolder, '/invars.csv')
    cdpop_path_xy <- paste0(tempFolder, '/xy.csv')
    cdpop_path_age <- paste0(tempFolder, '/age.csv')
    cdpop_path_cdmat <- paste0(tempFolder, '/cdmat.csv')

    writeParamCDPOP <- read.csv(file = cdpop_path_invars)
    #invarsorig <- writeParamCDPOP
    xyfile <- read.csv(file = cdpop_path_xy)
    age <- read.csv(file = cdpop_path_age)
    cdmat <- read.csv(file = cdpop_path_cdmat, header = FALSE)
  }

  observeEvent(input$crv, {
    checkEnv()
  })


  observeEvent(input$in_cdpop_par, {
    if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
    if(devug){ print('cdpop_par: '); print(input$in_cdpop_par)}
    file <- input$in_cdpop_par
    ext <- tools::file_ext(file$datapath)
    req(file)
    validate(need(ext == "csv", "Please upload a csv file"))
    invarsorig <- (read.csv(file$datapath, header = input$header))
    rv$orig <- t(invarsorig)
    colnames(rv$orig) <- paste0('Scen', 1:ncol(rv$orig))
    rv$data <- (rv$orig)
    cdpop_path_invars <<- paste0(tempFolder, '/invars.csv')
    #cdpop_path_invars0 <<- paste0(tempFolder, '/invars0.csv')
    write.csv(invarsorig, file = cdpop_path_invars, row.names = FALSE, quote = FALSE)
    #write.csv(invarsorig, file = cdpop_path_invars0, row.names = FALSE)
  })


  observeEvent(input$in_cdpop_xy, {
    if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
    if(devug){ print('in_cdpop_xy: '); print(input$in_cdpop_xy)}
    xyfile <- input$in_cdpop_xy
    ext <- tools::file_ext(xyfile$datapath)
    req(xyfile)
    validate(need(ext == "csv", "Please upload a csv file"))
    if(devug){ print(' reading in_cdpop_xy: '); print(xyfile$datapath)}
    xyfile <<- xyfile <- (read.csv(xyfile$datapath, header = input$header))
    print(dim(xyfile))
    #colnames(rv$orig) <- paste0('Scen', 1:ncol(rv$orig))
    #rv$data <- (rv$orig)
    cdpop_path_xy <<- paste0(tempFolder, '/xy.csv')
    file.copy(xyfile$datapath, cdpop_path_xy);
    #try(file.remove(xyfile$datapath) )
    #write.csv(xyfile, file = cdpop_path_xy, row.names = FALSE, quote = FALSE)
    if(!file.exists(cdpop_path_xy)){
      print('Error copy cdpop xy')
      write.csv(xyfile, file = cdpop_path_xy, row.names = FALSE, quote = FALSE)
      if(!file.exists(cdpop_path_xy)){
        print('Error copy cdpop xy 2')
        file.copy(xyfile$datapath, cdpop_path_xy);
        #try(file.remove(xyfile$datapath))
      }
    }

  })

  observeEvent(input$in_cdpop_age, {
    if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
    if(devug){ print('in_cdpop_age: '); print(input$in_cdpop_age)}

    agefile <- input$in_cdpop_age
    ext <- tools::file_ext(agefile$datapath)
    req(agefile)
    validate(need(ext == "csv", "Please upload a csv file"))
    age <<- (read.csv(agefile$datapath, header = input$header))
    #colnames(rv$orig) <- paste0('Scen', 1:ncol(rv$orig))
    cdpop_path_age <<- paste0(tempFolder, '/age.csv')
    write.csv(age, file = cdpop_path_age, row.names = FALSE, quote = FALSE)
  })


  #input <- list(in_cdpop_cd$)
  #cdmatfile <- list(datapath = '/tmp/RtmpxR2z6w/4f50c5b3fc19eb4be395c7f1/0.csv')
  observeEvent(input$in_cdpop_cd, {
    if(devug){ print('in_cdpop_cd: '); print(input$in_cdpop_cd)}
    #print(input$in_cdpop_cd)

    cdmatfile <- input$in_cdpop_cd
    ext <- tools::file_ext(cdmatfile$datapath)
    req(cdmatfile)
    validate(need(ext == "csv", "Please upload a csv file"))
    cdmat <<- (read.csv(cdmatfile$datapath, header = FALSE))
    #colnames(rv$orig) <- paste0('Scen', 1:ncol(rv$orig))
    cdpop_path_cdmat <<- paste0(tempFolder, '/cdmat.csv')
    write.table(cdmat, file = cdpop_path_cdmat, row.names = FALSE, col.names = F, sep = ',')
    file.copy(cdmatfile$datapath, cdpop_path_cdmat);
    #try(file.remove(cdmatfile$datapath))
  })

  # output$selectUI<-renderUI({
  #  req(rv$data)
  #  selectInput(inputId='selectcolumn', label='select column', choices = names(rv$data))
  # })

  #splitcolumn
  observeEvent(input$Splitcolumn, {
    rv$data <- splitColumn(rv$data, input$selectcolumn)
  })

  #delterows
  observeEvent(input$deleteRows,{
    if (!is.null(input$table1_rows_selected)) {
      rv$data <- rv$data[-as.numeric(input$table1_rows_selected),]
    }
  })


  ####### CDPOP ------------------

  # output$table1 <- renderDT({
  #  datatable(rv$data, editable = TRUE)
  # })

  output$table1 <- DT::renderDataTable(
    dat <- datatable(rv$data, editable = TRUE,
                     options = list(
                       paging =TRUE,
                       pageLength = nrow(rv$data)
                     ))
  )
  ## edit table
  observeEvent(input$table1_cell_edit, {
    roww <- input$table1_cell_edit$row
    clmn <- input$table1_cell_edit$col
    rv$data[roww, clmn] <- input$table1_cell_edit$value
  })

  observeEvent(input$replacevalues, {
    rv$data <- fillvalues(rv$data, input$textbox, input$selectcolumn)
  })

  observeEvent(input$removecolumn, {
    #rv$data <- removecolumn(rv$data,input$selectcolumn)
    rv$data <- removecolumn(rv$data)
  })

  observeEvent(input$addcolumn, {
    rv$data <- addcolumn(rv$data)
  })

  observeEvent(input$Undo, {
    rv$data <- rv$orig
  })

  observeEvent(input$cdpop_run, {
    #xyfilename no requires .csv
    #agefilename requires .csv
    rv$data <- rv$orig
  })

  output$cdpop_box1 <- output$dist_box1 <- shinydashboard::renderValueBox({
    valueBox( "Not ready", '', #"Ready", icon = icon("thumbs-up", lib = "glyphicon"),
              color = "red"
    )
  })

  observeEvent(input$cdpop_check1, {
    if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
    writeParamCDPOP <- t(rv$data)[1, ]
    #writeParamCDPOP <- t(writeParamCDPOP)
    writeParamCDPOP$xyfilename <- 'xy'
    writeParamCDPOP$agefilename <- 'age.csv'
    writeParamCDPOP$matecdmat <- writeParamCDPOP$dispcdmat <- 'cdmat'
    write.csv(writeParamCDPOP, file = cdpop_path_invars, row.names = FALSE, quote = FALSE)
    cond <- TRUE
    if( cond){
      output$cdpop_box1 <- shinydashboard::renderValueBox({
        valueBox(
          "YES", "Ready", icon = icon("thumbs-up", lib = "glyphicon"),
          color = "green"
        )
      })
    }
  })

  output$cdpop_box2 <- shinydashboard::renderValueBox({
    valueBox(
      "Not yet", "Ready to run CDPOP", icon = icon("thumbs-up", lib = "glyphicon"),
      color = "red"
    )
  })

  observeEvent(input$cdpop_check2, {
    cdmat2 <- cdmat[, apply(!is.na(cdmat), 2, sum) != 0]
    (cond <- (ncol(cdmat2) == nrow(cdmat2)) &
        ncol(cdmat2) > 2 &
        (nrow(cdmat2) == nrow(xyfile)))

    if( cond){
      output$cdpop_box2 <- shinydashboard::renderValueBox({
        valueBox(
          "YES", "Ready", icon = icon("thumbs-up", lib = "glyphicon"),
          color = "green"
        )
      })

      cdpopRun <- runCDPOP(py, datapath = tempFolder)
      rv$cdpopRun <- cdpopRun
      output$out_cdpop_files<-renderUI({
        req(rv$cdpopRun)
        #cdpop_outfiles <- gsub(pattern = cdpopRun$cdpopPath, replacement = '', x = cdpopRun$newFiles)
        selectInput(inputId='out_cdpop_files', label='select column', choices = basename(cdpopRun$newFiles))
      })
    }
  })

  isolate(observeEvent(input$in_cdpop_save, {
    if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
    ## no params provided
    if (is.null(rv$data)){
      cat(' // No provided invars. Using default\n')
      cdpop_invars <- read.csv(system.file(package = 'cola', 'sampledata/invars.csv'))
    } else {
      cat(' // Provided invars\n')
      cdpop_invars <- t(rv$data)
      colnames(cdpop_invars) <- colnames(read.csv(system.file(package = 'cola', 'sampledata/invars.csv')))
    }
    invars_file_path <- file.path(tempFolder, 'invars_edited.csv')
    cat(' Saving CDPOP invars: ', invars_file_path, '\n')
    write.csv(cdpop_invars, file = invars_file_path, row.names = FALSE, quote = FALSE)
    print(rv$data)
  }))

  observeEvent(input$in_cdpop_pardef, {
    rv$data <- t(read.csv(system.file(package = 'cola', 'sampledata/invars.csv')))
  })


  observeEvent(input$run_cdpop, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
      # tempFolder = '/tmp/RtmpYiPPnn/colaGBF2024072213145005'; setwd(tempFolder)
      # rv <- list(pts = 'out_simpts_MFU2024072213183205.shp')

      # tempFolder = '/mnt/c/tempRLinux/RtmpaEKrMb/colaKZF2024080118414305'; setwd(tempFolder)
      # rv <- list(pts = '/mnt/c/tempRLinux/RtmpaEKrMb/colaKZF2024080118414305/out_simpts_ZFE2024080118415505.shp',
      #      cdm = '/mnt/c/tempRLinux/RtmpaEKrMb/colaKZF2024080118414305/out_cdmatrix_XUV2024080118421705.csv')
      # pref <- 'SLW'

      ## no params provided
      if (is.null(rv$data)){
        cat('   // No existing CDPOP invars, using sample file\n')
        cdpop_invars <- read.csv(system.file(package = 'cola', 'sampledata/invars.csv'))
      } else {
        cat('   // Existing CDPOP invars\n')
        cdpop_invars <- as.data.frame(t(rv$data))
        colnames(cdpop_invars) <- colnames(read.csv(system.file(package = 'cola', 'sampledata/invars.csv')))
      }
      # print(cdpop_invars)
      #print(read.csv(cdpop_invars))

      if (is.numeric(as.numeric(input$in_dist_3))){
        cdpop_invars$matemovethresh <- as.numeric(input$in_dist_3)
        cdpop_invars$Matemovethresh <- as.numeric(input$in_dist_3)
        cdpop_invars$Fdispmovethresh <- as.numeric(input$in_dist_3)
        cdpop_invars$Mdispmovethresh <- as.numeric(input$in_dist_3)
      }

      # file.copy(inputvars, paste0(datapath, '/invars.csv'), overwrite = TRUE)
      invars_file_path <<- file.path(tempFolder, 'invars_edited.csv')
      cat('   // Using CDPOP Invarsfile: ', invars_file_path, '\n')
      write.csv(cdpop_invars, file = invars_file_path, row.names = FALSE, quote = FALSE)

      newxy <- gsub('.shp', '.csv', x = rv$pts)
      prefMort <- ''

      perc_emp <- 0
      in_cdp_pr <- as.numeric(input$in_cdp_pr)
      if(is.numeric(in_cdp_pr)){
        if(in_cdp_pr > 0 & in_cdp_pr < 100){
          perc_emp <- in_cdp_pr
        }
      }

      if( input$cdpop_mort){
        cat('  CDPOP: Extracing raster values for mortality\n')

        # print("rv$pts")
        # print(rv$pts)
        # print("newxy")
        # print(newxy)
        # print('tempFolder')
        # print(tempFolder)
        # print('rv$tif')
        # print(rv$tif)
        # print('perc_emp')
        # print(perc_emp)

        xy_out <- shp2xy(shapefile = rv$pts, outxy = newxy, tempDir = tempFolder,
                         mortrast = rv$tif, porcEmpty = perc_emp)
        prefMort <- 'mort'
      } else {
        xy_out <- shp2xy(shapefile = rv$pts, outxy = newxy, tempDir = tempFolder)
      }

      ##
      # setwd('C:/temp/cola//colaDFO2024111923445505/'); list.files()
      # rv <- list(tif_sp = terra::rast('out_surface_LTL2024111923450805.tif'))
      # newxy <- 'xy.csv'
      # rv$cdp_sp <- sf::st_as_sf(read.csv('xy.csv'), coords = c('X', 'Y'), crs = terra::crs(rv$tif_sp))

      # pdebug(devug, pre = '\n --- ', sep = '\n', 'read.csv(newxy)', 'terra::crs(rv$tif_sp)')

      rv$cdp_sp <- st_transform(
        sf::st_as_sf(read.csv(newxy), coords = c('X', 'Y'),
                     crs = terra::crs(rv$tif_sp)),
        crs = '+proj=longlat +datum=WGS84')

      rv$ptsxy <- newxy
      # rv$cdm <- 'cdmat.csv'
      (pref <- paste0(prefMort, sessionIDgen(only3 = TRUE)))

      output$vout_cdp <- isolate(renderText({

        tStartCDP <- Sys.time()
        cdpop_ans <<- tryCatch(
          cdpop_py(inputvars = invars_file_path,
                   agevars = NULL,
                   cdmat = rv$cdm, xy = rv$ptsxy,
                   tempFolder = tempFolder, prefix = pref),
          error = function(e) NA)
        #save(cdpop_out, file = 'cdpop_out.RData'); load('cdpop_out.RData')
        rv$cdpop_ans <<- cdpop_ans
        cdpop_grids <<- grep(pattern = 'grid.+.csv$', x = cdpop_ans$newFiles, value = TRUE)

        tStopCDP <- Sys.time() - tStartCDP
        textElapCDP <- paste(round(as.numeric(tStopCDP), 2), attr(tStopCDP, 'units'))
        mssg2Display <- paste0(' CDPOP simulation finished on ', textElapCDP, '. Generated ', length(cdpop_grids), ' generations.')
      }))
      # inputvars = NULL; agevars = NULL; cdmat = rv$cdm; xy = rv$ptsxy; tempFolder = tempFolder; prefix = pref

      isolate(
        output$ll_map_cdp <- leaflet::renderLeaflet({

          # rv <- list()
          #cdpop_out <- '/mnt/c/tempRLinux/colaZYT2024080514114105/GJL__1722885170/batchrun0mcrun0/output.csv'
          #cdpop_ans <- /data/tempR//colaHEB2025051214375205

          # datapath <- '/data/tempR//colaHEB2025051214375205'
          # cdpopPath <- 'HGQ__1747079235'
          # newFiles0 <- list.files(path = datapath, recursive = TRUE, full.names = TRUE)
          # (newFiles <- grep(pattern = cdpopPath, x = newFiles0, value = TRUE))
          # ans2ret <- list(newFiles = newFiles, cdpopPath = cdpopPath)
          # cdpop_grids <<- grep(pattern = 'grid.+.csv$', x = newFiles, value = TRUE)

          cdpop_out <- grep(pattern = 'output.csv$', x = cdpop_ans$newFiles, value = TRUE)

          if(length(cdpop_out) != 0){

            shinyjs::enable("cdpop_ans_yy") #
            shinyjs::enable("mapcdpop") #

            ##
            ## Single MCRUN
            ##
            if(length(cdpop_out) == 1){
              print('   --- single run CDPOP')
              rv$cdpop_out <- read.csv(cdpop_out[1])
              rv$cdpFolder <- dirname( dirname(cdpop_out[1]) )

              cdpop2Plot <- sapply(rv$cdpop_out[, c('Year', 'Population_Age1.', 'Alleles', 'He', 'Ho')],
                                   function(x){
                                     #x = rv$cdpop_out$Population_Age1.
                                     as.numeric(gsub('\\|.+|\\|', '', x))
                                   })

              cdpop_grids_Num <- as.numeric(gsub('grid|\\.csv', '', basename(cdpop_grids) ) )
              cdpop_grids <<- cdpop_grids[order( cdpop_grids_Num )]
              cdpop_grids_Num <<- sort(cdpop_grids_Num)

              output$hccdpop1 <- highcharter::renderHighchart({ # cpu
                highchart() %>% hc_exporting(enabled = TRUE) %>%
                  hc_add_series(data = cdpop2Plot[, c('Year', 'Population_Age1.')],
                                type = "line", dashStyle = "DashDot", name = 'Population'
                                #, hcaes(x = 'Year', y = 'Population')
                  ) %>%
                  hc_yAxis(title = list(text = 'Population')) %>%
                  hc_xAxis(title = list(text = 'Generation')) %>%
                  hc_add_theme(hc_theme(chart = list(backgroundColor = 'white')))

              })

              output$hccdpop2 <- highcharter::renderHighchart({ # cpu
                highchart() %>% hc_exporting(enabled = TRUE) %>%
                  hc_add_series(data = cdpop2Plot[, c('Year', 'Alleles')],
                                type = "line", dashStyle = "DashDot", name = 'Alleles'
                                #, hcaes(x = 'Year', y = 'Population')
                  ) %>%
                  hc_yAxis(title = list(text = 'Alleles')) %>%
                  hc_xAxis(title = list(text = 'Generation')) %>%
                  hc_add_theme(hc_theme(chart = list(backgroundColor = 'white')))
              })

              output$hccdpop3 <- highcharter::renderHighchart({ # cpu
                highchart() %>% hc_exporting(enabled = TRUE) %>%
                  hc_add_series(data = cdpop2Plot[, c('Year', 'He')],
                                type = "line", dashStyle = "DashDot", name = 'He'
                                #, hcaes(x = 'Year', y = 'Population')
                  ) %>% hc_add_series(data = cdpop2Plot[, c('Year', 'Ho')],
                                      type = "line", dashStyle = "DashDot", name = 'Ho'
                                      #, hcaes(x = 'Year', y = 'Population')
                  ) %>%
                  hc_yAxis(title = list(text = 'Heterozygosity')) %>%
                  hc_xAxis(title = list(text = 'Generation')) %>%
                  hc_add_theme(hc_theme(chart = list(backgroundColor = 'white')))
              }) #

              shinyjs::enable("cdpop_ans_yy") #
              updateSelectizeInput(session, inputId = 'cdpop_ans_yy',
                                   choices = cdpop_grids_Num[order(as.numeric(cdpop_grids_Num))],
                                   selected = head(cdpop_grids_Num, 1), server = TRUE)

              ##
              ## Multiple MCRUN
              ##
            } else if(length(cdpop_out) > 1) {
              print('   --- Multiple run CDPOP')

              # cdpop_grids <<- cdpop_grids[order( cdpop_grids_Num )]
              # cdpop_grids_Num <<- sort(cdpop_grids_Num)

              cdpops <- lapply(cdpop_out, function(x){
                # x <- cdpop_out[1]
                xx <- read.csv(x)
                xx$filename <- x
                (xx$simulation <- gsub('.+batchrun0mcrun', '', dirname(x)))
                xx
              })

              vecs <- lapply(cdpops, function(x) x[, c('Year', 'Population_Age1.', 'Alleles', 'He', 'Ho', 'simulation')])
              vecs2 <- lapply(vecs, function(x) sapply(x, function(y) as.numeric(gsub('\\|.+|\\|', '', y))))

              # vecs2 <- lapply(vecs2, function(y) as.numeric(sapply((strsplit(y, "\\|")), function(x) x[1])))
              nyears <- max(unlist(lapply(vecs2, nrow)))
              tempnum <- rep(NA, nyears)
              (cdyy <- 0:(nyears-1))

              cdpop2Plot <- sapply(c('Population_Age1.', 'Alleles', 'He', 'Ho'),
                                   function(x){
                                     # x <- 'Population_Age1.'
                                     vecs3 <- lapply(vecs2, function(y){
                                       z <- tempnum
                                       z[1:nrow(y)] <- y[, c(x)]
                                       cbind(id = y[1, c('simulation')], z)
                                       #return(z)
                                     })
                                     list(
                                       data.frame(simumation = 0, Variable = x, Generation = cdyy,
                                                  mean=apply(do.call(cbind, lapply(vecs3, function(x) x[, 2])), 1, mean, na.rm = TRUE),
                                                  sd=apply(do.call(cbind , lapply(vecs3, function(x) x[, 2])), 1, sd, na.rm = TRUE))
                                     )
                                   })

              # cdpop2Plot <- sapply(rv$cdpop_out[, c('Year', 'Population_Age1.', 'Alleles', 'He', 'Ho')],
              #                      function(x){#x = rv$cdpop_out$Population_Age1.
              #                        as.numeric(gsub('\\|.+|\\|', '', x))})

              ## Population
              ##
              output$hccdpop1 <- highcharter::renderHighchart({ # cpu
                yyA <- cdpop2Plot[['Population_Age1.']]
                if (any(is.na(yyA$sd))){
                  # yyA <- rbind
                  ya <- yyA$Generation
                  yb <- yyA$sd
                  posNA <- which(is.na(yyA$sd))[1]
                  newrow <- yyA[posNA-1,]
                  newrow$sd <- 0
                  yyA <- rbind.data.frame(
                    yyA[1:(posNA-1), ], #head
                    newrow,
                    yyA[(posNA:nrow(yyA)), ]
                    # tail
                  )
                  yyA$sd[is.na(yyA$sd)] <- 0
                }
                pol <- cbind.data.frame(x = as.numeric(c(yyA$Generation, rev(yyA$Generation))),
                                        y = c(yyA$mean +yyA$sd, rev(yyA$mean -yyA$sd)), z = 'S.D.')
                multiline <- do.call(rbind.data.frame, lapply(vecs2, function(x) cbind(id = sample(999, 1), x)))

                multiline$id <- paste0('Sim',(as.character((multiline$simulation))))
                pol <- pol[1:(nrow(pol)-1), ]

                highchart() %>% hc_exporting(enabled = TRUE) %>%
                  hc_add_series(name = "S.D.", data = pol, type = "polygon", hcaes(x,y, group='z')) %>%
                  hc_add_series(data = multiline, dashStyle = "DashDot", type = "line",
                                hcaes(Year, Population_Age1., group=id)) %>%
                  hc_add_series(data = cdpop2Plot[['Population_Age1.']], # [, c('Generation', 'mean')]
                                hcaes(Generation, mean),
                                type = "line", name = 'Av. Population'
                                #, hcaes(x = 'Year', y = 'Population')
                  ) %>%
                  hc_yAxis(title = list(text = 'Population')) %>%
                  hc_xAxis(title = list(text = 'Generation')) %>%
                  hc_add_theme(hc_theme(chart = list(backgroundColor = 'white')))
              })

              ## Alleles
              ##

              output$hccdpop2 <- highcharter::renderHighchart({ # cpu
                yyB <- cdpop2Plot[['Alleles']]
                if (any(is.na(yyB$sd))){
                  # yyA <- rbind
                  ya <- yyB$Generation
                  yb <- yyB$sd
                  posNA <- which(is.na(yyB$sd))[1]
                  newrow <- yyB[posNA-1,]
                  newrow$sd <- 0
                  yyB <- rbind.data.frame(
                    yyB[1:(posNA-1), ], #head
                    newrow,
                    yyB[(posNA:nrow(yyB)), ]
                    # tail
                  )
                  yyB$sd[is.na(yyB$sd)] <- 0
                }

                pol <- cbind.data.frame(x = as.numeric(c(yyB$Generation, rev(yyB$Generation))),
                                        y = c(yyB$mean +yyB$sd, rev(yyB$mean -yyB$sd)), z = 'S.D.')
                multiline <- do.call(rbind.data.frame, lapply(vecs2, function(x) cbind(id = sample(999, 1), x)))
                multiline$id <- as.numeric((as.character((multiline$id))))

                multiline$id <- paste0('Sim',(as.character((multiline$simulation))))
                pol <- pol[1:(nrow(pol)-1), ]

                highchart() %>% hc_exporting(enabled = TRUE) %>%
                  hc_add_series(name = "S.D.", data = pol, type = "polygon", hcaes(x,y, group='z')) %>%
                  hc_add_series(data = multiline, type = "line", dashStyle = "DashDot",
                                hcaes(Year, Alleles, group=id)) %>%
                  hc_add_series(data = cdpop2Plot[['Alleles']], # [, c('Generation', 'mean')]
                                hcaes(Generation ,mean),
                                type = "line", name = 'Av. Alleles'
                                #, hcaes(x = 'Year', y = 'Population')
                  ) %>%
                  hc_yAxis(title = list(text = 'Alleles')) %>%
                  hc_xAxis(title = list(text = 'Generation')) %>%
                  hc_add_theme(hc_theme(chart = list(backgroundColor = 'white')))
              })

              ## Ho
              ##

              output$hccdpop3 <- highcharter::renderHighchart({ # cpu

                yyB <- cdpop2Plot[['Ho']]
                if (any(is.na(yyB$sd))){
                  # yyA <- rbind
                  ya <- yyB$Generation
                  yb <- yyB$sd
                  posNA <- which(is.na(yyB$sd))[1]
                  newrow <- yyB[posNA-1,]
                  newrow$sd <- 0
                  yyB <- rbind.data.frame(
                    yyB[1:(posNA-1), ], #head
                    newrow,
                    yyB[(posNA:nrow(yyB)), ]
                    # tail
                  )
                  yyB$sd[is.na(yyB$sd)] <- 0
                }
                pol <- cbind.data.frame(x = as.numeric(c(yyB$Generation, rev(yyB$Generation))),
                                        y = c(yyB$mean +yyB$sd, rev(yyB$mean -yyB$sd)), z = 'S.D.')
                multiline <- do.call(rbind.data.frame, lapply(vecs2, function(x) cbind(id = sample(999, 1), x)))
                multiline$id <- as.numeric(as.factor(as.character((multiline$id))))
                multiline$id <- paste0('Sim',(as.character((multiline$simulation))))
                pol <- pol[1:(nrow(pol)-1), ]

                highchart() %>% hc_exporting(enabled = TRUE) %>%
                  hc_add_series(name = "S.D.", data = pol, type = "polygon", hcaes(x,y, group='z')) %>%
                  hc_add_series(data = multiline, dashStyle = "DashDot", type = "line",
                                hcaes(Year, Ho, group=id)) %>%
                  hc_add_series(data = cdpop2Plot[['Ho']], # [, c('Generation', 'mean')]
                                hcaes(Generation ,mean),
                                type = "line",  name = 'Av. Ho'
                                #, hcaes(x = 'Year', y = 'Population')
                  ) %>%
                  hc_yAxis(title = list(text = 'Ho')) %>%
                  hc_xAxis(title = list(text = 'Generation')) %>%
                  hc_add_theme(hc_theme(chart = list(backgroundColor = 'white')))
              }) #


              cdpop_grids <<- grep(pattern = 'grid.+csv$', x = cdpop_ans$newFiles, value = TRUE)

              cdpop_grids_Num <- as.numeric(gsub('grid|\\.csv', '', basename(cdpop_grids) ) )
              cdpop_grids_Num <- paste0(
                gsub('batchrun0mcrun', 'sim', basename(dirname(cdpop_grids))), '_gen',
                cdpop_grids_Num)

              shinyjs::enable("cdpop_ans_yy") #
              orderVectGrids <- as.numeric(gsub('.+run', '' ,basename(dirname(cdpop_grids)) ) ) +
                (as.numeric(gsub('grid|.csv', '' , basename(cdpop_grids)) ) /1000)
              updateSelectizeInput(session, inputId = 'cdpop_ans_yy',
                                   #choices = cdpop_grids_Num[order(as.numeric(cdpop_grids_Num))],
                                   choices = cdpop_grids_Num[order(orderVectGrids)],
                                   selected = cdpop_grids_Num[1], server = TRUE)

              cdpop_grids_Num <<- cdpop_grids_Num
              print(cdpop_grids_Num[order(orderVectGrids)])

              # df1 <- data.frame(Generation = 1:length(tempnum),
              #                   mean=apply(do.call(cbind, vecs3), 1, mean, na.rm = TRUE),
              #                   sd=apply(do.call(cbind, vecs3), 1, sd, na.rm = TRUE))
              # scenarios <- na.omit(reshape2::melt(do.call(cbind, vecs3)))
              #
              # ggplot(data = df1, aes(x = Generation)) +
              #   geom_line(aes(y = mean), linewidth = 1.5) +
              #   geom_line(data = scenarios, linetype = 'dashed',
              #             aes(x = Var1 , y = value, color = as.factor(Var2),
              #                 group = as.factor(Var2)), linewidth = 1.5) +
              #   geom_ribbon(aes(y = mean, ymin = mean - sd, ymax = mean + sd), alpha = .2) +
              #   labs(x = "Generation", y = 'Alleles', color = 'Scenario') +
              #   theme(text = element_text(size = 20), legend.position = 'bottom')
            }

            xcdpDensMeth <- 'average'
            xcdpDensBand <- 'None'
            xcdpDensType <- 'count'

            xcdpStruMeth <- 'average'
            xcdpDensBand <- 'None'
            xcdpDensType <- 'count'

            preintname <- paste0(c('alleles_tps_None_',cdpop_grids[1],'tif'))
            # alleles_tps_None_grid0.tif # count_average_grid0.tif # heterozygosity_tps_None_grid0.tif
            densMap <- cdpop_mapdensity(
              grids = cdpop_grids[1], template = rv$tif,
              method = xcdpDensMeth,
              bandwidths = xcdpDensBand,
              type = xcdpDensType, crs = 'None')
            # grids = cdpop_grids[1]; template = rv$tif; method = 'thin_plate_spline'; neighbors = 'all'; crs = 'None'

            struMap <- cdpop_mapstruct(
              grids = cdpop_grids[1], template = rv$tif,
              method = 'thin_plate_spline',
              neighbors = 'all', crs = 'None')
            # 'heterozygosity_tps_None_grid0.tif'
            # 'alleles_tps_None_grid0.tif'
            # 'count_tps_None_grid0.tif'

            # print(' --- densMap ')
            # print(densMap)
            #
            # print(' --- struMap ')
            # print(struMap)

            rv$struRA <- struRA <- rast(struMap$newFiles[1])
            rv$struRB <- struRB <- rast(struMap$newFiles[2])
            rv$densR <- densR <- rast(densMap$file)

            rng_strA <- getMnMx(struRA);
            palA <- leaflet::colorNumeric(palette = "viridis", reverse = TRUE,
                                          domain = rng_strA*c(1, 1.1),
                                          na.color = "transparent")
            rng_strB <- getMnMx(struRB);
            palB <- leaflet::colorNumeric(palette = "viridis", reverse = TRUE,
                                          domain = rng_strB*c(1, 1.1), na.color = "transparent")
            rng_dens <- getMnMx(densR);
            print('rng_dens:')
            print(rng_dens)
            palC <- leaflet::colorNumeric(palette = "viridis", reverse = TRUE,
                                          domain = rng_dens*c(1, 1.1),
                                          na.color = "transparent")

            # rv <- list(cdp_sp = sf::read_sf('C:/temp/cola/colaHXP2024111823532905/out_simpts_AYC2024111823533505.shp'))
            # rv$cdp_sp$ID <- 1:nrow(rv$cdp_sp)
            # rv$cdp_sp$sex <- sample(0:1, size = nrow(rv$cdp_sp), replace = TRUE)
            # rv$cdp_sp$mort <- rnorm(nrow(rv$cdp_sp), 50, 40)
            # # newxyshp <- sf::read_sf(rv$pts)
            #
            # # llvect <- rv$cdp_sp
            # llvect <- sf::read_sf('C:/temp/cola/colaHXP2024111823532905/out_simpts_AYC2024111823533505.shp')
            # leaflet() %>% addCircleMarkers(data = llvect)
            # rv$tif <- "/mnt/c/tempRLinux/RtmpNGsi0b/colaADC2024073113022305/out_surface_ZRY2024073113024005.tif"

            cdpxy <- data.frame(st_coordinates(rv$cdp_sp))
            cdpxy$sex2 <- 'blue'#as.numeric(rv$cdp_sp$sex)
            cdpxy$sex2[rv$cdp_sp$sex == 1] <- 'red'
            cdpxy$sex2[is.na(rv$cdp_sp$sex)] <- 'grey'
            cdpxy$id <- 'Points'

            llcdp <<- leaflet() %>% addTiles() %>%
              addCircleMarkers(data = cdpxy, lng = ~X, lat = ~Y, color = ~sex2, radius = 2.0, group = 'Points'
                               #, layerId = cdpxy$id
              ) %>%
              addLegend("bottomright", group = 'Points',
                        colors = c("blue", "red", "grey"),
                        labels = c("Male", "Female", "Empty"),
                        title = "Individuals",
                        opacity = 1) %>%

              addRasterImage(struRA, colors = palA, opacity = .7, group = "Alleles", layerId = 'Alleles') %>%
              addLegend(pal=palA, values=rng_strA, group = 'Alleles', position = 'topleft', title="Alleles") %>%
              addRasterImage(struRB, colors = palB, opacity = .7, group = "Heterozygosity", layerId = 'Heterozygosity') %>%
              addLegend(pal=palB, values=rng_strB, group = 'Heterozygosity', position = 'topleft', title="Heterozygosity") %>%
              addRasterImage(densR, colors= palC, opacity = .7, group = "Density", layerId = 'Density') %>%
              addLegend(pal=palC, values=rng_dens, group = 'Density', position = 'topleft', title="Density") %>%

              addRasterImage(rv$tif_sp, colors= rv$tif_pal, opacity = .7, group = "Resistance", layerId = 'Resistance') %>%
              addLegend(pal=rv$tif_pal, values=rv$tif_rng, group = 'Resistance', position = 'topleft', title="Resistance") %>%
              leaflet::addLayersControl(
                baseGroups = c("OpenStreetMap", "Esri.WorldImagery"),
                overlayGroups = c('Alleles', "Heterozygosity", "Density", 'Points', 'Resistance'),
                options = leaflet::layersControlOptions(collapsed = FALSE)) %>%
              leaflet::addProviderTiles( "Esri.WorldImagery", group = "Esri.WorldImagery")

          }
        })
      )
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })

  observeEvent(input$mapcdpop, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      # input$cdpop_ans_yy
      if(input$cdpop_ans_yy != ''){

        # input <- list(cdpop_ans_yy = 'sim0_gen4')
        pos2plot <- which(cdpop_grids_Num %in% input$cdpop_ans_yy)

        (baserastname <- paste0(gsub('/batchrun.+', '', dirname(cdpop_grids)[1]), '/'))

        (newname <- paste0(gsub('/batchrun.+', '', dirname(cdpop_grids)[1]), '/',
                           'count_average_grid', cdpop_grids[pos2plot],'.tif'))

        print(paste(' ||| Plotting pos2plot ', pos2plot))
        # if (file.exists(paste0()))
        output$ll_map_cdp <- leaflet::renderLeaflet({

          cat(' -- Printing: ' , cdpop_grids[pos2plot], '\n')

          (preintnameA <- paste0(baserastname, '/count_average_',
                                 gsub('.csv', '', basename(cdpop_grids[pos2plot])), '.tif'))
          (preintnameB <- paste0(baserastname, '/alleles_tps_None_',
                                 gsub('.csv', '', basename(cdpop_grids[pos2plot])),
                                 '.tif'))

          # alleles_tps_None_grid0.tif # count_average_grid0.tif # heterozygosity_tps_None_grid0.tif
          #'C:/temp/cola//colaUWU2024111923032505//mortBNG__1732075532/batchrun0mcrun0/grid0.csv'
          #'C:/temp/cola//colaUWU2024111923032505//mortBNG__1732075532/batchrun0mcrun0/alleles_tps_None_grid0.tif'

          # 'heterozygosity_tps_None_grid0.tif'
          # 'alleles_tps_None_grid0.tif'
          # 'count_tps_None_grid0.tif'

          if ( !file.exists(preintnameA)){
            densMap <- cdpop_mapdensity(grids = cdpop_grids[pos2plot], template = rv$tif,
                                        method = 'average',
                                        bandwidths = 'None',
                                        type = 'count', crs = 'None')
            # grids = cdpop_grids[1]; template = rv$tif; method = 'thin_plate_spline'; neighbors = 'all'; crs = 'None'

          } else {
            densMap$file <- preintnameA
          }

          if ( !file.exists(preintnameB)){
            struMap <- cdpop_mapstruct(grids = cdpop_grids[pos2plot], template = rv$tif,
                                       method = 'thin_plate_spline',
                                       neighbors = 'all', crs = 'None')
          } else {
            struMap <- list(newFiles = c( preintnameB,## Alleles
                                          gsub('alleles', 'heterozygosity', preintnameB)
                                          # alleles_tps_None_grid0.tif # count_average_grid0.tif # heterozygosity_tps_None_grid0.tif
            ))
          }


          rv$struRA <- struRA <- rast(struMap$newFiles[1])
          rv$struRB <- struRB <- rast(struMap$newFiles[2])
          rv$densR <- densR <- rast(densMap$file)

          rng_strA <- getMnMx(struRA); palA <- leaflet::colorNumeric(palette = "viridis", reverse = TRUE, domain = rng_strA+0.0, na.color = "transparent")
          rng_strB <- getMnMx(struRB); palB <- leaflet::colorNumeric(palette = "viridis", reverse = TRUE, domain = rng_strB+0.0, na.color = "transparent")
          rng_dens <- getMnMx(densR);

          palC <- leaflet::colorNumeric(palette = "viridis", reverse = TRUE,
                                        domain = rng_dens*c(1.0,1.1 ), na.color = "transparent")


          cdpxy <- data.frame(st_coordinates(rv$cdp_sp))
          cdpxy$sex2 <- 'blue'#as.numeric(rv$cdp_sp$sex)
          cdpxy$sex2[rv$cdp_sp$sex == 1] <- 'red'
          cdpxy$sex2[is.na(rv$cdp_sp$sex)] <- 'grey'
          cdpxy$id <- 'Points'

          llcdp <<- leaflet() %>% addTiles() %>%
            addCircleMarkers(data = cdpxy, lng = ~X, lat = ~Y, color = ~sex2, radius = 2.0, group = 'Points'
                             #, layerId = cdpxy$id
            ) %>%
            addLegend("bottomright", group = 'Points',
                      colors = c("blue", "red", "grey"),
                      labels = c("Male", "Female", "Empty"),
                      title = "Individuals",
                      opacity = 1) %>%

            addRasterImage(struRA, colors = palA, opacity = .7, group = "Alleles", layerId = 'Alleles') %>%
            addLegend(pal=palA, values=rng_strA, group = 'Alleles', position = 'topleft', title="Alleles") %>%
            addRasterImage(struRB, colors = palB, opacity = .7, group = "Heterozygosity", layerId = 'Heterozygosity') %>%
            addLegend(pal=palB, values=rng_strB, group = 'Heterozygosity', position = 'topleft', title="Heterozygosity") %>%
            addRasterImage(densR, colors= palC, opacity = .7, group = "Density", layerId = 'Density') %>%
            addLegend(pal=palC, values=rng_dens, group = 'Density', position = 'topleft', title="Density") %>%

            addRasterImage(rv$tif_sp, colors= rv$tif_pal, opacity = .7, group = "Resistance", layerId = 'Resistance') %>%
            addLegend(pal=rv$tif_pal, values=rv$tif_rng, group = 'Resistance', position = 'topleft', title="Density") %>%
            leaflet::addLayersControl(
              baseGroups = c("OpenStreetMap", "Esri.WorldImagery"),
              overlayGroups = c('Alleles', "Heterozygosity", "Density", 'Points', 'Resistance'),
              options = leaflet::layersControlOptions(collapsed = FALSE)) %>%
            leaflet::addProviderTiles( "Esri.WorldImagery", group = "Esri.WorldImagery")

        })
      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })


  observeEvent(input$cdpop_check3, {
    if(input$out_cdpop_files != ''){
      selfile <- cdpopRun$newFiles[basename(cdpopRun$newFiles) %in% input$out_cdpop_files]
      out_cdpop_file_X <- as.data.frame(readLines(
        paste0(tempFolder,'/', selfile)))

      if(devug){
        print(' ---- input$out_cdpop_files: ')
        print(input$out_cdpop_files);
        print(' ---- rv$cdpopRun: ')
        print(rv$cdpopRun)
        print(dim(out_cdpop_file_X))
        print(head(out_cdpop_file_X))
      }

      output$out_cdpop_filestable <- DT::renderDataTable(
        dat <- datatable(out_cdpop_file_X,
                         options = list( paging =TRUE,
                                         pageLength = nrow(out_cdpop_file_X)
                         )
        ))
    }
  })

  observeEvent(input$in_cdpop_tif, {
    #invisible(suppressWarnings(tryCatch(file.remove(c(rv$tifpathdist, rv$newtifPath_dist)), error = function(e) NULL)))
    if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
    if(is.null(rv$inDistSessID)){
      (inDistSessID <- sessionIDgen())
      rv$inDistSessID <- inDistSessID
    }
    inCdpopSessID <- sessionIDgen()

    rv$tiforig <- paste0(tempFolder, '/in_cdpop_', rv$inCdpopSessID, '.tif')
    file.copy(input$in_cdpop_tif$datapath, rv$tiforig);
    # try(file.remove(input$in_dist_tif$datapath))

    # pdebug(devug=devug,sep='\n',pre='---H2S\n'," hs2rs_tif[]") # = = = = = = = = = = = = = = = = = = =

    rv$log <- paste0(rv$log, '\nUpdating raster: making pixels squared,-9999 as no data and checking coordinates systems');updateVTEXT(rv$log) # _______

    rv$tifpathdistfix <- paste0(tempFolder, '/in_cdpop_fixed_', rv$inCdpopSessID, '.tif')
    newtifPath_cdpop <- fitRaster2cola(inrasterpath = rv$tiforig, outrasterpath = rv$tifpathdistfix)
    newtifPath_cdpop <- ifelse(is.na(newtifPath_dist), yes = NA, no = newtifPath_cdpop)
    rv$newtifPath_cdpop <- newtifPath_cdpop


    if (file.exists(rv$newtifPath_cdpop)){
      rv$log <- paste0(rv$log, ' --- DONE');updateVTEXT(rv$log) # _______

      rv$tifready <- TRUE
      rv$tif <- newtifPath_cdpop
      params_txt <- updateParamsTEXT(params_txt = params_txt, sr = TRUE)


      output$ll_map_cdpop <- leaflet::renderLeaflet({
        rv$tif_sp <- newtif <- terra::rast(newtifPath_cdpop)
        #rv$tif_rng <- rng_newtif <- range(newtif[], na.rm = TRUE)
        rv$tif_rng <- rng_newtif <- getMnMx(rv$tif_sp)[1:2]

        rv$tif_pal <- tifPal <<-leaflet::colorNumeric(palette = "viridis", reverse = TRUE,
                                                      domain = rng_newtif, na.color = "transparent")

        makeLL(lastLL = "Surface resistance" )
      })
    }
  })


  observeEvent(input$in_cdpop_shp, {
    pdebug(devug=devug,sep='\n',pre='--','names(input)', 'str(input$in_dist_shp)') # _____________
    # invisible(suppressWarnings(tryCatch(file.remove(c(in_distance_shp, newin_distance_shp)), error = function(e) NULL)))
    if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
    rv$log <- paste0(rv$log, '\nLoading shapefile');updateVTEXT(rv$log) # _______

    inCdpopSessID <- sessionIDgen()
    pdebug(devug=devug,sep='\n',pre='--','is.null(rv$distrast)') # _____________


    if(!(rv$tifready)){
      rv$log <- paste0(rv$log, '\nSTOP: load a valid surface raster first');updateVTEXT(rv$log) # _______
    } else {

      inFiles <- input$in_cdpop_shp #
      inFiles$newFile <- paste0(tempFolder, '/', basename(inFiles$name))
      pdebug(devug=devug,sep='\n',pre='--','(inFiles)', 'print(inFiles)') # _____________

      file.copy(inFiles$datapath, inFiles$newFile);
      # try(file.remove(inFiles$datapath))

      inShp <<- loadShp(inFiles, tempFolder, rv$inDistSessID)
      pdebug(devug=devug,sep='\n',pre='--','is.null(rv$newtifPath_dist)', 'rv$newtifPath_dist') # _____________
      rv$ptsready <- TRUE
      rv$pts <- inShp$layer
      rv$shp <- inShp$shp

      rv$log <- paste0(rv$log, '\nShapefile loaded');updateVTEXT(rv$log) # _______

      if (any(class(inShp$shp) %in% 'sf')){

        output$ll_map_dist <- leaflet::renderLeaflet({

          params_txt <- updateParamsTEXT(params_txt = params_txt, pts = TRUE)

          shp <- st_transform(inShp$shp, crs = sf::st_crs("+proj=longlat +datum=WGS84"))
          shp$sortID <- 1:nrow(shp)
          rv$pts_sp <- shp

          makeLL()
        })
      }
    }
  })

  # > SURFACE ------------------

  observeEvent(input$in_sur_tif, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
      output$ll_map_h2r <- leaflet::renderLeaflet({

        # if(is.na(newtifPath)){
        #  rv$log <- paste0(rv$log, '\n -- Error uploading the "Habitat suitability" TIF file')
        #  updateVTEXT(rv$log)
        # } else {
        #  rv$newtifPath <- newtifPath
        #  rv$edi <- newtifPath
        #  rv$tif <- newtifPath
        #  rv$ediready <- TRUE
        #  rv$tifready <- TRUE
        #
        #  rv$tif_sp <- terra::rast(rv$tif)
        #  rv$tif_rng <- rng_newtif <- range(rv$tif_sp[], na.rm = TRUE)
        #  rv$tif_pal <<- leaflet::colorNumeric(palette = "viridis", reverse = TRUE,
        #                domain = rng_newtif+0.0, na.color = "transparent")
        #
        #  rv$edi_sp <- terra::rast(rv$edi)
        #  rv$edi_rng <- rng_newtif <- range(rv$edi_sp[], na.rm = TRUE)
        #  rv$edi_pal <- ediPal <<- leaflet::colorNumeric(palette = "magma", reverse = TRUE,
        #                     domain = rng_newtif, na.color = "transparent")
        #  rv$log <- paste0(rv$log, '--- DONE'); updateVTEXT(rv$log)
        #  makeLL()

        # (inEdiSessID <<- sessionIDgen())
        # rv$inEdiSessID <<- inEdiSessID
        # tifpath <<- paste0(tempFolder, '/in_edit_', inEdiSessID, '.tif')
        # tifpathfixed <- paste0(tempFolder, '/in_edit_fixed_', inEdiSessID, '.tif')
        #
        #
        # file.copy(input$in_edi_tif$datapath, tifpath);
        # rv$log <- paste0(rv$log, '\nUpdating raster: making pixels squared,-9999 as no data and checking coordinates systems')
        # updateVTEXT(rv$log)
        #
        # newtifPath <- fitRaster2cola(inrasterpath = tifpath, outrasterpath = tifpathfixed)
        # newtifPath <- ifelse(is.na(newtifPath), yes = tifpath, no = newtifPath)


        (inSurSessID <<- sessionIDgen())
        rv$inSurSessID <<- inSurSessID
        rv$orighs <- tifpath <- paste0(tempFolder, '/in_surface_', rv$inSurSessID, '.tif')
        tifpathfixed <- paste0(tempFolder, '/in_surface_fixed_', rv$inSurSessID, '.tif')


        file.copy(input$in_sur_tif$datapath, tifpath);
        if(file.exists(tifpath)){file.remove(input$in_sur_tif$datapath)}

        # try(file.remove(input$in_sur_tif$datapath))

        pdebug(devug=F,sep='\n',pre='- A',"tempFolder","inSurSessID",
               "rv$inSurSessID", "input$in_sur_tif$datapath",
               "rv$hsready", "tifPath", "tifpathfixed",
               "paste0(tempFolder, '/in_surface_', inSurSessID, '.tif')"
        )

        rv$log <- paste0(rv$log, '\nUpdating raster: making pixels squared,-9999 as no data and checking coordinates systems')
        updateVTEXT(rv$log)

        newtifPath <- fitRaster2cola(inrasterpath = tifpath, outrasterpath = tifpathfixed)
        newtifPath <<- ifelse(is.na(newtifPath), yes = NA, no = newtifPath)


        if(is.na(newtifPath)){
          rv$log <- paste0(rv$log, '\n -- Error uploading the "Habitat suitability" TIF file')
          shinyalert(title = "Surface resistance wasn't loaded",
                     text = paste0("Your raster must be less than ", COLA_DSS_UPL_MB,'MB\n',
                                   'be a valid GeoTiff file, ',
                                   'have a projected coordinate system, and\t',
                                   'a valid NoData value.'),
                     type = "error")
          updateVTEXT(rv$log)
        } else {

          # text = tagList(
          #   textInput("in_sui_name",
          #             HTML( paste0(
          #               ifelse(newtifPath != tifpath,
          #                      'Your raster was fixed',
          #                      "Your raster wasn't fixed"),
          #               "<br>Name for this suitability layer?")),
          #             suggestedName ) )

          suggestedNewName <- suggestName(rv$layersList, type = 'Suitability')

          shinyalert(html = TRUE, type = "success",
                     title = paste0("Surface resistance loaded succesfully<br>",
                                    'Layer name: ', suggestedNewName)
          )

          rv$layersList <- funLayersList(df = rv$layersList, tempFolder,
                                         inout = 'in', type =  'Suitability',
                                         internal = newtifPath, public = suggestedNewName)

          updateSelectizeInput( # inputs
            session, "in_name_hs",
            choices = unlist(subset(rv$layersList, type == 'Suitability')[,'public']),
            selected = getLast(rv$layersList, 'Suitability', 'public')
            #, server = TRUE
          )

          updateSelectizeInput( # inputs points
            session, "in_points_ly",
            choices = unlist(subset(rv$layersList, type %in% c('Suitability', 'Resistance'))[,'public']),
            selected = c(getLast(rv$layersList, 'Resistance', 'public'), getLast(rv$layersList, 'Suitability', 'public'))[1]
            , server = TRUE
          )

          updateColaLayersLists(layersList = rv$layersList)

          params_txt <- updateParamsTEXT(params_txt = params_txt, hs = TRUE)
          rv$hs <- newtifPath
          rv$hsready <- TRUE

          pdebug(devug=devug,sep='\n',pre='-',"tempFolder","inSurSessID",
                 "rv$inSurSessID", "newtifPath")

          rv$log <- paste0(rv$log, '--- DONE')
          updateVTEXT(rv$log)


          rv$hs_sp <- terra::rast(rv$hs)
          #rng_newtif <- c(newtif@data@min, newtif@data@max)
          #rv$hs_rng <- rng_newtif <- range(rv$hs_sp[], na.rm = TRUE)
          rv$hs_rng <- rng_newtif <- getMnMx(rv$hs)

          updateTextInput(session, inputId = "in_sur_3",
                          value = max(rv$hs_rng[1], 0, na.rm = TRUE))
          updateTextInput(session, inputId = "in_sur_4", value = rv$hs_rng[2])

          rv$hs_pal <- hsPal <<- leaflet::colorNumeric(palette = "magma", reverse = TRUE,
                                                       domain = rng_newtif, na.color = "transparent")

          makeLL(lastLL = "Habitat suitability")
        }
      })
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })


  observeEvent(input$h2rsample, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart

      # delay(500, {
      #   req(status("running"))
      # })
      # #showStartStop( );
      # for(i in 1:100){
      #   1+1
      # }

      if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
      # rv <- list(newtifPath = '/data/temp//E-2023082911285005_file3112135d2b4c//in_surface_V-2023082911285705_file3112303ea820.tif',
      #      inSurSessID = 'V-2023082911285705_file3112303ea820')
      # input <- list(in_sur_3 = 0, in_sur_4 =100, in_sur_5 = 100, in_sur_6 = 1, in_sur_7 = -9999)
      # (hs2rs_samp_file <- system.file(package = 'cola', 'sampledata/sampleTif.tif'))
      # rv <<- list(hs = hs2rs_samp_file)
      output$ll_map_h2r <- leaflet::renderLeaflet({

        (inSurSessID <<- sessionIDgen())
        rv$inSurSessID <- inSurSessID

        suggestedName <- suggestName(rv$layersList, type = 'Suitability')
        shinyalert(html = TRUE, type = "success",
                   title = paste0("Surface resistance loaded succesfully<br>",
                                  'Layer name: ', suggestedName)
        )

        rv$layersList <- funLayersList(df = rv$layersList, tempFolder,
                                       inout = 'in', type =  'Suitability',
                                       internal = hs2rs_samp_file,
                                       public = suggestedName)

        updateSelectizeInput(
          session, "in_name_hs",
          choices = unlist(subset(rv$layersList, type == 'Suitability')[,'public']),
          selected = getLast(rv$layersList, 'Suitability', 'public')
          #, server = TRUE
        )

        updateSelectizeInput( # inputsPoints
          session, "in_points_ly",
          choices = unlist(subset(rv$layersList, type %in% c('Suitability', 'Resistance'))[,'public']),
          selected = c(getLast(rv$layersList, 'Resistance', 'public'), getLast(rv$layersList, 'Suitability', 'public'))[1]
          , server = TRUE
        )

        updateTextInput(
          session, "out_name_sur",
          value = suggestName(rv$layersList, type = 'Resistance')
          #, server = TRUE
        )

        updateColaLayersLists(layersList = rv$layersList)


        params_txt <- updateParamsTEXT(params_txt = params_txt, hs = TRUE)

        rv$hsready <- TRUE
        rv$hs <- hs2rs_samp_file

        rv$hs_sp <- terra::rast(hs2rs_samp_file)
        #rv$hs_rng <- rng_rstif <- range(hs2rs_tif[], na.rm = TRUE)
        rv$hs_rng <- rng_rstif <- getMnMx(rv$hs_sp)[1:2]

        updateTextInput(session, inputId = "in_sur_3", value = rv$hs_rng[1])
        updateTextInput(session, inputId = "in_sur_4", value = rv$hs_rng[2])

        rv$hs_pal <- rsPal <<- leaflet::colorNumeric(palette = "viridis", reverse = TRUE,
                                                     domain = rng_rstif, na.color = "transparent")
        # print('XXXX')
        # print(hs2rs_samp_file)
        # save(rv, file = 'rv.RData')
        # rv$llmap rv$hsready rv$tifready rv$ptsready # rv$llmap
        # rv$llmap <<- rv$llmap %>%
        # leafsurface <<- leaflet::leaflet() %>%leaflet::addTiles() %>%

        # pdebug(devug=devug,sep='\n',pre='---H2S\n'," hs2rs_tif[]") # = = = = = = = = = = = = = = = = = = =
        makeLL( lastLL = 'Habitat suitability')

      })

      showStartStop( FALSE ) ; status("finished") }); # actionhereclose

  })


  ## Run h2s
  observeEvent(input$h2r, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart

      if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
      if(rv$hsready){
        # rv <- list(newtifPath = '/data/temp//E-2023082911285005_file3112135d2b4c//in_surface_V-2023082911285705_file3112303ea820.tif',
        #      inSurSessID = 'V-2023082911285705_file3112303ea820')
        # input <- list(in_sur_3 = 0, in_sur_4 =100, in_sur_5 = 100, in_sur_6 = 1, in_sur_7 = -9999)

        rv$refresh <- FALSE
        disable("h2r")

        # output$plot0 <-renderPlot({
        #  plot(1, main = input$h2r)
        # })


        (inSurSessID <- sessionIDgen())
        #(inSurSessID2 <<- sessionIDgen())
        outs2r <- paste0(tempFolder, '/out_surface_', inSurSessID, '.tif')
        #pdebug(devug=devug,sep='\n',pre='---H2S\n',"inSurSessID", 'inSurSessID2', 'outs2r') # = = = = = = = = = = = = = = = = = = =

        rv$log <- paste0(rv$log, # _______
                         '\nCreating resistance surface');updateVTEXT(rv$log) # _______

        in_sur_7 <- ifelse(input$in_sur_7 == '', yes = guessNoData(rv$hs),
                           no = as.numeric(input$in_sur_7))
        in_sur_7 <- ifelse(is.na(in_sur_7), yes = guessNoData(rv$hs),
                           no = in_sur_7)
        shinyalert(html = TRUE, type = "info",
                   title = paste0("Task submitted. Please wait until the map is updated."))


        hs2rs_file <- tryCatch(
          sui2res_py(py = py,
                     #intif = rv$hs,
                     intif = subset(rv$layersList, public == input$in_name_hs)$internal,
                     outtif = outs2r,
                     minval = as.numeric(input$in_sur_3),
                     maxval = as.numeric(input$in_sur_4),
                     maxout = as.numeric(input$in_sur_5),
                     shape = as.numeric(input$in_sur_6),
                     nodata = in_sur_7,
                     prj = 'None'), error = function(e) list(log = e, file = ''))
        cat("\n --- Surf. resistance out:\n")
        print(hs2rs_file)


        if(file.exists(hs2rs_file$file)){

          params_txt <- updateParamsTEXT(params_txt = params_txt, sr = TRUE)

          rv$log <- paste0(rv$log, # _______
                           ' ... DONE');updateVTEXT(rv$log) #
          rv$tifready <- TRUE
          rv$tif <- hs2rs_file$file
          rv$tiforig <- hs2rs_file$file

          suggestedName <- suggestName(rv$layersList, type = 'Resistance')
          #cat('suggestedName:',  suggestedName, '\n')
          shinyalert(html = TRUE, type = "success",
                     title = paste0("Surface resistance created succesfully<br>",
                                    'Layer name: ', suggestedName)
          )

          rv$layersList <- funLayersList(
            df = rv$layersList, tempFolder,
            inout = 'out', type =  'Resistance',
            internal = rv$tif, public = suggestedName)


          # newOutput <- suggestName(rv$layersList, type = 'Resistance')

          ## Inputs boxes
          colaUpdateSelectizeInput(
            ids = c('in_name_sur_edi',
                    'in_name_sur_dis', 'in_name_sur_cdp',
                    'in_name_sur_crk', 'in_name_sur_lcc'),
            typex = 'Resistance', field = 'public', val = suggestedName)

          updateSelectizeInput( # inputsPoints
            session, "in_points_ly",
            choices = unlist(subset(rv$layersList, type %in% c('Suitability', 'Resistance'))[,'public']),
            selected = c(getLast(rv$layersList, 'Resistance', 'public'), getLast(rv$layersList, 'Suitability', 'public'))[1]
            , server = TRUE
          )

          updateColaLayersLists(layersList = rv$layersList)

          #rv <- list(tif_sp = terra::rast("/data/tempR//colaQCZ2025012818543305//out_surface_RTL2025012818544805.tif"))

          rv$tif_sp <- hs2rs_tif <- terra::rast(hs2rs_file$file)
          #rv$tif_rng <- rng_rstif <- range(hs2rs_tif[], na.rm = TRUE)
          rv$tif_rng <- rng_rstif <- getMnMx(rastPath = rv$tif_sp)[1:2]
          rv$tif_pal <- rsPal <<- leaflet::colorNumeric(
            palette = "viridis", reverse = TRUE,
            domain = rng_rstif, na.color = "transparent")

          # rv$llmap rv$hsready rv$tifready rv$ptsready # rv$llmap
          #rv$llmap <<- rv$llmap %>%
          #leafsurface <<- leaflet::leaflet() %>%leaflet::addTiles() %>%

          # pdebug(devug=devug,sep='\n',pre='---H2S\n'," hs2rs_tif[]") # = = = = = = = = = = = = = = = = = = =
          lastLLx <- "Surface resistance"
        } else {
          rv$log <- paste0(rv$log, '\n -- Error creating the "Surface resistance" TIF file')
          updateVTEXT(rv$log)
          lastLLx <- NULL
          shinyalert(html = TRUE, type = "error",
                     title = paste0("Surface resistance not created succesfully"),
                     text = hs2rs_file$log)
        }

        output$ll_map_h2r <- leaflet::renderLeaflet({
          makeLL(lastLL = lastLLx)
        })

      } # close if ready
      rv$refresh <- TRUE

      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })

  # output$plot0 <-renderPlot({
  #  if (is.numeric(rv$refresh)){
  #   shinyjs::enable("h2r")
  #   plot(1)
  #  }
  # })

  # observeEvent(rv$refresh, {
  #  if (rv$refresh){
  #   shinyjs::enable("h2r")
  #  }
  # })

  # observeEvent(input$h2r, {
  # })



  # > EDIT ------------------
  # > Draw notes ------------------
  # observeEvent(input$ll_map_edi_draw_new_feature, {
  # https://rdrr.io/cran/leaflet.extras/src/inst/examples/shiny/draw-events/app.R
  #  polDraw <- input$ll_map_edi_draw_new_feature # LEAFLETWIDGET_draw_new_feature
  #  save(polDraw, file = '/data/temp/draw.RData')
  # })
  # observeEvent(input$ll_map_edi_draw_start, {
  #  print("Start of drawing")
  #  print(input$ll_map_edi_draw_start)
  # })
  # # Stop of Drawing
  # observeEvent(input$ll_map_edi_draw_stop, {
  #  print("Stopped drawing")
  #  print(input$ll_map_edi_draw_stop)
  # })
  # # New Feature
  # observeEvent(input$ll_map_edi_draw_new_feature, {
  #  print("New Feature")
  #  print(input$ll_map_edi_draw_new_feature)
  # })
  # # Edited Features
  # observeEvent(input$ll_map_edi_draw_edited_features, {
  #  print("Edited Features")
  #  print(input$ll_map_edi_draw_edited_features)
  # })
  # # Deleted features
  # observeEvent(input$ll_map_edi_draw_deleted_features, {
  #  print("Deleted Features")
  #  print(input$ll_map_edi_draw_deleted_features)
  # })
  # # We also listen for draw_all_features which is called anytime
  # # features are created/edited/deleted from the map
  # observeEvent(input$ll_map_edi_draw_all_features, {
  #  print("VVVV----- All Features ------VVVV")
  #  print(input$ll_map_edi_draw_all_features)
  #  print("^^^^^^----- All Features ------^^^^")
  # })


  ## Load tif
  observeEvent(input$in_edi_tif, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
      #try(file.remove(c(tifpath, newtifPath)))
      invisible(suppressWarnings(tryCatch(file.remove(c(tifpath, newtifPath, tifpathfixed)),
                                          error = function(e) NULL)))

      output$ll_map_edi <- leaflet::renderLeaflet({
        # tempFolder <- '/data/temp//T2023082911164705_file3112795957d7/'
        #tifpath <- '/data/temp//T2023082911164705_file3112795957d7//in_surface_C2023082911165605_file31126374e76.tif'
        #inSurSessID <- 'C2023082911165605_file31126374e76'
        (inEdiSessID <<- sessionIDgen())
        rv$inEdiSessID <<- inEdiSessID
        rv$tiforig <- tifpath <<- paste0(tempFolder, '/in_edit_', inEdiSessID, '.tif')
        tifpathfixed <- paste0(tempFolder, '/in_edit_fixed_', inEdiSessID, '.tif')

        file.copy(input$in_edi_tif$datapath, tifpath);
        if (file.exists(tifpath)){ file.remove(input$in_edi_tif$datapath)}
        #try(file.remove(input$in_sur_tif$datapath))
        #if(devug){ print(' ----- input$in_sur_tif'); print(input$in_sur_tif); print(tifpath); file.exists(tifpath)}

        rv$log <- paste0(rv$log, '\nUpdating raster: making pixels squared,-9999 as no data and checking coordinates systems')
        updateVTEXT(rv$log)

        newtifPath <- fitRaster2cola(inrasterpath = tifpath, outrasterpath = tifpathfixed)
        newtifPath <- ifelse(is.na(newtifPath), yes = tifpath, no = newtifPath)

        if(is.na(newtifPath)){
          rv$log <- paste0(rv$log, '\n -- Error uploading the "Habitat suitability" TIF file')
          shinyalert(title = "Surface resistance wasn't loaded",
                     text = paste0("Your raster must be less than ", COLA_DSS_UPL_MB,'MB\n',
                                   'be a valid GeoTiff file, ',
                                   'have a projected coordinate system, and\t',
                                   'a valid NoData value.'),
                     type = "error")
          updateVTEXT(rv$log)

        } else {

          suggestedName <- suggestName(
            rv$layersList, type = 'Resistance')

          shinyalert(html = TRUE, type = "success",
                     title = paste0("Surface resistance loaded succesfully<br>",
                                    'Layer name: ', suggestedName)
          )

          rv$layersList <- funLayersList(
            df = rv$layersList, tempFolder,
            inout = 'in', type =  'Resistance',
            internal = newtifPath, public = suggestedName)

          updateSelectizeInput( # Existing layers
            session, "in_name_sur_edi",
            choices = unlist(subset(rv$layersList, type == 'Resistance')[,'public']),
            selected = getLast(rv$layersList, 'Resistance', 'public')
            #, server = TRUE
          )

          updateSelectizeInput( # inputsPoints
            session, "in_points_ly",
            choices = unlist(subset(rv$layersList, type %in% c('Suitability', 'Resistance'))[,'public']),
            selected = c(getLast(rv$layersList, 'Resistance', 'public'), getLast(rv$layersList, 'Suitability', 'public'))[1]
            , server = TRUE
          )

          updateTextInput( # New layer name
            session, "out_name_sur_edi",
            value = suggestName(rv$layersList, type = 'Resistance')
            #, server = TRUE
          )


          params_txt <- updateParamsTEXT(params_txt = params_txt, sr = TRUE)

          rv$newtifPath <- newtifPath
          rv$edi <- newtifPath
          rv$tif <- newtifPath
          rv$ediready <- TRUE
          rv$tifready <- TRUE


          rv$tif_sp <- terra::rast(rv$tif)
          #rv$tif_rng <- rng_newtif <- range(rv$tif_sp[], na.rm = TRUE)
          rv$tif_rng <- rng_newtif <- getMnMx(rv$tif_sp)[1:2]


          rv$tif_pal <<- leaflet::colorNumeric(palette = "viridis", reverse = TRUE,
                                               domain = rng_newtif+0.0, na.color = "transparent")

          rv$edi_sp <- terra::rast(rv$edi)
          #rv$edi_rng <- rng_newtif <- range(rv$edi_sp[], na.rm = TRUE)
          rv$tif_rng <- rng_newtif <- getMnMx(rv$edi_sp)[1:2]

          rv$edi_pal <- ediPal <<- leaflet::colorNumeric(palette = "magma", reverse = TRUE,
                                                         domain = rng_newtif+0.0, na.color = "transparent")

          rv$log <- paste0(rv$log, '--- DONE'); updateVTEXT(rv$log)

          # newtifPath <- "/data/temp/GA2023090812182205file1266634e12b//in_surface_MN2023090812183705file12666abd01f1.tif"
          #pdebug(devug=devug,sep='\n',pre='-',"tifpath", "newtifPath", "rv$newtifPath", "rv$hs", "rv$hsready")

          makeLL( lastLL = 'Surface resistance')
        }
      })
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })

  ## Load shp
  observeEvent(input$in_edi_shp, {
    if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
    # invisible(suppressWarnings(tryCatch(file.remove(c(in_lcc_shp, newin_lcc_shp)), error = function(e) NULL)))
    pdebug(devug=devug,sep='\n',pre='\n---- EDI - SHP\n','rv$ptsready', 'rv$pts', 'rv$ptsready', 'rv$pts','rv$inLccSessID') # _____________

    rv$log <- paste0(rv$log, '\nLoading scenario shapefile');updateVTEXT(rv$log) # _______

    ## Create session IF if started from this tab
    if(is.null(rv$inEdiSessID)){
      (inEdiSessID <<- sessionIDgen())
      rv$inEdiSessID <- inEdiSessID
    }

    pdebug(devug=devug,sep='\n',pre='--', 'inEdiSessID', 'rv$inEdiSessID') # _____________

    inFiles <- input$in_edi_shp #

    inFiles$newFile <- paste0(tempFolder, '/', basename(inFiles$name))
    pdebug(devug=devug,sep='\n',pre='\n--','print(inFiles)', 'inFiles$newFile', 'tempFolder') # _____________

    file.copy(inFiles$datapath, inFiles$newFile);
    # try(file.remove(inFiles$datapath))
    #if(devug){save(inFiles, file = paste0(tempFolder, '/shpfiles.RData'))}



    inShp <<- loadShp(inFiles, tempFolder, rv$inEdiSessID, rastTemp = rv$tif_sp)
    print( ' =================== print( inShp$shp ')
    print( inShp$shp )

    save(inShp, inFiles, file = paste0(tempFolder, '/debug_edi_shp_inShp_inFiles.RData'))

    if ( any(class(inShp$shp) %in% 'sf') ){
      # if(class(inShp$shp) == 'SpatialPointsDataFrame'){

      rv$sceready <- TRUE
      rv$sce <- inShp$layer
      rv$shp <- inShp$shp
      rv$sce_sp <- inShp$shp
      rv$log <- paste0(rv$log, ' -- Scenario shapefile loaded');
      updateVTEXT(rv$log) # _______

      pdebug(devug=devug,sep='\n',pre='---- LOAD SCE SHP\n','rv$sceready', 'rv$sce', 'rv$inEdiSessID') # _____________

      sce <- st_transform(inShp$shp, crs = sf::st_crs("+proj=longlat +datum=WGS84"))
      sce$sortID <- 1:nrow(sce)
      rv$edi_sp <- sce

      print( ' =================== print(rv$edi_sp) ')
      print(rv$edi_sp)

      bounds <- sce %>% st_bbox() %>% as.character()
      proxy <- leafletProxy("ll_map_edi")
      #proxy <- leaflet() %>% addTiles() %>% addRasterImage(terra::rast('/data/tempR//colaQLD2024092011544605/in_edit_fixed_XPX2024092011553205.tif'))
      #print (getwd()); save(sce, file = 'sce_debug_edi_shp.RData'); print (sce)
      proxy %>% #remove(layerId = 'SurfaceResistance') %>%
        removeShape('pol') %>%
        leaflet::addPolygons(data = sce, color = 'darkblue', fillColor = 'darkblue', group = "pol") %>%
        fitBounds(bounds[1], bounds[2], bounds[3], bounds[4])

      # output$ll_map_edi <- leaflet::renderLeaflet({
      #  makeLL( )
      # })
    }
  })

  isolate(observeEvent(input$in_name_sur_edi, {
    # status("running"); showStartStop(  ); delay(1,{ # actionherestart
    if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
    if(rv$tifready){
      # print('Second print LL for SR update')
      rv$tif <-   subset(rv$layersList, public == input$in_name_sur_edi)$internal
      rv$tiforig <- subset(rv$layersList, public == input$in_name_sur_edi)$internal
      rv$tif_sp <- terra::rast(rv$tif)
      rv$tif_rng <- getMnMx(rv$tif_sp)
      rv$tif_rng <- rng_rstif <- getMnMx(rv$tif_sp)[1:2]

      rv$tif_pal <- rsPal <<- leaflet::colorNumeric(palette = "viridis", reverse = TRUE,
                                                    domain = rng_rstif, na.color = "transparent")

      makeLL( lastLL = 'Surface resistance')
    }
    # showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  }))

  ## Run Edi sum ---
  isolate(observeEvent(input$edi, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
      #polDraw <- input$ll_map_edi_draw_new_feature # LEAFLETWIDGET_draw_new_feature
      polDraw <- input$ll_map_edi_draw_all_features # LEAFLETWIDGET_draw_new_feature
      save(polDraw, file = paste0(tempFolder, '/draw.RData'))

      if(input$in_edi_val != 0 & input$in_edi_val != "0" & rv$tifready & (!is.null(polDraw) | isTRUE(rv$sceready)) ){
        # rv <- list(tif = '/data/temp/XS2023100319220605file859285936e77a/in_edit_TG2023100319221605file8592817dc90f8.tif')
        # rv$tif_sp <- terra::rast(rv$tif)
        # input <- list(in_sur_3 = 0, in_sur_4 =100, in_sur_5 = 100, in_sur_6 = 1, in_sur_7 = -9999)

        # print(input$in_edi_val)
        # print(polDraw)
        # print(num2Burn)
        # (load('/data/tempR/draw4pol.RData'))
        # (load('/home/shiny/cola/inst/app/sce_debug_edi_shp.RData')); print (sce)

        ## Not required as string or numeric is passed to the
        # if (in_edi_val %in% colnames(sce)){
        #   num2Burn <- in_edi_val
        #  }

        output$ll_map_edi <- leaflet::renderLeaflet({
          (inEdiSessID2 <<- sessionIDgen())
          rv$inEdiSessID2 <<- inEdiSessID2
          editRastpath <<- paste0(tempFolder, '/in_editrast_', inEdiSessID2, '.tif')
          editShppath <<- paste0(tempFolder, '/in_editrast_', inEdiSessID2, '.shp')

          rv$log <- paste0(rv$log, # _______
                           '\n -- Creating scenario');updateVTEXT(rv$log) #

          #### .................

          #input <- list(in_edi_val = '8')
          num2Burn <<- input$in_edi_val
          val2Burn <<- input$in_edi_val
          isValidVal <- ifelse(is.numeric(as.numeric(val2Burn)), yes = TRUE, no = FALSE)
          lineBuffW <<- input$in_edi_wid
          useColumn <<- FALSE


          # num2Burn <- 'try'
          # in_edi_val <- input$in_edi_val
          # #in_edi_val <- 'ID'
          pdebug(devug=devug,sep='\n',
                 pre='-',"num2Burn", "input$in_edi_val", "rv$tif", 'rv$sceready')

          ## Define if use shape or draw
          if( isTRUE(rv$sceready) ){

            ## Uses shapefile
            pol2Rastx <- rv$sce_sp # polPath
            # pol2use <- sce # polPath

            ## Assign column
            if(!isValidVal & (num2Burn %in% colnames(pol2Rastx))){ # num2Burn <- 'ID'
              isValidVal <- TRUE
              useColumn <<- TRUE
              #  pol2Rastx$val2burn <- as.data.frame(pol2Rastx)[, num2Burn] # polPath
              # } else {
              #  validVal <- FALSE
              #  pol2Rastx$val2burn <- num2Burn

            }
            polPath <<- rv$sce
            # pdebug(devug=devug,sep='\n',pre='-', "'Sce shape'", "polPath", polPath)


          } else if( !is.null(polDraw) ) {

            cat(' Replace -- draw \n')
            ## Uses draw polygon
            rt <- terra::rast(rv$tif)
            rastRes <- res(rt)
            (rastCRS <- st_crs(rt))

            pol2Rast <- tryCatch(draws2Features(polDraw, rastCRS = rastCRS, distLineBuf = min(rastRes) * lineBuffW ), error = function(e) NULL)
            # pol2Rastx <- st_sf(data.frame(a = 1:length(pol2Rast), pol2Rast))

            pol2Rastx <- st_as_sf( pol2Rast)
            pol2Rastx$val2burn <- num2Burn

            polPath <<- gsub('.tif$', '_scepol.shp', rv$tif)

            ## Write polygon
            sf::st_write( obj = pol2Rastx,
                          dsn = dirname(polPath),
                          layer = tools::file_path_sans_ext(basename(polPath)),
                          driver = 'ESRI Shapefile',
                          append = FALSE,
                          overwrite_layer = TRUE)
          }


          if( isValidVal ){
            ## Burn the value of the polygon into the rast
            ## if the value to burn is either a number or a column
            pdebug(devug=devug,sep='\n',pre='-- Sum pixel',
                   "polPath", 'val2burn')


            ## Burn the value of the polygon into the rast
            burned <<- tryCatch(burnShp(polPath = polPath,
                                        burnval = input$in_edi_val, #val2burn,
                                        rastPath = subset(rv$layersList, public == input$in_name_sur_edi)$internal,#rv$tif,
                                        lineBuffW = as.numeric(input$in_edi_wid),
                                        att = input$in_edi_che,
                                        colu = useColumn,
                                        rastCRS = NA), error = function(e) NA)

          }
          # pdebug(devug=devug,sep='\n',pre='-',"burned")


          if(!is.na(burned)){
            rv$log <- paste0(rv$log, # _______
                             ' ... DONE');updateVTEXT(rv$log) #

            rv$tifready <- TRUE
            rv$tif <- burned
            rv$tiforig <- burned
            rv$tif_sp <- terra::rast(rv$tif)
            rv$tif_rng <- getMnMx(rv$tif_sp)

            #### ......
            suggestedName <- suggestName(rv$layersList, type = 'Resistance')
            shinyalert(html = TRUE, type = "success",
                       title = paste0("Surface resistance created succesfully<br>",
                                      'Layer name: ', suggestedName)
            )

            rv$layersList <- funLayersList(
              df = rv$layersList, tempFolder,
              inout = 'out', type =  'Resistance',
              internal = rv$tif, public = suggestedName)

            ## Inputs boxes
            colaUpdateSelectizeInput(
              ids = c('in_name_sur_edi', 'in_points_ly', 'in_name_sur_dis', 'in_name_sur_cdp',
                      'in_name_sur_crk', 'in_name_sur_lcc'),
              typex = 'Resistance', field = 'public', val = suggestedName)

            #### ......
            updateSelectizeInput( # inputsPoints
              session, "in_points_ly",
              choices = unlist(subset(rv$layersList, type %in% c('Suitability', 'Resistance'))[,'public']),
              selected = c(getLast(rv$layersList, 'Resistance', 'public'), getLast(rv$layersList, 'Suitability', 'public'))[1]
              , server = TRUE
            )


            # rv$tif2s <- resampIfNeeded(burned)
            # rv$tif0 <- burned
            # rv$tif_sp <- terra::rast(burned)
            # rv$tif2s_sp <- terra::rast(rv$tif2s)

            #rv$tif_rng <- rng_rstif <- range(rv$tif_sp[], na.rm = TRUE)
            rv$tif_rng <- rng_rstif <- getMnMx(rv$tif_sp)[1:2]

            rv$tif_pal <- rsPal <<- leaflet::colorNumeric(palette = "viridis", reverse = TRUE,
                                                          domain = rng_rstif, na.color = "transparent")

            makeLL( lastLL = 'Surface resistance')

          } else {
            rv$log <- paste0(rv$log, '\n -- Error creating the "Surface resistance" TIF file')
            updateVTEXT(rv$log)
            shinyalert(title = "Surface resistance wasn't created",
                       type = "error")
          }

          #### .................

        })
      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })
  )

  ## Run Edi replace ---
  isolate(observeEvent(input$rpl, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      polDraw <- input$ll_map_edi_draw_all_features # LEAFLETWIDGET_draw_new_feature

      if( input$in_edi_val != 0 & input$in_edi_val != "0" &
          rv$tifready & (!is.null(polDraw) | isTRUE(rv$sceready)) ){

        output$ll_map_edi <- leaflet::renderLeaflet({

          (inEdiSessID2 <<- sessionIDgen())
          rv$inEdiSessID2 <<- inEdiSessID2
          editRastpath <<- paste0(tempFolder, '/in_editrast_', inEdiSessID2, '.tif')
          editShppath <<- paste0(tempFolder, '/in_editrast_', inEdiSessID2, '.shp')

          rv$log <- paste0(rv$log, # _______
                           '\n -- Creating scenario');updateVTEXT(rv$log) #

          #input <- list(in_edi_val = '8')
          num2Burn <<- input$in_edi_val
          val2Burn <<- input$in_edi_val
          isValidVal <- ifelse(is.numeric(as.numeric(val2Burn)), yes = TRUE, no = FALSE)
          lineBuffW <<- input$in_edi_wid
          useColumn <<- FALSE


          # num2Burn <- 'try'
          # in_edi_val <- input$in_edi_val
          # #in_edi_val <- 'ID'
          pdebug(devug=devug,sep='\n',
                 pre='-',"num2Burn", "input$in_edi_val", "rv$tif", 'rv$sceready')

          ## Define if use shape or draw
          if( isTRUE(rv$sceready) ){

            print(' Replace -- shapefile')

            ## Uses shapefile
            pol2Rastx <- rv$sce_sp # polPath
            # pol2use <- sce # polPath

            ## Assign column
            if(!isValidVal & (num2Burn %in% colnames(pol2Rastx))){ # num2Burn <- 'ID'
              isValidVal <- TRUE
              useColumn <<- TRUE
              #  pol2Rastx$val2burn <- as.data.frame(pol2Rastx)[, num2Burn] # polPath
              # } else {
              #  validVal <- FALSE
              #  pol2Rastx$val2burn <- num2Burn

            }
            polPath <<- rv$sce

            # pdebug(devug=devug,sep='\n',pre='-', "'Sce shape'", "polPath", polPath)

            print(' Replace -- shapefile2')

          } else if( !is.null(polDraw) ) {

            print(' Replace -- draw')
            ## Uses draw polygon
            rt <- terra::rast(rv$tif)
            rastRes <- res(rt)
            (rastCRS <- st_crs(rt))

            pol2Rast <- draws2Features(polDraw, rastCRS = rastCRS, distLineBuf = min(rastRes) * lineBuffW )
            # pol2Rastx <- st_sf(data.frame(a = 1:length(pol2Rast), pol2Rast))
            pol2Rastx <- st_as_sf( pol2Rast)
            pol2Rastx$val2burn <- num2Burn

            polPath <<- gsub('.tif$', '_scepol.shp', rv$tif)

            ## Write polygon
            sf::st_write( obj = pol2Rastx,
                          dsn = dirname(polPath),
                          layer = tools::file_path_sans_ext(basename(polPath)),
                          driver = 'ESRI Shapefile',
                          append = FALSE,
                          overwrite_layer = TRUE)
          }


          if( isValidVal ){
            ## Burn the value of the polygon into the rast
            ## if the value to burn is either a number or a column
            pdebug(devug=devug,sep='\n',pre='-- Replace pixel',
                   "polPath", polPath)

            if( os %in% c('Darwin', 'Windows')){
              burned <<- tryCatch(replacePixels(polPath = polPath,
                                                # lineBuffW = as.numeric(input$in_edi_wid),
                                                att = input$in_edi_che,
                                                burnval = val2Burn,
                                                colu = useColumn,
                                                rastPath = rv$tif,
                                                rastCRS = NA,
                                                gdal = FALSE), error = function(e) NA)

            } else{  # if (os %in% 'Linux'){
              burned <<- tryCatch(replacePixels(polPath = polPath,
                                                # lineBuffW = as.numeric(input$in_edi_wid),
                                                att = input$in_edi_che,
                                                colu = useColumn,
                                                burnval = val2Burn,
                                                rastPath = rv$tif,
                                                rastCRS = NA,
                                                gdal = TRUE), error = function(e) NA)
            }
            pdebug(devug=devug,sep='\n',pre='-',"burned")

            if(!is.na(burned)){
              rv$log <- paste0(rv$log, # _______
                               ' ... DONE');updateVTEXT(rv$log) #

              rv$tifready <- TRUE
              rv$tif <<- burned
              rv$tiforig <<- burned
              rv$tif_sp <<- terra::rast(burned)

              #### ......
              suggestedName <- suggestName(rv$layersList, type = 'Resistance')
              shinyalert(html = TRUE, type = "success",
                         title = paste0("Surface resistance created succesfully<br>",
                                        'Layer name: ', suggestedName)
              )

              rv$layersList <- funLayersList(
                df = rv$layersList, tempFolder,
                inout = 'out', type =  'Resistance',
                internal = rv$tif, public = suggestedName)

              ## Inputs boxes
              colaUpdateSelectizeInput(
                ids = c('in_name_sur_edi', 'in_points_ly', 'in_name_sur_dis', 'in_name_sur_cdp',
                        'in_name_sur_crk', 'in_name_sur_lcc'),
                typex = 'Resistance', field = 'public', val = suggestedName)

              #### ......
              updateSelectizeInput( # inputsPoints
                session, "in_points_ly",
                choices = unlist(subset(rv$layersList, type %in% c('Suitability', 'Resistance'))[,'public']),
                selected = c(getLast(rv$layersList, 'Resistance', 'public'), getLast(rv$layersList, 'Suitability', 'public'))[1]
                , server = TRUE
              )

              #rv$tif_rng <- rng_rstif <- range(rv$tif_sp[], na.rm = TRUE)
              rv$tif_rng <- rng_rstif <- getMnMx(rv$tif_sp)[1:2]

              rv$tif_pal <- rsPal <<- leaflet::colorNumeric(palette = "viridis", reverse = TRUE,
                                                            domain = rng_rstif, na.color = "transparent")

              makeLL( lastLL = 'Surface resistance')

            } else {
              rv$log <- paste0(rv$log, '\n -- Error creating the "Surface resistance" TIF file')
              updateVTEXT(rv$log)
              shinyalert(title = "Surface resistance wasn't created",
                         type = "error")
            }
          } else {
            rv$log <- paste0(rv$log, # _______
                             '\n Editing scenario: "', val2Burn , '" not a column or valid value');updateVTEXT(rv$log) #
            shinyalert(title = "Surface resistance wasn't created",
                       text = paste0('\n Editing scenario: "', val2Burn , '" not a column or valid value'),
                       type = "error")
          }
        })
      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })
  )


  # > POINTS ------------------

  ## Load res tif in pts tab
  observeEvent(input$in_points_tif, {
    # invisible(suppressWarnings(tryCatch(file.remove(c(rv$tifpathpts, rv$tifpathptsfix)),
    #                   error = function(e) NULL)))
    if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
    if(is.null(rv$inSurSessID)){
      #pdebug(devug=devug,sep='\n',pre='-','rv$inSurSessID')
      (inSurSessID <- sessionIDgen())
      rv$inSurSessID <- inSurSessID
      pdebug(devug=devug,sep='\n',pre='-','rv$inSurSessID')
    }

    if(is.null(rv$inPointsSessID)){
      (inPointsSessID <- sessionIDgen())
      rv$inPointsSessID <- inPointsSessID
    }

    rv$tiforig <- paste0(tempFolder, '/in_points_', rv$inPointsSessID, '.tif')
    file.copy(input$in_points_tif$datapath, rv$tiforig);
    # try(file.remove(input$in_points_tif$datapath))
    # pdebug(devug=devug,sep='\n',pre='---H2S\n'," hs2rs_tif[]") # = = = = = = = = = = = = = = = = = = =

    rv$log <- paste0(rv$log, '\nUpdating raster: making pixels squared,-9999 as no data and checking coordinates systems');updateVTEXT(rv$log) # _______

    rv$tifpathptsfix <- paste0(tempFolder, '/in_points_fixed_', rv$inPointsSessID, '.tif')
    pdebug(devug=devug,sep='\n',pre='-','rv$tiforig')
    newtifPath_pts <- fitRaster2cola(inrasterpath = rv$tiforig, outrasterpath = rv$tifpathptsfix)
    newtifPath_pts <- ifelse(is.na(newtifPath_pts), yes = rv$tiforig, no = newtifPath_pts)
    rv$newtifpathpts <- newtifPath_pts

    if (file.exists(rv$newtifpathpts)){
      params_txt <- updateParamsTEXT(params_txt = params_txt, sr = TRUE)

      rv$log <- paste0(rv$log, ' --- DONE');updateVTEXT(rv$log) # _______
      rv$tifready <- TRUE
      rv$tif <- newtifPath_pts

      output$ll_map_points <- leaflet::renderLeaflet({


        suggestedNewName <- suggestName(rv$layersList, type = 'Resistance')

        shinyalert(html = TRUE, type = "success",
                   title = paste0("Surface resistance loaded succesfully<br>",
                                  'Layer name: ', suggestedNewName)
        )

        rv$layersList <- funLayersList(df = rv$layersList, tempFolder,
                                       inout = 'in', type =  'Resistance',
                                       internal = newtifPath_pts,
                                       public = suggestedNewName)

        updateSelectizeInput( # inputs
          session, "in_points_ly",
          choices = unlist(subset(rv$layersList, type == 'Resistance')[,'public']),
          selected = getLast(rv$layersList, 'Suitability', 'public')
          #, server = TRUE
        )

        updateColaLayersLists(rv$layersList)

        rv$tif_sp <- newtif_pts <- terra::rast(rv$newtifpathpts)
        #rv$tif_rng <- rng_newtif_pts <- range(newtif_pts[], na.rm = TRUE)
        rv$tif_rng <- rng_newtif_pts <- getMnMx(rv$tif_sp)


        updateTextInput(session, inputId = "in_points_3", value = rv$tif_rng[1])
        updateTextInput(session, inputId = "in_points_4", value = rv$tif_rng[2])

        rv$tif_pal <- ptsPal <<- leaflet::colorNumeric(palette = "viridis", reverse = TRUE,
                                                       domain = rng_newtif_pts, na.color = "transparent")

        makeLL( lastLL = 'Surface resistance')
        #
        # llmap <<- rv$llmap %>% removeImage(layerId = 'SurfaceResistance') %>%
        #  removeControl('legendSurface') %>%
        #  addRasterImage(newtif_pts, colors = ptsPal, opacity = .7,
        #         group = "Surface resistance", layerId = 'SurfaceResistance') %>%
        #  addLegend(pal = ptsPal, values = newtif_pts[], layerId = 'legendSurface',
        #       position = 'topleft',
        #       title= "Resistance"#, opacity = .3
        #       #, labFormat = labelFormat(transform = function(x) sort(x, decreasing = TRUE))
        #  ) %>% leaflet::addLayersControl(
        #   baseGroups = c("OpenStreetMap", "Esri.WorldImagery"),
        #   overlayGroups = c("Habitat suitability", "Surface resistance"),
        #   options = leaflet::layersControlOptions(collapsed = FALSE)
        #  ) %>% clearBounds() %>% leaflet::addProviderTiles( "Esri.WorldImagery", group = "Esri.WorldImagery" )
        #
        #
        # rv$llmap <<- llmap
        # updateLL(llmap)
        # # leafsurface
        # #llmap
        # rv$llmap
      })
    } else {
      shinyalert(title = "Surface resistance wasn't loaded",
                 text = paste0("Your raster must be less than ", COLA_DSS_UPL_MB,'MB\n',
                               'be a valid GeoTiff file, ',
                               'have a projected coordinate system, and\t',
                               'a valid NoData value.'),
                 type = "error")
    }
  })

  ## Load HS in pts point
  observeEvent(input$in_points_hs, {
    # invisible(suppressWarnings(tryCatch(file.remove(c(rv$tifpathpts, rv$tifpathptsfix)),
    #                   error = function(e) NULL)))
    if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
    if(is.null(rv$inSurSessID)){
      (inSurSessID <- sessionIDgen())
      rv$inSurSessID <- inSurSessID
      pdebug(devug=devug,sep='\n',pre='-','rv$inSurSessID')
    }

    if(is.null(rv$inPointsSessID)){
      (inPointsSessID <- sessionIDgen())
      rv$inPointsSessID <- inPointsSessID
    }

    rv$tifpathpts <- paste0(tempFolder, '/in_pointshs_', rv$inPointsSessID, '.tif')
    file.copy(input$in_points_hs$datapath, rv$tifpathpts);
    rv$log <- paste0(rv$log, '\nUpdating raster: making pixels squared,-9999 as no data and checking coordinates systems');updateVTEXT(rv$log) # _______

    rv$tifpathptsfix <- paste0(tempFolder, '/in_pointshs_fixed_', rv$inPointsSessID, '.tif')
    newtifPath_pts <- fitRaster2cola(inrasterpath = rv$tifpathpts, outrasterpath = rv$tifpathptsfix)
    newtifPath_pts <<- ifelse(is.na(newtifPath_pts), yes = rv$tifpathpts, no = newtifPath_pts)
    rv$newtifPath_pts <- newtifPath_pts

    pdebug(devug=devug,sep='\n',pre='---PTS hs\n',"newtifPath_pts") # = = = = = = = = = = = = = = = = = = =
    print(rv$newtifPath_pts)

    if (file.exists(rv$newtifPath_pts)){
      params_txt <- updateParamsTEXT(params_txt = params_txt, hs = TRUE)
      rv$log <- paste0(rv$log, ' --- DONE');updateVTEXT(rv$log) # _______
      rv$hsready <- TRUE
      rv$hs <- newtifPath_pts
      # pdebug(devug=devug,sep='\n',pre='---PTS\n',"rv$hs") # = = = = = = = = = = = = = = = = = = =

      output$ll_map_points <- leaflet::renderLeaflet({

        suggestedNewName <- suggestName(rv$layersList, type = 'Suitability')

        shinyalert(html = TRUE, type = "success",
                   title = paste0("Habitat suitability loaded succesfully<br>",
                                  'Layer name: ', suggestedNewName)
        )

        rv$layersList <- funLayersList(df = rv$layersList, tempFolder,
                                       inout = 'in', type =  'Suitability',
                                       internal = newtifPath_pts,
                                       public = suggestedNewName)

        updateSelectizeInput( # inputsPoints
          session, "in_points_ly",
          choices = unlist(subset(rv$layersList, type %in% c('Suitability', 'Resistance'))[,'public']),
          selected = c(getLast(rv$layersList, 'Resistance', 'public'), getLast(rv$layersList, 'Suitability', 'public'))[1]
          , server = TRUE
        )


        # rv <- list(hs = '/data/temp/TO2024011617101505filebfa367c3d30//in_pointshs_QP2024011617103005filebfa42265b6d.tif')
        rv$hs_sp <- newtif_pts <- terra::rast(rv$hs)
        #rv$hs_rng <- rng_newtif_pts <- r ange(newtif_pts[], na.rm = TRUE)
        rv$hs_rng <- rng_newtif_pts <- getMnMx(rv$hs)[1:2]
        pdebug(devug=devug,sep='\n',pre='-','rv$hs_rng')

        updateColaLayersLists(rv$layersList)


        updateTextInput(session, inputId = "in_points_3", value = rv$hs_rng[1])
        updateTextInput(session, inputId = "in_points_4", value = rv$hs_rng[2])

        rv$hs_pal <- ptsPal <<- leaflet::colorNumeric(palette = "magma", reverse = TRUE,
                                                      domain = rng_newtif_pts, na.color = "transparent")
        makeLL( 'Habitat suitability')
      })
    } else {
      rv$log <- paste0(rv$log, '\n -- Error uploading the "Habitat suitability" TIF file')
      shinyalert(title = "Habitat suitability wasn't loaded",
                 text = paste0("Your raster must be less than ", COLA_DSS_UPL_MB,'MB\n',
                               'be a valid GeoTiff file, ',
                               'have a projected coordinate system, and\t',
                               'a valid NoData value.'),
                 type = "error")
      updateVTEXT(rv$log)
    }
  })


  observeEvent(input$points_py, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      if(! (rv$tifready | rv$hsready)){
        rv$log <- paste0(rv$log, ' \n Creating points -- No raster yet!');updateVTEXT(rv$log) # _______
        shinyalert(html = TRUE, type = "warning",
                   title = paste0("Resistance or Suitability not ready"),
                   text = 'Upload or generate resistance or suitability layer before uploading the points'
        )
      } else {

        output$plot0 <-renderPlot({
          shinyjs::disable("points_py")
          plot(1, main = input$points_py)
        })

        rv$log <- paste0(rv$log, ' \nCreating points');updateVTEXT(rv$log) # _______

        if(is.null(rv$inSurSessID)){
          pdebug(devug=devug,sep='\n',pre='-','rv$inSurSessID')
          (inSurSessID <- sessionIDgen())
          rv$inSurSessID <- inSurSessID
          pdebug(devug=devug,sep='\n',pre='-','rv$inSurSessID')
        }

        if(is.null(rv$inPointsSessID)){
          (inPointsSessID <- sessionIDgen())
          rv$inPointsSessID <- inPointsSessID
        }

        out_pts <- paste0(tempFolder, '/out_simpts_', rv$inSurSessID, '.shp')

        in_points_ly <<- ifelse(any(grep(pattern = 'resistance',
                                         tolower(input$in_points_ly))),
                                'Suitability', 'Resistance')

        in_points_ly <<- (input$in_points_ly)

        #ifelse(any(grep(pattern = 'resistance',
        #                                  tolower(input$in_points_ly))),
        #                         'Suitability', 'Resistance')
        #
        pdebug(devug=devug,sep='\n',pre='---PTS\n',
               "inPts", 'input$in_points_ly','in_points_ly',
               'rv$hs', 'rv$tif') # = = = = = = = = = = = = = = = = = = = http://18.190.026.82:8787/p/f2dab63b/#shiny-tab-tab_surface

        inPts <<- rv$hs
        intif4pts <<- subset(rv$layersList, public == in_points_ly)
        pdebug(devug=devug,sep='\n',pre='---PTS\n',
               "'SR'", 'intif4pts','rv$in_points_ly','in_points_ly',
               'rv$hs', 'rv$tif')

        shinyalert(html = TRUE, type = "info",
                   title = paste0("Task submitted. Please wait until the map is updated."))

        points_file <- tryCatch(
          points_py(py = py,
                    #intif = as.character(rv$tif),
                    intif = intif4pts$internal,
                    outshp = out_pts,
                    smin = max(0, as.numeric(input$in_points_3)),
                    smax = as.numeric(input$in_points_4),
                    npoints = as.numeric(input$in_points_5),
                    issuit = ifelse(grepl('Suit',in_points_ly), 'Yes', 'No')),
          error = function(e) list(log = e, file = ''))
        cat("\n --- Points out: \n")
        print(points_file)

        # if(in_points_ly == 'Resistance'){
        # }
        #
        # if(in_points_ly == 'Suitability'){
        #   inPts <<- rv$tif
        #   pdebug(devug=devug,sep='\n',pre='---PTS\n',
        #          "'HS'", 'rv$in_points_ly','in_points_ly',
        #          'rv$hs', 'rv$tif')
        #   points_file <- tryCatch(points_py(py = py,
        #                                     #intif = as.character(rv$hs),
        #                                     intif = subset(rv$layersList, public == in_points_ly)$internal,
        #                                     outshp = out_pts,
        #                                     smin = as.numeric(input$in_points_3),
        #                                     smax = as.numeric(input$in_points_4),
        #                                     npoints = as.numeric(input$in_points_5),
        #                                     issuit = 'Yes'
        #   ), error = function(e) list(log = e, file = ''))
        #   cat("\n --- Points out: \n")
        #   print(points_file)
        #
        # }

        # inPts <<- switch (in_points_ly,
        #         SurfaceResistance = rv$hs,
        #         HabitatSuitability = rv$tif)
        # print(points_file)

        # rv$log <- paste0(rv$log, ' \nCreating points');updateVTEXT(rv$log) # _______

        if (file.exists(points_file$file)){
          params_txt <- updateParamsTEXT(params_txt = params_txt, pts = TRUE)

          rv$pts <- points_file$file
          rv$ptsready <- TRUE

          suggestedNewName <- suggestName(rv$layersList, type = 'Points')

          shinyalert(html = TRUE, type = "success",
                     title = paste0("Points created succesfully<br>",
                                    'Layer name: ', suggestedNewName)
          )

          rv$layersList <- funLayersList(df = rv$layersList, tempFolder,
                                         inout = 'out', type =  'Points',
                                         internal =  points_file$file,
                                         public = suggestedNewName)


          #points_file <- "/data/temp/L2023090100204905file18e703e3d6298/out_simpts_J2023090100210305file18e7061e66c55.shp"
          # points_shpO <- sf::read_sf("C:/cola/colaLOK2025080203311905/out_simpts_XHW2025080203313005.shp")
          points_shp <- sf::read_sf(points_file$file)
          points_shp$sortID <- 1:nrow(points_shp)
          rv$pts_sp <<- points_shp
          # print('points_shpO')
          # print(points_shpO)
          rv$pts_sp_gcs <- sf::st_transform(points_shp, crs = sf::st_crs("+proj=longlat +datum=WGS84"))
          # print('rv$pts_sp on LL')
          # print(rv$pts_sp)
          # print('rv$pts_sp_gcs on LL')
          # print(rv$pts_sp_gcs)
          #
          #points_shp@data[, c('lng', 'lat')] <- points_shp@coords

          updateColaLayersLists(rv$layersList)

          rv$log <- paste0(rv$log, ' --- DONE');updateVTEXT(rv$log) # _______

          if(grepl('Suitability', in_points_ly )){
            lastLLx <-  'Habitat suitability'
          } else if(grepl('Resistance', in_points_ly )){
            lastLLx <- 'Surface resistance'
          }
        } else {
          rv$log <- paste0(rv$log, ' --- Error creating points');updateVTEXT(rv$log) # _______
          shinyalert(html = TRUE, type = "error",
                     title = paste0("Points no generated"),
                     text = points_file$log)
          lastLLx <- NULL
        }


        output$ll_map_points <- leaflet::renderLeaflet({
          makeLL( lastLL = lastLLx)
        })
        # if (in_points_ly == 'Resistance'){
        #   ## Inputs boxes
        #   colaUpdateSelectizeInput(
        #     ids = c('in_name_sur_edi',  'in_name_sur_dis', 'in_name_sur_cdp',
        #             'in_name_sur_crk', 'in_name_sur_lcc', 'in_name_crk_pri', 'in_name_lcc_pri'),
        #     typex = 'Resistance', field = 'public', val = newOutput)
        # } else if ( in_points_ly == 'Suitability'){
        #   colaUpdateSelectizeInput(
        #     ids = c('in_points_ly', 'in_name_hs'),
        #     typex = 'Suitability', field = 'public', val = newOutput)
        # }
        #
        # updateSelectizeInput( # inputsPoints
        #   session, "in_points_ly",
        #   choices = unlist(subset(rv$layersList, type %in% c('Suitability', 'Resistance'))[,'public']),
        #   selected = c(getLast(rv$layersList, 'Resistance', 'public'), getLast(rv$layersList, 'Suitability', 'public'))[1]
        #   , server = TRUE
        # )
        #### ......

        #temLL <- rv$llmap
        #save(temLL, file = '/data/tempR/ll.RData')
        #load('/data/tempR/ll.RData') # rv <- list(llmap = temLL); llmap = temLL

      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })

  ## update values
  observeEvent(input$in_points_ly, {
    if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
    in_points_ly <<- input$in_points_ly
    if(any(grepl('Suitability|Resistance', input$in_points_ly))){

      privLayer <- rv$layersList$internal[rv$layersList$public %in% input$in_points_ly]
      #cat('  Update input$in_points_ly | PRIV LAYER IS:', privLayer, '\n')
      privLayerRng <- getMnMx(privLayer)[1:2]

      updateTextInput(session, inputId = "in_points_3", value = privLayerRng[1])
      updateTextInput(session, inputId = "in_points_4", value = privLayerRng[2])

      # if(in_points_ly == 'SurfaceResistance'){
      #   updateTextInput(session, inputId = "in_points_3", value = rv$tif_rng[1])
      #   updateTextInput(session, inputId = "in_points_4", value = rv$tif_rng[2])
      # }
      #
      # if(in_points_ly == 'HabitatSuitability'){
      #   updateTextInput(session, inputId = "in_points_3", value = rv$hs_rng[1])
      #   updateTextInput(session, inputId = "in_points_4", value = rv$hs_rng[2])
      # }
    }
  })


  # > DISTANCE ------------------

  ##> vout_dist; ll_map_dist; dist_py; in_distance_3,
  ##> in_distance_shp in_dist_tif, inDistSessID distmap newtifPath_dist newshpPath_dist
  # distmap = NULL, distrast = NULL, distshp = NULL,

  observeEvent(input$in_dist_tif, {
    #invisible(suppressWarnings(tryCatch(file.remove(c(rv$tifpathdist, rv$newtifPath_dist)), error = function(e) NULL)))
    if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
    if(is.null(rv$inSurSessID)){
      #pdebug(devug=devug,sep='\n',pre='-','rv$inSurSessID')
      (inSurSessID <- sessionIDgen())
      rv$inSurSessID <- inSurSessID
      #pdebug(devug=devug,sep='\n',pre='-','rv$inSurSessID')
    }

    if(is.null(rv$inDistSessID)){
      (inDistSessID <- sessionIDgen())
      rv$inDistSessID <- inDistSessID
    }


    rv$tiforig <- paste0(tempFolder, '/in_dist_', rv$inDistSessID, '.tif')
    file.copy(input$in_dist_tif$datapath, rv$tiforig);
    # try(file.remove(input$in_dist_tif$datapath))

    # pdebug(devug=devug,sep='\n',pre='---H2S\n'," hs2rs_tif[]") # = = = = = = = = = = = = = = = = = = =

    rv$log <- paste0(rv$log, '\nUpdating raster: making pixels squared,-9999 as no data and checking coordinates systems');updateVTEXT(rv$log) # _______

    rv$tifpathdistfix <- paste0(tempFolder, '/in_dist_fixed_', rv$inDistSessID, '.tif')
    newtifPath_dist <- fitRaster2cola(inrasterpath = rv$tiforig, outrasterpath = rv$tifpathdistfix)
    newtifPath_dist <- ifelse(is.na(newtifPath_dist), yes = rv$tifpathpts, no = newtifPath_dist)
    rv$newtifPath_dist <- newtifPath_dist


    if (file.exists(rv$newtifPath_dist)){
      rv$log <- paste0(rv$log, ' --- DONE');updateVTEXT(rv$log) # _______

      output$ll_map_dist <- leaflet::renderLeaflet({
        rv$tifready <- TRUE
        rv$tif <- newtifPath_dist
        params_txt <- updateParamsTEXT(params_txt = params_txt, sr = TRUE)
        #
        suggestedNewName <- suggestName(rv$layersList, type = 'Resistance')

        shinyalert(html = TRUE, type = "success",
                   title = paste0("Surface resistance loaded succesfully<br>",
                                  'Layer name: ', suggestedNewName)
        )

        rv$layersList <- funLayersList(df = rv$layersList, tempFolder,
                                       inout = 'in', type =  'Resistance',
                                       internal = newtifPath_dist,
                                       public = suggestedNewName)

        newOutput <- suggestName(rv$layersList, type = 'Distance')
        updateTextInput( # suggest output
          session, "out_name_dis",
          value = newOutput
          #, server = TRUE
        )

        colaUpdateSelectizeInput(
          ids = c('in_name_sur_edi', 'in_points_ly', 'in_name_sur_dis', 'in_name_sur_cdp',
                  'in_name_sur_crk', 'in_name_sur_lcc'),
          typex = 'Resistance', field = 'public', val = newOutput)


        updateSelectizeInput( # inputsPoints
          session, "in_points_ly",
          choices = unlist(subset(rv$layersList, type %in% c('Suitability', 'Resistance'))[,'public']),
          selected = c(getLast(rv$layersList, 'Resistance', 'public'), getLast(rv$layersList, 'Suitability', 'public'))[1]
          , server = TRUE
        )

        updateColaLayersLists(rv$layersList)

        #
        rv$tif_sp <- newtif <- terra::rast(newtifPath_dist)
        #rv$tif_rng <- rng_newtif <- range(newtif[], na.rm = TRUE)
        rv$tif_rng <- rng_newtif <- getMnMx(rv$tif_sp)[1:2]

        rv$tif_pal <- tifPal <<-leaflet::colorNumeric(palette = "viridis", reverse = TRUE,
                                                      domain = rng_newtif, na.color = "transparent")

        makeLL(lastLL = "Surface resistance" )
        # llmap <<- rv$llmap %>% removeImage('SurfaceResistance') %>% removeControl('legendSurface') %>%
        #  addRasterImage(newtif, colors = tifPal, opacity = .7,
        #         group = "Surface resistance", layerId = 'SurfaceResistance') %>%
        #  addLegend(pal = tifPal, values = newtif[], layerId = "legendSurface",
        #       position = 'topleft',
        #       title= "Resistance"#, opacity = .3
        #       #, labFormat = labelFormat(transform = function(x) sort(x, decreasing = TRUE))
        #  ) %>% leaflet::addLayersControl(
        #   baseGroups = c("OpenStreetMap", "Esri.WorldImagery"),
        #   overlayGroups = c("Habitat suitability", "Surface resistance"),
        #   options = leaflet::layersControlOptions(collapsed = FALSE)
        #  ) %>% clearBounds() %>% leaflet::addProviderTiles( "Esri.WorldImagery", group = "Esri.WorldImagery" )
        #
        #
        # rv$llmap <<- llmap
        # updateLL(llmap)
        # # leafsurface
        # #llmap
        # rv$llmap
      })
    } else {
      shinyalert(title = "Surface resistance wasn't loaded",
                 text = paste0("Your raster must be less than ", COLA_DSS_UPL_MB,'MB\n',
                               'be a valid GeoTiff file, ',
                               'have a projected coordinate system, and\t',
                               'a valid NoData value.'),
                 type = "error")
    }
  })


  ##> vout_dist; ll_map_dist; distance_py; in_distance_3,
  ##> in_distance_shp in_dist_tif, inDistSessID distmap newtifPath_dist newshpPath_dist
  observeEvent(input$in_shp, {
    if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
    pdebug(devug=devug,sep='\n',pre='--','names(input)', 'str(input$in_shp)') # _____________

    # invisible(suppressWarnings(tryCatch(file.remove(c(in_distance_shp,  newin_distance_shp)), error = function(e) NULL)))

    rv$log <- paste0(rv$log, '\nLoading shapefile');updateVTEXT(rv$log) # _______


    ## Create session IF if started from this tab
    if(is.null(rv$inSurSessID)){
      pdebug(devug=devug,sep='\n',pre='--','rv$inSurSessID') # _____________
      (inSurSessID <- sessionIDgen())
      rv$inSurSessID <- inSurSessID
      pdebug(devug=devug,sep='\n',pre='--','rv$inSurSessID') # _____________
    }


    if(is.null(rv$inDistSessID)){
      pdebug(devug=devug,sep='\n',pre='--','rv$inDistSessID') # _____________
      (inDistSessID <<- sessionIDgen()) # rv <- list()
      rv$inDistSessID <- inDistSessID
      pdebug(devug=devug,sep='\n',pre='--','rv$inDistSessID') # _____________
    }

    pdebug(devug=devug,sep='\n',pre='--','is.null(rv$distrast)') # _____________


    if(!(rv$tifready)){
      shinyalert(html = TRUE, type = "warning",
                 title = paste0("Resistance not ready"),
                 text = 'Upload or generate resistance layer before uploading the points'
      )
      rv$log <- paste0(rv$log, '\nSTOP: load a valid surface raster first');updateVTEXT(rv$log) # _______
    } else {

      inFiles <- input$in_shp #
      inFiles$newFile <- paste0(tempFolder, '/', basename(inFiles$name))
      pdebug(devug=devug,sep='\n',pre='--','(inFiles)', 'print(inFiles)') # _____________

      file.copy(inFiles$datapath, inFiles$newFile);
      # try(file.remove(inFiles$datapath))

      inShp <<- loadShp(inFiles, tempFolder, rv$inDistSessID, rastTemp = rv$tif_sp)
      pdebug(devug=devug,sep='\n',pre='--','is.null(rv$newtifPath_dist)', 'rv$newtifPath_dist') # _____________
      rv$ptsready <- TRUE
      rv$pts <- inShp$layer
      rv$shp <- inShp$shp

      rv$log <- paste0(rv$log, '\nShapefile loaded');updateVTEXT(rv$log) # _______

      if (any(class(inShp$shp) %in% 'sf')){


        params_txt <- updateParamsTEXT(params_txt = params_txt, pts = TRUE)

        shp <- st_transform(inShp$shp, crs = sf::st_crs("+proj=longlat +datum=WGS84"))
        shp$sortID <- 1:nrow(shp)
        rv$pts_sp_gcs <- shp

        suggestedNewName <- suggestName(rv$layersList, type = 'Points')
        rv$layersList <- funLayersList(df = rv$layersList, tempFolder,
                                       inout = 'in', type =  'Points',
                                       internal = rv$pts,
                                       public = suggestedNewName)

        makeLL()
        # llmap <<- rv$llmap %>% removeMarker(layerId = 'Points') %>%
        #  addMarkers(data = rv$pts_sp, label = ~ID, group = 'Points')
        # rv$llmap <<- llmap
        # updateLL(llmap)
        # # leafsurface
        # #llmap
        # rv$llmap
      }
    }
  })

  observeEvent(input$dist_py, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
      pdebug(devug=devug,sep='\n', pre ='\nRUN CDMat\n', 'rv$tif','rv$pts','rv$tifready','rv$ptsready') # _____________

      if( ! all(rv$ptsready, rv$tifready)){ # not ready
        pdebug(devug=devug,sep='\n', pre ='\n|||', 'rv$distPy_sessID', 'outcdmat') # _____________

        shinyalert(html = TRUE, type = "warning",
                   title = paste0("Inputs not ready"),
                   text = 'Be sure to upload or generate resistance and points layers first'
        )
      } else{ # Working
        rv$distPy_sessID <- distPy_sessID <- sessionIDgen()

        outcdmat <<- paste0(tempFolder, '/out_cdmatrix_', rv$distPy_sessID, '.csv')
        # outcdmat <- '/data/temp/G2023083001195205file35162c836424/out_cdmatrix_L2023083001200105file3516441548c2.csv'

        pdebug(devug=devug,sep='\n ', pre ='\n', 'rv$distPy_sessID', 'outcdmat') # _____________

        rv$log <- paste0(rv$log, '\nGenerating matrix - ');updateVTEXT(rv$log) # _______
        #Sys.sleep(1)
        shinyalert(html = TRUE, type = "info",
                   title = paste0("Task submitted. Please wait until the red label is updated."))

        tStartMat <- Sys.time()

        pdebug(devug=devug,sep='\n ', pre ='\n', 'rv$pts', 'rv$tif', 'outcdmat') # _____________
        intif4 <<- subset(rv$layersList, public == input$in_name_sur_dis)$internal

        cdmat_file <- cdmat_py(py = py, inshp = rv$pts,
                               intif = intif4,
                               outcsv = outcdmat, maxdist = as.numeric(input$in_dist_3))
        cat("\n --- CDM Matrix out:")
        print(cdmat_file)

        tElapMat <- Sys.time() - tStartMat
        textElapMat <- paste(round(as.numeric(tElapMat), 2), attr(tElapMat, 'units'))


        if(file.exists(outcdmat)){
          if(devug) {cat(' CDMatrix done \n')}
          #outcdmat <- 'C:/cola//colaWHJ2024121817582505//out_cdmatrix_UCJ2024121818093405.csv'

          rv$cdm <- cdmat_file$file
          rv$cdm_sp <- headMat <- data.table::fread(outcdmat, header = F)
          rv$cdm_nvalid <- validCels <- sum(headMat != 0 & headMat != 99887766543211, na.rm = T)/2
          #grepl(pattern = "99887766554433", as.matrix(headMat) )
          #rv$cdm_nvalid <- validCels <- sum(!headMat %in% c(0,99887766543211), na.rm = T)/2

          params_txt <- updateParamsTEXT(params_txt = params_txt, dst = TRUE)

          rv$log <- paste0(rv$log,
                           paste0(' --- DONE\nMatrix generated, dim:',
                                  ncol(headMat), ' cols, ', nrow(headMat), ' rows.',
                                  ' Time elapsed: ', textElapMat));updateVTEXT(rv$log) # _______
          rv$log <- paste0(rv$log,
                           paste0('\n Pairs of points connected: ', validCels,
                                  '\n Check before sunning CDPOP. If number is low, increase the distance'));updateVTEXT(rv$log) # _______

          suggestedName <- suggestName(rv$layersList, type = 'Distance')
          shinyalert(html = TRUE, type = "success",
                     title = paste0("Cost-distance matrix created succesfully<br>",
                                    'File name: ', suggestedName),
                     text = paste0('Pairs of points connected: ', validCels))

          ####


          rv$layersList <- funLayersList(
            df = rv$layersList, tempFolder,
            inout = 'out', type =  'Distance',
            internal = rv$cdm, public = suggestedName)

          updateColaLayersLists(layersList = rv$layersList)
          ####


          output$dist_box1 <- shinydashboard::renderValueBox({
            valueBox("YES", "Matrix: Done",
                     #, icon = icon("thumbs-up", lib = "glyphicon"),
                     color = "green" )
          })
        } else {
          shinyalert(html = TRUE, type = "warning",
                     title = paste0("Cost-distance matrix no generated"),
                     text = ''
          )

        }
      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })


  # > LCC ------------------

  # load resistance
  observeEvent(input$in_lcc_tif, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
      pdebug(devug=devug,
             sep='\n',pre='\n---- LCC - TIF\n',
             'rv$ptsready', 'rv$pts', 'rv$ptsready', 'rv$pts','rv$inLccSessID') # _____________

      # invisible(suppressWarnings(tryCatch(file.remove(c(rv$tifpathdist, rv$newtifPath_dist)), error = function(e) NULL)))

      if(is.null(rv$inLccSessID)){
        (inLccSessID <- sessionIDgen())
        rv$inLccSessID <- inLccSessID
      }

      rv$tiforig <- paste0(tempFolder, '/in_lcc_', rv$inLccSessID, '.tif')
      file.copy(input$in_lcc_tif$datapath, rv$tiforig);

      # try(file.remove(input$in_lcc_tif$datapath))

      rv$log <- paste0(rv$log, '\nUpdating raster: making pixels squared,-9999 as no data and checking coordinates systems');updateVTEXT(rv$log) # _______
      tifFixed <- paste0(tempFolder, '/in_lcc_fixed', rv$inLccSessID, '.tif')
      pdebug(devug=devug,sep='\n',pre='\n','input$in_lcc_tif$datapath', 'rv$tiforig', 'tifFixed') # _____________

      # rv <- list(tempFolder = '/data/temp/VK2024011517312305file1a4cf91dbd4cbd',
      #      tiforig = '/data/tempR/Rtmp4uis8l/ZAG2024051319133705//in_lcc_SQP2024051319134805.tif')
      # tifFixed <- '/data/tempR/Rtmp4uis8l/IQY2024051319031005//in_lcc_PWZ2024051319032405_fixed.tif'

      newtifPath_lcc <<- fitRaster2cola(inrasterpath = rv$tiforig,
                                        outrasterpath = tifFixed)

      rv$tif <- ifelse(is.na(newtifPath_lcc),
                       yes = rv$tiforig,
                       no = newtifPath_lcc)

      #rv$tif <- paste0(tempFolder, '/in_lcc_fixed', rv$inLccSessID, '.tif')
      #rv$tif <- paste0(tempFolder, '/in_lcc_', rv$inLccSessID, '.tif')


      pdebug(devug=devug,sep='\n',pre='\n','newtifPath_lcc', 'rv$tif') # _____________


      if (file.exists( rv$tif)){
        rv$log <- paste0(rv$log, ' --- DONE');updateVTEXT(rv$log) # _______
        rv$tifready <- TRUE

        pdebug(devug=devug,sep='\n',pre='---- LOAD TIF LCC\n','rv$tifready', 'rv$tif', 'rv$inLccSessID') # _____________

        output$ll_map_lcc <- leaflet::renderLeaflet({

          suggestedNewName <- suggestName(rv$layersList, type = 'Resistance')

          shinyalert(html = TRUE, type = "success",
                     title = paste0("Surface resistance loaded succesfully<br>",
                                    'Layer name: ', suggestedNewName)
          )

          rv$layersList <- funLayersList(df = rv$layersList, tempFolder,
                                         inout = 'in', type =  'Resistance',
                                         internal = rv$tif,
                                         public = suggestedNewName)

          updateSelectizeInput( # inputs
            session, "in_name_hs",
            choices = unlist(subset(rv$layersList, type == 'Resistance')[,'public']),
            selected = getLast(rv$layersList, 'Resistance', 'public')
            #, server = TRUE
          )

          newOutput <- suggestName(rv$layersList, type = 'Corridors')
          updateTextInput( # suggest output
            session, "out_name_lcc",
            value = newOutput
            #, server = TRUE
          )

          colaUpdateSelectizeInput(
            ids = c('in_name_sur_edi', 'in_points_ly', 'in_name_sur_dis', 'in_name_sur_cdp',
                    'in_name_sur_crk', 'in_name_sur_lcc'),
            typex = 'Resistance', field = 'public', val = newOutput)


          updateSelectizeInput( # inputsPoints
            session, "in_points_ly",
            choices = unlist(subset(rv$layersList, type %in% c('Suitability', 'Resistance'))[,'public']),
            selected = c(getLast(rv$layersList, 'Resistance', 'public'), getLast(rv$layersList, 'Suitability', 'public'))[1]
            , server = TRUE
          )
          #
          updateColaLayersLists(layersList = rv$layersList)


          rv$tif_sp <- terra::rast(rv$tif)
          params_txt <- updateParamsTEXT(params_txt = params_txt, sr = TRUE)

          #rv$tif_rng <- rng_newtif <- range(rv$tif_sp[], na.rm = TRUE)
          rv$tif_rng <- rng_newtif <- getMnMx(rv$tif_sp)[1:2]
          rv$tif_pal <<- leaflet::colorNumeric(palette = "viridis", reverse = TRUE,
                                               domain = rng_newtif+0.0, na.color = "transparent")

          makeLL(lastLL = "Surface resistance" )
          # llmap <<- rv$llmap %>% removeImage('SurfaceResistance') %>% removeControl('legendSurface') %>%
          #  addRasterImage(rv$tif_sp, colors = rv$tif_pal, opacity = .7,
          #         group = "Surface resistance", layerId = 'SurfaceResistance') %>%
          #  addLegend(pal = rv$tif_pal, values = rv$tif_sp[], layerId = "legendSurface",
          #       position = 'topleft',
          #       title= "Resistance"#, opacity = .3
          #       #, labFormat = labelFormat(transform = function(x) sort(x, decreasing = TRUE))
          #  ) %>% leaflet::addLayersControl(
          #   baseGroups = c("OpenStreetMap", "Esri.WorldImagery"),
          #   overlayGroups = c("Habitat suitability", "Surface resistance"),
          #   options = leaflet::layersControlOptions(collapsed = FALSE)
          #  ) %>% clearBounds() %>% leaflet::addProviderTiles( "Esri.WorldImagery", group = "Esri.WorldImagery" )
          #
          #
          # rv$llmap <<- llmap
          # updateLL(llmap)
          # # leafsurface
          # #llmap
          # rv$llmap
        })
      } else {
        rv$log <- paste0(rv$log, '\n -- Error uploading the "Surface resistance" TIF file')
        shinyalert(title = "Surface resistance wasn't loaded",
                   text = paste0("Your raster must be less than ", COLA_DSS_UPL_MB, 'MB\n',
                                 'be a valid GeoTiff file, ',
                                 'have a projected coordinate system, and\t',
                                 'a valid NoData value.'),
                   type = "error")
      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })


  observeEvent(input$in_lcc_shp, {
    if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
    # invisible(suppressWarnings(tryCatch(file.remove(c(in_lcc_shp, newin_lcc_shp)), error = function(e) NULL)))
    pdebug(devug=devug,sep='\n',pre='\n---- LCC - SHP\n','rv$ptsready', 'rv$pts', 'rv$ptsready', 'rv$pts','rv$inLccSessID') # _____________

    rv$log <- paste0(rv$log, '\nLoading shapefile');updateVTEXT(rv$log) # _______

    ## Create session IF if started from this tab
    if(is.null(rv$inLccSessID)){
      (inLccSessID <<- sessionIDgen())
      rv$inLccSessID <- inLccSessID
    }

    pdebug(devug=devug,sep='\n',pre='--',
           'rv$tifready', 'inLccSessID', 'rv$inLccSessID') # _____________

    if(!(rv$tifready)){
      rv$log <- paste0(rv$log, ' -- STOP: load a valid surface raster first');updateVTEXT(rv$log) # _______
      shinyalert(html = TRUE, type = "warning",
                 title = paste0("Resistance not ready"),
                 text = 'Upload or generate resistance layer before uploading the points'
      )
    } else {

      inFiles <- input$in_lcc_shp #

      inFiles$newFile <- paste0(tempFolder, '/', basename(inFiles$name))
      pdebug(devug=devug,sep='\n',pre='\n--','print(inFiles)', 'inFiles$newFile', 'tempFolder') # _____________

      file.copy(inFiles$datapath, inFiles$newFile);
      # try(file.remove(inFiles$datapath))
      #if(devug){save(inFiles, file = paste0(tempFolder, '/shpfiles.RData'))}

      inShp <<- loadShp(inFiles, tempFolder, rv$inlccSessID, rastTemp = rv$tif_sp)

      if (any(class(inShp$shp) %in% 'sf')){
        # if(class(inShp$shp) == 'SpatialPointsDataFrame'){

        rv$ptsready <- TRUE
        rv$pts <- inShp$layer
        rv$shp <- inShp$shp
        rv$log <- paste0(rv$log, ' -- Shapefile loaded');updateVTEXT(rv$log) # _______
        params_txt <- updateParamsTEXT(params_txt = params_txt, pts = TRUE)

        pdebug(devug=devug,sep='\n',pre='---- LOAD SHP LCC\n','rv$ptsready', 'rv$pts', 'rv$inLccSessID') # _____________


        output$ll_map_lcc <- leaflet::renderLeaflet({

          # shp<-spTransform(inShp$shp, crs = sf::st_crs("+proj=longlat +datum=WGS84"))
          shp <- st_transform(inShp$shp, crs = sf::st_crs("+proj=longlat +datum=WGS84"))
          shp$ID <- 1:nrow( shp )
          rv$pts_sp <- shp


          suggestedNewName <- suggestName(rv$layersList, type = 'Points')
          rv$layersList <- funLayersList(df = rv$layersList, tempFolder,
                                         inout = 'in', type =  'Points',
                                         internal = rv$pts,
                                         public = suggestedNewName)
          makeLL( )

          # llmap <<- rv$llmap %>% clearGroup('Points') %>% #removeMarker(layerId = 'Points') %>%
          #  addMarkers(data = rv$pts_sp, label = ~ID, group = 'Points')
          # rv$llmap <<- llmap
          # updateLL(llmap)
          # # leafsurface
          # #llmap
          # rv$llmap
          #
          # ## try
          # llx <- makeLL()
          # rv$ll

        })
      }
    }
  })

  observeEvent(input$lcc, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
      shinyjs::enable("lcc")
      pdebug(devug=devug,sep='\n',pre='\n---- RUN LCC\n','rv$ptsready', 'rv$pts', 'rv$ptsready', 'rv$pts','rv$inLccSessID') # _____________
      condDist <<- 0
      #pdebug(devug=devug, ... = 'condDist') # _____________
      if(rv$ptsready & rv$tifready){
        condDist <<- 1
      }
      #pdebug(devug=devug, ... = 'condDist') # _____________

      #if(is.null(rv$inLccSessID)){
      (inLccSessID <<- sessionIDgen())
      rv$inLccSessID <- inLccSessID
      #}


      if( condDist == 1){
        #input <- c(in_dist_3 = 25000)
        rv$log <- paste0(rv$log, '\n Generating corridors');updateVTEXT(rv$log) # _______


        cat('\n\n -- Using ', input$in_name_lcc, subset(rv$layersList, public == input$in_name_lcc)$internal, '\n')
        out_lcc <- paste0(tempFolder, '/out_lcc_', inLccSessID, '.tif')
        intif4 <<- subset(rv$layersList, public == input$in_name_sur_lcc)$internal

        shinyalert(html = TRUE, type = "info",
                   title = paste0("Task submitted. Please wait until the map is updated."))

        tStartLcc <- Sys.time()
        #pdebug(devug=devug,sep='\n',pre='\n \t lcc.py\n', 'rv$pts', 'rv$tif', 'out_lcc', 'condDist') # _____________
        out_lcc <- tryCatch(lcc_py(
          py = py, inshp = rv$pts,
          # intif = rv$tif,
          intif = intif4,
          outtif = out_lcc,
          maxdist = as.numeric(input$in_lcc_4),
          smooth = as.numeric(input$in_lcc_5),
          tolerance = as.numeric(input$in_lcc_6)), error = function(e) list(log = e, file = ''))

        cat("\n --- LCC out:\n")
        print(out_lcc)

        # out_lcc <- '/data/temp/QU2024011518271005file1a4cf934de5d47/out_lcc_MQ2024011518271905file1a4cf965d2605a.tif'

        tElapLcc <- Sys.time() - tStartLcc
        textElapLcc <- paste(round(as.numeric(tElapLcc), 2), attr(tElapLcc, 'units'))

        #rv$log <- paste0(rv$log, ' - Time elapsed: ', tElapLcc);updateVTEXT(rv$log) # _______

        # pdebug(devug=devug,sep='\n',pre='\n \t LCC ','rv$out_lcc','file.exists(rv$out_lcc)', 'out_lcc') # _____________

        if(!file.exists(out_lcc$file)){
          rv$log <- paste0(rv$log, ' --- ERROR');updateVTEXT(rv$log) # _______
          shinyalert(html = TRUE, type = "error",
                     title = paste0("Corridors not generated"),
                     text = out_lcc$log
          )
          lastLLx <-  NULL


        } else {
          rv$log <- paste0(rv$log, ' --- DONE: ', textElapLcc);updateVTEXT(rv$log) # _______
          params_txt <- updateParamsTEXT(params_txt = params_txt, lcc = TRUE)

          #### ......
          suggestedName <- suggestName(rv$layersList, type = 'Corridors')
          shinyalert(html = TRUE, type = "success",
                     title = paste0("Corridors created succesfully<br>",
                                    'Layer name: ', suggestedName)
          )

          rv$layersList <- funLayersList(
            df = rv$layersList, tempFolder,
            inout = 'out', type =  'Corridors',
            internal = out_lcc$file, public = suggestedName)

          newOutput <- suggestName(rv$layersList, type = 'Corridors')
          ## Inputs boxes
          colaUpdateSelectizeInput(
            ids = c('in_name_lcc_pri'),
            typex = 'Corridors', field = 'public', val = newOutput)

          updateColaLayersLists(layersList = rv$layersList)


          #### ......

          rv$lcc <- out_lcc$file
          rv$lccready <- TRUE
          rv$lcc_sp <- terra::rast(out_lcc$file)

          #rv$lcc_rng <- rng_newtif <- range(rv$lcc_sp[], na.rm = TRUE)
          rv$lcc_rng <- rng_newtif <- getMnMx(rv$lcc_sp)[1:2]

          rv$lcc_pal <- tifPal <<- leaflet::colorNumeric(
            c("red3", "gold", "navyblue"),
            reverse = TRUE,
            domain = rv$lcc_rng+0.0,
            na.color = "transparent")

          lastLLx = 'Corridors'
        }
      } else {
        shinyalert(html = TRUE, type = "warning",
                   title = paste0("Inputs not ready"),
                   text = 'Be sure to upload or generate resistance and points layers first'
        )
        lastLLx <-  NULL
      }

      output$ll_map_lcc <- leaflet::renderLeaflet({
        makeLL( lastLL =  lastLLx)
      })

      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })

  observeEvent(input$lcc2, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
      pdebug(devug=devug,sep='\n',pre='\n---- RUN LCC\n','rv$ptsready', 'rv$pts', 'rv$ptsready', 'rv$pts','rv$inLccSessID') # _____________
      condDist <<- 0
      #pdebug(devug=devug, ... = 'condDist') # _____________
      if(rv$ptsready & rv$tifready){
        condDist <<- 1
      }
      #pdebug(devug=devug, ... = 'condDist') # _____________

      (inLccSessID <<- sessionIDgen())
      rv$inLccSessID <- inLccSessID


      if( condDist == 1){
        #input <- c(in_dist_3 = 25000)
        rv$log <- paste0(rv$log, '\n Generating corridors');updateVTEXT(rv$log) # _______


        cat('\n\n  -- Using ', input$in_name_lcc, subset(rv$layersList, public == input$in_name_lcc)$internal, '\n')

        out_lcc <- paste0(tempFolder, '/out_lcc_', rv$inLccSessID, '.tif')
        intif4 <<- subset(rv$layersList, public == input$in_name_sur_lcc)$internal

        shinyalert(html = TRUE, type = "info",
                   title = paste0("Task submitted. Please wait until the map is updated."))

        tStartLcc <- Sys.time()
        #pdebug(devug=devug,sep='\n',pre='\n \t lcc.py\n', 'rv$pts', 'rv$tif', 'out_lcc', 'condDist') # _____________
        out_lcc <- tryCatch(lccJoblib_py(
          py = py, tempFolder = tempFolder,
          inshp = rv$pts,
          #intif = rv$tif,
          intif = intif4,
          outtif = out_lcc,
          maxdist = as.numeric(input$in_lcc_4),
          smooth = as.numeric(input$in_lcc_5),
          tolerance = as.numeric(input$in_lcc_6)),
          error = function(e) list(log = e, file = ''))
        cat("\n --- LCC out:\n")
        print(out_lcc)


        tElapLcc <- Sys.time() - tStartLcc
        textElapLcc <- paste(round(as.numeric(tElapLcc), 2), attr(tElapLcc, 'units'))

        rv$log <- paste0(rv$log, ' - Time elapsed: ', tElapLcc);updateVTEXT(rv$log) # _______

        pdebug(devug=devug,sep='\n',pre='\n \t |||| ','rv$out_lcc','file.exists(rv$out_lcc)', 'out_lcc') # _____________

        if(!file.exists(out_lcc$file)){
          rv$log <- paste0(rv$log, ' --- ERROR');updateVTEXT(rv$log) # _______
          shinyalert(html = TRUE, type = "warning",
                     title = paste0("Corridors not generated"),
                     text = out_lcc$log
          )
          if (any(grep('negative dimensions are not allowed', log))){
            cat('\n\n  -- ERROR: Not enough RAM. Use the heavy/joblib approach \n\n')
            shinyalert(html = TRUE, type = "error",
                       title = paste0("RAM not enough"),
                       text = 'Your system tun out of RAM. Consider using the "Heavy" button')
          }
          lastLLx <- NULL
        } else {
          rv$log <- paste0(rv$log, ' --- DONE: ', textElapLcc);updateVTEXT(rv$log) # _______

          rv$lcc <- out_lcc$file
          rv$lccready <- TRUE
          rv$lcc_sp <- terra::rast(out_lcc$file)
          params_txt <- updateParamsTEXT(params_txt = params_txt, lcc = TRUE)

          #### ......
          suggestedName <- suggestName(rv$layersList, type = 'Corridors')
          shinyalert(html = TRUE, type = "success",
                     title = paste0("Corridors created succesfully<br>",
                                    'Layer name: ', suggestedName)
          )

          rv$layersList <- funLayersList(
            df = rv$layersList, tempFolder,
            inout = 'out', type =  'Corridors',
            internal = out_lcc$file, public = suggestedName)

          newOutput <- suggestName(rv$layersList, type = 'Corridors')
          ## Inputs boxes
          colaUpdateSelectizeInput(
            ids = c('in_name_lcc_pri'),
            typex = 'Corridors', field = 'public', val = newOutput)

          updateColaLayersLists(layersList = rv$layersList)


          #### ......


          #rv$lcc_rng <- rng_newtif <- range(out_lcc[], na.rm = TRUE)
          #rv$lcc_rng <- rng_newtif <- range(minmax(rv$lcc_sp)[1:2], na.rm = TRUE)
          rv$lcc_rng <- rng_newtif <- getMnMx(rv$lcc)


          rv$lcc_pal <- tifPal <<- leaflet::colorNumeric(c("red3", "gold", "navyblue"),
                                                         reverse = TRUE,
                                                         domain = rng_newtif+0.0,
                                                         na.color = "transparent")
          lastLL <- 'Corridors'
        }
      } else {
        lastLLx <- NULL
        shinyalert(html = TRUE, type = "warning",
                   title = paste0("Inputs not ready"),
                   text = 'Be sure to upload or generate resistance and points layers first'
        )

        output$ll_map_lcc <- leaflet::renderLeaflet({
          makeLL( lastLL = lastLLx)
        })
      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })


  # > CRK ------------------

  observeEvent(input$in_crk_tif, {
    #invisible(suppressWarnings(tryCatch(file.remove(c(rv$tifpathcrk, rv$newtifPath_crk)), error = function(e) NULL)))
    if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
    pdebug(devug=devug,sep='\n',pre='---\nloadTIFCRK\n','rv$inSurSessID', 'rv$incrkSessID')
    if(is.null(rv$inSurSessID)){
      (inSurSessID <- sessionIDgen())
      rv$inSurSessID <- inSurSessID
    }

    (incrkSessID <- sessionIDgen()) # rv <- list()
    #(incrkSessID <<- sessionIDgen()) # rv <- list()
    if(is.null(rv$incrkSessID)){
      rv$incrkSessID <- incrkSessID
    }
    pdebug(devug=devug,sep='\n',pre='','rv$inSurSessID', 'rv$incrkSessID')


    rv$tiforig <- paste0(tempFolder, '/in_crk_', rv$incrkSessID, '.tif')
    file.copy(input$in_crk_tif$datapath,rv$tiforig);
    # try(file.remove(input$in_crk_tif$datapath))

    rv$log <- paste0(rv$log, '\nUpdating raster: making pixels squared,-9999 as no data and checking coordinates systems');updateVTEXT(rv$log) # _______

    rv$tifpathcrkfix <- paste0(tempFolder, '/in_crk_fixed_', rv$incrkSessID, '.tif')
    newtifPath_crk <- fitRaster2cola(inrasterpath = rv$tiforig, outrasterpath = rv$tifpathcrkfix)
    newtifPath_crk <- ifelse(is.na(newtifPath_crk), yes = rv$tifpathpts, no = newtifPath_crk)
    rv$newtifPath_crk <- newtifPath_crk


    if (file.exists(rv$newtifPath_crk)){
      rv$log <- paste0(rv$log, ' --- DONE');updateVTEXT(rv$log) # _______
      rv$tifready <- TRUE
      rv$tif <- newtifPath_crk
      params_txt <- updateParamsTEXT(params_txt = params_txt, sr = TRUE)

      output$ll_map_crk <- leaflet::renderLeaflet({


        suggestedNewName <- suggestName(rv$layersList, type = 'Resistance')

        shinyalert(html = TRUE, type = "success",
                   title = paste0("Surface resistance loaded succesfully<br>",
                                  'Layer name: ', suggestedNewName)
        )

        rv$layersList <- funLayersList(df = rv$layersList, tempFolder,
                                       inout = 'in', type =  'Resistance',
                                       internal = newtifPath_crk,
                                       public = suggestedNewName)

        colaUpdateSelectizeInput(
          ids = c('in_name_sur_edi', 'in_points_ly', 'in_name_sur_dis', 'in_name_sur_cdp',
                  'in_name_sur_crk', 'in_name_sur_lcc'),
          typex = 'Resistance', field = 'public', val = suggestedNewName)

        newOutput <- suggestName(rv$layersList, type = 'Kernels')
        updateTextInput( # suggest output
          session, "out_name_crk",
          value = newOutput
          #, server = TRUE
        )

        updateSelectizeInput( # inputsPoints
          session, "in_points_ly",
          choices = unlist(subset(rv$layersList, type %in% c('Suitability', 'Resistance'))[,'public']),
          selected = c(getLast(rv$layersList, 'Resistance', 'public'), getLast(rv$layersList, 'Suitability', 'public'))[1]
          , server = TRUE
        )


        rv$tif_sp <- newtif <- terra::rast(newtifPath_crk)
        #rv$tif_rng <- rng_newtif <- range(newtif[], na.rm = TRUE)
        rv$lcc_rng <- rng_newtif <- getMnMx(rv$tif_sp)

        rv$tif_pal <- tifPal <<- leaflet::colorNumeric(palette = "viridis", reverse = TRUE,
                                                       domain = rng_newtif, na.color = "transparent")

        makeLL(lastLL = "Surface resistance" )

      })
    } else {
      rv$log <- paste0(rv$log, '\n -- Error uploading the "Habitat suitability" TIF file')
      shinyalert(title = "Surface resistance wasn't loaded",
                 text = paste0("Your raster must be less than ", COLA_DSS_UPL_MB,'MB\n',
                               'be a valid GeoTiff file, ',
                               'have a projected coordinate system, and\t',
                               'a valid NoData value.'),
                 type = "error")

    }
  })


  ##> vout_crk; ll_map_crk; crkance_py; in_crkance_3,
  ##> in_crkance_shp in_crk_tif, incrkSessID crkmap newtifPath_crk newshpPath_crk
  observeEvent(input$in_crk_shp, {
    if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
    #pdebug(devug=devug,sep='\n',pre='--','names(input)', 'str(input$in_crk_shp)') # _____________

    invisible(suppressWarnings(tryCatch(file.remove(c(in_crk_shp, newin_crk_shp)), error = function(e) NULL)))

    rv$log <- paste0(rv$log, '\nLoading shapefile');updateVTEXT(rv$log) # _______

    pdebug(devug=devug,sep='\n',pre='---\nloadSHPCRK\n','rv$inSurSessID', 'rv$incrkSessID')

    ## Create session IF if started from this tab
    if(is.null(rv$inSurSessID)){
      (inSurSessID <- sessionIDgen())
      rv$inSurSessID <- inSurSessID
    }


    if(is.null(rv$incrkSessID)){
      (incrkSessID <<- sessionIDgen()) # rv <- list()
      rv$incrkSessID <- incrkSessID
    }
    pdebug(devug=devug,sep='\n',pre='\n','rv$inSurSessID', 'rv$incrkSessID', 'incrkSessID')



    if(!(rv$tifready)){
      rv$log <- paste0(rv$log, '\nSTOP: load a valid surface raster first');updateVTEXT(rv$log) # _______
      shinyalert(html = TRUE, type = "warning",
                 title = paste0("Resistance not ready"),
                 text = 'Upload or generate resistance layer before uploading the points'
      )
    } else {

      inFiles <- input$in_crk_shp #
      inFiles$newFile <- paste0(tempFolder, '/', basename(inFiles$name))
      pdebug(devug=devug,sep='\n',pre='--','(inFiles)', 'print(inFiles)') # _____________

      file.copy(inFiles$datapath, inFiles$newFile);
      # try(file.remove(inFiles$datapath))

      inShp <<- loadShp(inFiles, tempFolder, rv$incrkSessID, rastTemp = rv$tif_sp)
      pdebug(devug=devug,sep='\n',pre='--','is.null(rv$newtifPath_crk)', 'rv$newtifPath_crk') # _____________
      rv$ptsready <- TRUE
      rv$pts <- inShp$layer
      rv$shp <- inShp$shp

      rv$log <- paste0(rv$log, '\nShapefile loaded');updateVTEXT(rv$log) # _______

      #crksurface0 <<- crksurface ## Create bkp if new load shp

      if (any(class(inShp$shp) %in% c('sf', 'SpatialPointsDataFrame'))){

        params_txt <- updateParamsTEXT(params_txt = params_txt, pts = TRUE)

        output$ll_map_crk <- leaflet::renderLeaflet({
          shp <- st_transform(inShp$shp, crs = sf::st_crs("+proj=longlat +datum=WGS84"))
          shp$ID <- 1:nrow( shp )
          rv$pts_sp <- shp

          suggestedNewName <- suggestName(rv$layersList, type = 'Points')
          rv$layersList <- funLayersList(df = rv$layersList, tempFolder,
                                         inout = 'in', type =  'Points',
                                         internal = rv$pts,
                                         public = suggestedNewName)

          makeLL()

          # llmap <<- rv$llmap %>% clearGroup('Points') %>%
          #  addMarkers(data = rv$pts_sp, label = ~ID, group = 'Points')
          # rv$llmap <<- llmap
          # updateLL(llmap)
          # # leafsurface
          # #llmap
          # rv$llmap
        })
      } else {
        shinyalert(html = TRUE, type = "warning",
                   title = paste0("Error loading the points layer"),
                   text = 'Be sure to upload all the files, with a valid projection'
        )
      }
    }
  })

  ## Run crk
  isolate(observeEvent(input$crk, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      pdebug(devug=devug,' rv$distshp','rv$distshp', 'rv$distrast', 'inShp$files') # _____________
      condDist <- 0
      if(rv$ptsready & rv$tifready){
        condDist <- 1
      }

      #if(is.null(rv$incrkSessID)){
      (incrkSessID <<- sessionIDgen()) # rv <- list()
      rv$incrkSessID <- incrkSessID
      #}

      if( condDist == 1){
        #input <- c(in_dist_3 = 25000)
        rv$log <- paste0(rv$log, '\n Generating kernels');updateVTEXT(rv$log) # _______
        out_crk <- paste0(tempFolder, '/out_crk_', incrkSessID, '.tif')


        intif4py <<- subset(rv$layersList, public == input$in_name_sur_crk)$internal
        cat('\n\n  -- Using ', input$in_name_sur_crk, intif4py, ' Out: ',out_crk ,'\n')

        shinyalert(html = TRUE, type = "info",
                   title = paste0("Task submitted. Please wait until the map is updated."))

        tStartCrk <- Sys.time()
        out_crk <<- tryCatch(
          crk_py(py = py, inshp = rv$pts,
                 #intif = rv$tif,
                 intif = intif4py,
                 outtif = out_crk,
                 maxdist = as.numeric(input$in_crk_4),
                 transf = (input$in_crk_t),
                 shape = (input$in_crk_5),
                 volume = as.numeric(input$in_crk_6),
                 half = if (nzchar(trimws(input$in_crk_h))) as.numeric(input$in_crk_h) else NULL),
          error = function(e) {print('Error'); print(e);
            list(log = e$message, file = '')})
        #out_crk_no_data <- gdal_nodata

        cat("\n --- CRK out:\n")
        print(out_crk)

        tElapCrk <- Sys.time() - tStartCrk
        textElapCrk <- paste(round(as.numeric(tElapCrk), 2), attr(tElapCrk, 'units'))

        if(length(out_crk) == 1){
          print('  Fixing single slot CRK answer')
          out_crk <- list(file = out_crk[1], log = 'No log found')
          print(out_crk)
        }

        rv$crk <- out_crk$file

        ## Error
        if(!file.exists(out_crk$file)){
          rv$log <- paste0(rv$log, ' --- ERROR');updateVTEXT(rv$log) # _______
          shinyalert(html = TRUE, type = "warning",
                     title = paste0("Kernels no generated"),
                     text = out_crk$log)

          if (any(grep('negative dimensions are not allowed', log))){
            cat('\n\n  -- ERROR: Not enough RAM. Use the heavy/joblib approach \n\n')

            shinyalert(html = TRUE, type = "error",
                       title = paste0("RAM not enough"),
                       text = 'Your system tun out of RAM. Consider using the "Heavy" button')
          }

          lastLLx <- NULL

          ## Generated
        } else {
          rv$log <- paste0(rv$log, ' --- DONE: ', textElapCrk);updateVTEXT(rv$log) # _______

          # rv$lcc <- out_lcc
          # rv$lcc_sp <- out_lcc <- terra::rast(out_lcc)
          # out_crk <- '/data/temp//Z2023090113392605file84467aef57c/out_crk_W2023090113393905file8444afbe785.tif'
          params_txt <- updateParamsTEXT(params_txt = params_txt, crk = TRUE)
          #C:/temp/cola//colaOTN2024111902171305//out_crk_MOK2024111902192505.tif
          # out_crk <- list(file = 'C:/temp/cola//colaOTN2024111902171305//out_crk_MOK2024111902192505.tif')

          crk_quan <<- read.csv(gsub('.tif', '_quantiles.csv', out_crk$file))
          # crk_quan <- read.csv('C:/cola/colaTSI2024121615205905/out_crk_ACN2024121615251205_quantiles.csv')
          crk_quan$q <- as.numeric(substr(x = crk_quan$q, 0, 4))
          rv$crk_quan <- crk_quan

          rv$crkready <- TRUE
          rv$crk <- out_crk$file
          rv$crk_sp <- terra::rast(out_crk$file);
          #rv$crk_rng <- rng_newtif <- range(rv$crk_sp[], na.rm = TRUE)
          rv$crk_rng <- rng_newtif <- getMnMx(rv$crk_sp)


          #### ......
          suggestedName <- suggestName(rv$layersList, type = 'Kernels')
          shinyalert(html = TRUE, type = "success",
                     title = paste0("Resistant kernels created succesfully<br>",
                                    'Layer name: ', suggestedName)
          )

          rv$layersList <- funLayersList(
            df = rv$layersList, tempFolder,
            inout = 'out', type =  'Kernels',
            internal = rv$crk, public = suggestedName)


          ## Inputs boxes
          colaUpdateSelectizeInput(
            ids = c('in_name_crk_pri'),
            typex = 'Kernels', field = 'public', val = suggestedName)

          updateColaLayersLists(layersList = rv$layersList)
          #### ......

          # newtif[newtif[] == 0] <-

          # newtif <- (newtif- min(rng_newtif))/(max(rng_newtif)- min(rng_newtif))
          # # plot(newtif)

          #rv$crk_pal <- tifPal <<- leaflet::colorNumeric(palette = "plasma", reverse = TRUE,
          #                                               domain = rng_newtif+0.01, na.color = "transparent")

          # "viridis", "magma", "inferno", or "plasma".
          ## Update all visor

          # makeLL(lastLL = 'Kernels')

          # llmap <<- rv$llmap %>% removeImage('Kernel') %>% removeControl('legendKernel') %>%
          #  addRasterImage(out_crk, colors = tifPal, opacity = .7,
          #         group = "Surface resistance", layerId = 'Kernel') %>%
          #  addLegend(pal = tifPal, values = out_crk[], layerId = "legendKernel",
          #       position = 'topleft',
          #       title= "Dispersal Kernel"#, opacity = .3
          #       #, labFormat = labelFormat(transform = function(x) sort(x, decreasing = TRUE))
          #  ) %>% leaflet::addLayersControl(
          #   overlayGroups = c('Points', "Habitat suitability", "Surface resistance", 'Corridor'),
          #   options = leaflet::layersControlOptions(collapsed = FALSE)
          #  ) %>% clearBounds() %>% leaflet::addProviderTiles( "Esri.WorldImagery", group = "Esri.WorldImagery" )
          #
          # rv$llmap <<- llmap
          # updateLL(llmap)
          # rv$llmap
          #
          # # ## try
          # llx <- makeLL()
          # rv$ll
          lastLLx <- 'Kernels'
        }

        isolate( # small crk
          output$ll_map_pri_prev <- leaflet::renderLeaflet({

            if((rv$crkready)){
              ## Refresh prio tab
              rv$crk2s <- resampIfNeeded(rv$crk)
              rv$crk2s_sp <- terra::rast(rv$crk2s)
              # cat('adding CRK for prio:', rv$crk2s, '\n')

              bounds <- rv$crk2s_sp %>% st_bbox() %>% as.character() %>% as.numeric()

              rv$crk_pal2 <- leaflet::colorNumeric(
                palette = "plasma", reverse = TRUE,
                domain = rv$crk_rng + 0.01 , na.color = "transparent")

              if(is.null(rv$crk_quan) | !exists('crk_quan')){
                cat(' Calculating quantiles - create Crk')

                # rv <- list(crk2s_sp = terra::rast('C:/temp/cola/colaNAZ2024111901553805/in__out_crk_fixedJVH2024111901563605.tif'))

                qq0 <- global(rv$crk2s_sp, fun=quantile, probs = seq(0.01, 1, 0.01))
                brks <<- as.numeric(gsub('X|\\.', '', names(qq0)))/100
                rv$crk_quan <<- data.frame(q = brks, value = as.numeric(unlist(qq0)))


                # rv$crk_quan <- rv$crk_quan0[rv$crk_quan0[,1] != 0, ]
                #stp <<- diff(range(brks)) / 10 # length(brks)

                # crk_quan <<- rev(rv$crk_quan)
                #names(rv$crk_quan) <<- seq(0.1, 1, 0.1)
                # updateSliderInput(inputId = 'pri_slider', value = median(brks),
                #          min = min(brks),max = max(brks), step = stp)
              }


              # leafletProxy("ll_map_pri_prev") %>%
              llcrk2 <- leaflet::leaflet() %>% addTiles() %>%
                addRasterImage(x = rv$crk2s_sp, layerId = 'kernel', group = 'kernel',
                               colors = rv$crk_pal2, opacity = .7)

              #llcrk2 %>% clearImages()
            }
          })
        ) # small crk

        output$ll_map_crk <- leaflet::renderLeaflet({
          makeLL(lastLL = lastLLx)
        })

      } else {
        shinyalert(html = TRUE, type = "warning",
                   title = paste0("Inputs not ready"),
                   text = 'Be sure to upload or generate resistance and points layers first'
        )
        lastLLx <- NULL

      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose

  }))


  isolate(observeEvent(input$crk2, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      pdebug(devug=devug,' rv$distshp','rv$distshp', 'rv$distrast', 'inShp$files') # _____________
      condDist <- 0
      if(rv$ptsready & rv$tifready){
        condDist <- 1
      }

      #if(is.null(rv$incrkSessID)){
      (incrkSessID <<- sessionIDgen()) # rv <- list()
      rv$incrkSessID <- incrkSessID
      #}

      if( condDist == 1){
        #input <- c(in_dist_3 = 25000)
        rv$log <- paste0(rv$log, '\n Generating kernels');updateVTEXT(rv$log) # _______
        out_crk <- paste0(tempFolder, '/out_crk_', incrkSessID, '.tif')

        intif4py <<- subset(rv$layersList, public == input$in_name_sur_crk)$internal
        cat('\n\n  -- Using ', input$in_name_sur_crk, intif4py, '\n')

        shinyalert(html = TRUE, type = "info",
                   title = paste0("Task submitted. Please wait until the map is updated."))

        tStartCrk <- Sys.time()
        out_crk <<- tryCatch(crkJoblib_py(
          py = py, inshp = rv$pts,
          # intif = rv$tif,
          intif = intif4py,
          outtif = out_crk,
          maxdist = as.numeric(input$in_crk_4),
          transf = (input$in_crk_t),
          shape = (input$in_crk_5),
          volume = as.numeric(input$in_crk_6)),
          error = function(e) {
            print('Error'); print(e);
            list(log = e$message, file = '')})
        #out_crk_no_data <- gdal_nodata

        cat("\n --- CRK out:\n")
        print(out_crk)

        tElapCrk <- Sys.time() - tStartCrk
        textElapCrk <- paste(round(as.numeric(tElapCrk), 2), attr(tElapCrk, 'units'))

        if(length(out_crk) == 1){
          print('  Fixing single slot CRK answer')
          out_crk <- list(file = out_crk[1], log = 'No log found')
          print(out_crk)
        }

        rv$crk <- out_crk$file

        if(!file.exists(out_crk$file)){
          rv$log <- paste0(rv$log, ' --- ERROR');updateVTEXT(rv$log) # _______
          shinyalert(html = TRUE, type = "warning",
                     title = paste0("Kernels no generated"),
                     text = paste0(out_crk$log, collapse = ' '))
          rv$llmap

        } else {
          rv$log <- paste0(rv$log, ' --- DONE: ', textElapCrk);updateVTEXT(rv$log) # _______

          #### ......
          suggestedName <- suggestName(rv$layersList, type = 'Kernels')
          shinyalert(html = TRUE, type = "success",
                     title = paste0("Resistant kernels created succesfully<br>",
                                    'Layer name: ', suggestedName)
          )

          rv$layersList <- funLayersList(
            df = rv$layersList, tempFolder,
            inout = 'out', type =  'Kernels',
            internal = rv$crk, public = suggestedName)

          ## Inputs boxes
          colaUpdateSelectizeInput(
            ids = c('in_name_crk_pri'),
            typex = 'Kernels', field = 'public', val = suggestedName)

          updateColaLayersLists(layersList = rv$layersList)
          #### ......
          # rv$lcc <- out_lcc
          # rv$lcc_sp <- out_lcc <- terra::rast(out_lcc)
          # out_crk <- '/data/temp//Z2023090113392605file84467aef57c/out_crk_W2023090113393905file8444afbe785.tif'
          params_txt <- updateParamsTEXT(params_txt = params_txt, crk = TRUE)
          #C:/temp/cola//colaOTN2024111902171305//out_crk_MOK2024111902192505.tif
          # out_crk <- list(file = 'C:/temp/cola//colaOTN2024111902171305//out_crk_MOK2024111902192505.tif')

          if ( file.exists( gsub('.tif', '_quantiles.csv', out_crk$file) )){
            crk_quan <<- read.csv(gsub('.tif', '_quantiles.csv', out_crk$file))
            # crk_quan <- read.csv('C:/cola/colaTSI2024121615205905/out_crk_ACN2024121615251205_quantiles.csv')
            crk_quan$q <- as.numeric(substr(x = crk_quan$q, 0, 4))
            rv$crk_quan <- crk_quan

            rv$crkready <- TRUE
            rv$crk <- out_crk$file
            rv$crk_sp <- terra::rast(out_crk$file);
            #rv$crk_rng <- rng_newtif <- range(rv$crk_sp[], na.rm = TRUE)
            rv$crk_rng <- rng_newtif <- getMnMx(rv$crk_sp)
          }

          # newtif[newtif[] == 0] <-

          # newtif <- (newtif- min(rng_newtif))/(max(rng_newtif)- min(rng_newtif))
          # # plot(newtif)

          #rv$crk_pal <- tifPal <<- leaflet::colorNumeric(palette = "plasma", reverse = TRUE,
          #                                               domain = rng_newtif+0.01, na.color = "transparent")

          # "viridis", "magma", "inferno", or "plasma".
          ## Update all visor

          #makeLL(lastLL = 'Kernels')
          lastLLx <- 'Kernels'

          # llmap <<- rv$llmap %>% removeImage('Kernel') %>% removeControl('legendKernel') %>%
          #  addRasterImage(out_crk, colors = tifPal, opacity = .7,
          #         group = "Surface resistance", layerId = 'Kernel') %>%
          #  addLegend(pal = tifPal, values = out_crk[], layerId = "legendKernel",
          #       position = 'topleft',
          #       title= "Dispersal Kernel"#, opacity = .3
          #       #, labFormat = labelFormat(transform = function(x) sort(x, decreasing = TRUE))
          #  ) %>% leaflet::addLayersControl(
          #   overlayGroups = c('Points', "Habitat suitability", "Surface resistance", 'Corridor'),
          #   options = leaflet::layersControlOptions(collapsed = FALSE)
          #  ) %>% clearBounds() %>% leaflet::addProviderTiles( "Esri.WorldImagery", group = "Esri.WorldImagery" )
          #
          # rv$llmap <<- llmap
          # updateLL(llmap)
          # rv$llmap
          #
          # # ## try
          # llx <- makeLL()
          # rv$ll
        }

        isolate(
          output$ll_map_pri_prev <- leaflet::renderLeaflet({

            if((rv$crkready)){
              ## Refresh prio tab
              rv$crk2s <- resampIfNeeded(rv$crk)
              rv$crk2s_sp <- terra::rast(rv$crk2s)
              # cat('adding CRK for prio:', rv$crk2s, '\n')

              bounds <- rv$crk2s_sp %>% st_bbox() %>% as.character() %>% as.numeric()

              rv$crk_pal2 <- leaflet::colorNumeric(
                palette = "plasma", reverse = TRUE,
                domain = rv$crk_rng + 0.01 , na.color = "transparent")

              if(is.null(rv$crk_quan) | !exists('crk_quan')){
                cat(' Calculating quantiles - Creating Crk Heavy')

                # rv <- list(crk2s_sp = terra::rast('C:/temp/cola/colaNAZ2024111901553805/in__out_crk_fixedJVH2024111901563605.tif'))

                qq0 <- global(rv$crk2s_sp, fun=quantile, probs = seq(0.01, 1, 0.01))
                brks <<- as.numeric(gsub('X|\\.', '', names(qq0)))/100
                rv$crk_quan <<- data.frame(q = brks, value = as.numeric(unlist(qq0)))

                write.csv( rv$crk_quan, gsub('.tif', '_quantiles.csv', rv$crk))

                # rv$crk_quan <- rv$crk_quan0[rv$crk_quan0[,1] != 0, ]
                #stp <<- diff(range(brks)) / 10 # length(brks)

                # crk_quan <<- rev(rv$crk_quan)
                #names(rv$crk_quan) <<- seq(0.1, 1, 0.1)
                # updateSliderInput(inputId = 'pri_slider', value = median(brks),
                #          min = min(brks),max = max(brks), step = stp)
              }


              # leafletProxy("ll_map_pri_prev") %>%
              llcrk2 <- leaflet::leaflet() %>% addTiles() %>%
                addRasterImage(x = rv$crk2s_sp, layerId = 'kernel', group = 'kernel',
                               colors = rv$crk_pal2, opacity = .7)

              #llcrk2 %>% clearImages()
            }
          })
        )

        output$ll_map_crk <- leaflet::renderLeaflet({
          makeLL( lastLL = lastLLx)

        })

      } else {
        shinyalert(html = TRUE, type = "warning",
                   title = paste0("Inputs not ready"),
                   text = 'Be sure to upload or generate resistance and points layers first'
        )
        lastLLx <- NULL

      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  }))

  # > PRIORI ------------------

  ## Upload resistance
  observeEvent(input$in_pri_tif, {
    if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
    pdebug(devug=devug,
           sep='\n',pre='\n---- LCC - TIF\n',
           'rv$ptsready', 'rv$pts', 'rv$ptsready', 'rv$pts','rv$inLccSessID') # _____________

    # invisible(suppressWarnings(tryCatch(file.remove(c(rv$tifpathdist, rv$newtifPath_dist)), error = function(e) NULL)))

    if(is.null(rv$inLccSessID)){
      (inLccSessID <- sessionIDgen())
      rv$inLccSessID <- inLccSessID
    }

    rv$tiforig <- paste0(tempFolder, '/in_sr_', rv$inLccSessID, '.tif')
    file.copy(input$in_pri_tif$datapath, rv$tiforig);

    # try(file.remove(input$in_lcc_tif$datapath))

    rv$log <- paste0(rv$log, '\nUpdating raster: making pixels squared,-9999 as no data and checking coordinates systems');updateVTEXT(rv$log) # _______
    tifFixed <- paste0(tempFolder, '/in_sr_fixed', rv$inLccSessID, '.tif')
    pdebug(devug=devug,sep='\n',pre='\n','input$in_lcc_tif$datapath', 'rv$tiforig', 'tifFixed') # _____________

    # rv <- list(tempFolder = '/data/temp/VK2024011517312305file1a4cf91dbd4cbd',
    #      tiforig = '/data/tempR/Rtmp4uis8l/ZAG2024051319133705//in_lcc_SQP2024051319134805.tif')
    # tifFixed <- '/data/tempR/Rtmp4uis8l/IQY2024051319031005//in_lcc_PWZ2024051319032405_fixed.tif'

    newtifPath_lcc <<- fitRaster2cola(inrasterpath = rv$tiforig,
                                      outrasterpath = tifFixed)

    rv$tif <- ifelse(is.na(newtifPath_lcc),
                     yes = rv$tiforig,
                     no = newtifPath_lcc)

    #rv$tif <- paste0(tempFolder, '/in_lcc_fixed', rv$inLccSessID, '.tif')
    #rv$tif <- paste0(tempFolder, '/in_lcc_', rv$inLccSessID, '.tif')

    pdebug(devug=devug,sep='\n',pre='\n','newtifPath', 'rv$tif') # _____________



    if (file.exists( rv$tif)){
      rv$log <- paste0(rv$log, ' --- DONE');updateVTEXT(rv$log) # _______
      rv$tifready <- TRUE

      pdebug(devug=devug,sep='\n',pre='---- LOAD TIF \n','rv$tifready', 'rv$tif', 'rv$inLccSessID') # _____________

      output$ll_map_pri <- leaflet::renderLeaflet({

        rv$tif_sp <- terra::rast(rv$tif)
        params_txt <- updateParamsTEXT(params_txt = params_txt, sr = TRUE)


        suggestedNewName <- suggestName(rv$layersList, type = 'Resistance')

        shinyalert(html = TRUE, type = "success",
                   title = paste0("Surface resistance loaded succesfully<br>",
                                  'Layer name: ', suggestedNewName)
        )

        rv$layersList <- funLayersList(df = rv$layersList, tempFolder,
                                       inout = 'in', type =  'Resistance',
                                       internal = rv$tif,
                                       public = suggestedNewName)

        updateSelectizeInput( # inputs
          session, "in_name_hs",
          choices = unlist(subset(rv$layersList, type == 'Resistance')[,'public']),
          selected = getLast(rv$layersList, 'Resistance', 'public')
          #, server = TRUE
        )
        # newOutput <- suggestName(rv$layersList, type = 'Corridors')
        # updateTextInput( # suggest output
        #   session, "out_name_lcc",
        #   value = newOutput
        #   #, server = TRUE
        # )

        colaUpdateSelectizeInput(
          ids = c('in_name_sur_edi', 'in_points_ly', 'in_name_sur_dis', 'in_name_sur_cdp',
                  'in_name_sur_crk', 'in_name_sur_lcc'),
          typex = 'Resistance', field = 'public', val = suggestedNewName)


        updateSelectizeInput( # inputsPoints
          session, "in_points_ly",
          choices = unlist(subset(rv$layersList, type %in% c('Suitability', 'Resistance'))[,'public']),
          selected = c(getLast(rv$layersList, 'Resistance', 'public'), getLast(rv$layersList, 'Suitability', 'public'))[1]
          , server = TRUE
        )
        #
        updateColaLayersLists(layersList = rv$layersList)


        rv$tif_sp <- terra::rast(rv$tif)
        params_txt <- updateParamsTEXT(params_txt = params_txt, sr = TRUE)

        #rv$tif_rng <- rng_newtif <- range(rv$tif_sp[], na.rm = TRUE)
        rv$tif_rng <- rng_newtif <- getMnMx(rv$tif_sp)[1:2]
        rv$tif_pal <<- leaflet::colorNumeric(palette = "viridis", reverse = TRUE,
                                             domain = rng_newtif+0.0, na.color = "transparent")

        makeLL(lastLL = "Surface resistance" )
      })
    } else {
      shinyalert(title = "Surface resistance wasn't loaded",
                 text = paste0("Your raster must be less than ", COLA_DSS_UPL_MB,'MB\n',
                               'be a valid GeoTiff file, ',
                               'have a projected coordinate system, and\t',
                               'a valid NoData value.'),
                 type = "error")
    }
  })


  # Slider CRK
  observeEvent(input$pri_slider, {
    if(rv$crkready){

      # rv <- list(crk = '/data/tempR//colaVMQ2024081501510005//out_crk_PPH2024081501513905.tif')
      # rv$crk_sp <- terra::rast(rv$crk);
      # input <- list(pri_slider = 0.2)
      # rv$crk_rng <- getMnMx(rv$crk_sp)
      # print(rv$crk_rng)
      # rv$crk2s <- resampIfNeeded(rv$crk)
      # rv$crk2s_sp <- terra::rast(rv$crk2s)
      # rv$crk2s_sp
      # bounds <- rv$crk2s_sp %>% st_bbox() %>% as.character()

      pri_slider <<- input$pri_slider

      if(!is.null(rv$crk_quan) | exists('crk_quan')){

        # if(is.null(rv$crk_quan) | !exists('crk_quan')){
        #  rv$crk_quan0 <-
        #    t(global(rv$crk2s_sp, fun=quantile,
        #       probs = seq(0.1, 1, 0.01))
        #        )
        #  rv$crk_quan <- rv$crk_quan0[rv$crk_quan0[,1] != 0, ]
        #  brks <<- as.numeric(gsub('X|\\.', '', names(rv$crk_quan)))/100
        #  stp <<- diff(range(brks)) / 10 # length(brks)
        #
        #  crk_quan <<- rev(rv$crk_quan)
        #  #names(rv$crk_quan) <<- seq(0.1, 1, 0.1)
        #  updateSliderInput(inputId = 'pri_slider', value = median(brks),
        #           min = min(brks),max = max(brks), step = stp)
        # }

        observe({
          pri_slider <<- input$pri_slider
        })

        # print(' --crk_quan')
        # print(crk_quan)
        # print(' --brks')
        # print(as.character(brks))

        # print(' --pri_slider:')
        # print(as.character(pri_slider))

        #(posC <<- which(as.character(seq(0.1, 1, 0.1)) == as.character(pri_slider)))
        ## if 0.9 is selected, then only top 10% pixels are shown
        # (posC <<- which(as.character(round(rv$crk_quan$q)) == as.character(round(pri_slider)))[1])

        (posC <<- which(rv$crk_quan$q == pri_slider))

        # posK <- (length(rv$crk_quan) - posC)+1;cat('posK: ', posK, '\n')
        newmin <- rv$crk_quan$value[posC]
        # print('newmin:: '); print(newmin)

        if(newmin == 0){newDm <- 0.01}
        newDm <<- c(newmin, max(rv$crk_rng))
        cat('pri_slider: ', pri_slider, ' posC: ', posC, ', newmin:', newmin,'\n');
        cat('newDmn min: ', newmin, ' newDmn CRK: ', newDm, '\n')

        updateTextInput(session, "in_pri_5",
                        value = input$pri_slider)

        suppressWarnings(
          rv$crk_pal2 <- leaflet::colorNumeric(
            palette = "plasma", reverse = TRUE,
            domain = newDm, na.color = "transparent")
        )

        oldLim <- input$ll_map_pri_prev_bounds
        #save(oldLim, file = 'bounds.RData')

        leafletProxy("ll_map_pri_prev") %>% clearImages() %>% # remove(layerId = 'kernel') %>%
          fitBounds(oldLim$west, oldLim$south, oldLim$east, oldLim$north) %>%
          setView(lng = input$ll_map_pri_prev_center$lng, lat = input$ll_map_pri_prev_center$lat, zoom = input$ll_map_pri_prev_zoom) %>%
          addRasterImage(x = rv$crk2s_sp, layerId = 'kernel', group = 'kernel',
                         colors = rv$crk_pal2, opacity = .7)

        # output$ll_map_pri_prev <- leaflet::renderLeaflet({
        #  leaflet::leaflet() %>% addTiles() %>%
        #   addRasterImage(x = rv$crk2s_sp, colors = rv$crk_pal2, opacity = .7)
        # })
      }
    }
  })



  ## load your LCC
  observeEvent(input$in_pri_lcc, {
    if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
    if(is.null(rv$inLccSessID)){
      (inLccSessID <- sessionIDgen())
      rv$inLccSessID <- inLccSessID
    }

    rv$lccorig <- paste0(tempFolder, '/in_out_lcc_', rv$inLccSessID, '.tif')
    file.copy(input$in_pri_lcc$datapath, rv$lccorig);

    try(file.remove(input$in_pri_lcc$datapath))

    rv$log <- paste0(rv$log, '\nUpdating raster: making pixels squared,-9999 as no data and checking coordinates systems');updateVTEXT(rv$log) # _______
    tifFixed <- paste0(tempFolder, '/in_out_lcc_fixed', rv$inLccSessID, '.tif')

    newtifPath_lcc <<- fitRaster2cola(inrasterpath = rv$lccorig,
                                      outrasterpath = tifFixed)

    rv$lcc <- ifelse(is.na(newtifPath_lcc), yes = rv$lccorig,
                     no = newtifPath_lcc)

    if (file.exists( rv$lcc)){
      rv$log <- paste0(rv$log, ' --- DONE');updateVTEXT(rv$log) # _______
      rv$tifready <- TRUE

      pdebug(devug=devug,sep='\n',pre='---- LOAD TIF LCC\n','rv$tifready', 'rv$tif', 'rv$inLccSessID') # _____________

      output$ll_map_pri <- leaflet::renderLeaflet({

        suggestedNewName <- suggestName(rv$layersList, type = 'Corridors')

        shinyalert(html = TRUE, type = "success",
                   title = paste0("Corridors loaded succesfully<br>",
                                  'Layer name: ', suggestedNewName)
        )

        rv$layersList <- funLayersList(df = rv$layersList, tempFolder,
                                       inout = 'in', type =  'Corridors',
                                       internal = rv$lcc,
                                       public = suggestedNewName)

        updateSelectizeInput( # inputs
          session, "in_name_lcc_pri",
          choices = unlist(subset(rv$layersList, type == 'Corridors')[,'public']),
          selected = getLast(rv$layersList, 'Corridors', 'public')
          #, server = TRUE
        )

        updateTextInput( # suggest output
          session, "in_name_lcc_pri",
          value = suggestedNewName
          #, server = TRUE
        )

        colaUpdateSelectizeInput(
          ids = c('in_name_lcc_pri'),
          typex = 'Corridors', field = 'public', val = suggestedNewName)
        #
        updateColaLayersLists(layersList = rv$layersList)

        rv$lcc_sp <- terra::rast(rv$lcc)
        params_txt <- updateParamsTEXT(params_txt = params_txt, lcc = TRUE)

        makeLL(lastLL = "Corridors" )

      })
    } else {
      rv$log <- paste0(rv$log, '\n -- Error uploading the "Corridors" TIF file')
      shinyalert(title = "Corridors wasn't loaded",
                 text = paste0("Your raster must be less than ", COLA_DSS_UPL_MB,'MB\n',
                               'be a valid GeoTiff file, ',
                               'have a projected coordinate system, and\t',
                               'a valid NoData value.'),
                 type = "error")
    }
  })


  ## load your crk
  observeEvent(input$in_pri_crk, {
    if (!dir.exists(tempFolder)) {dir.create(tempFolder)}

    if(is.null(rv$inCrkSessID)){
      (inCrkSessID <- sessionIDgen())
      rv$inCrkSessID <- inCrkSessID
    }

    rv$crkorig <- paste0(tempFolder, '/in_out_crk_', rv$inCrkSessID, '.tif')
    # input <- list(in_pri_crk = list(datapath = c("C:/tempR\\RtmpeABlsT/2290f93751532b3fe118f38e/0.tif", "C:/tempR\\RtmpeABlsT/2290f93751532b3fe118f38e/1.csv")))
    # print(input$in_pri_crk)
    incrk <- grep('.tif', input$in_pri_crk$datapath, value = TRUE)
    file.copy(incrk, rv$crkorig);

    rv$log <- paste0(rv$log, '\nUpdating raster: making pixels squared,-9999 as no data and checking coordinates systems');updateVTEXT(rv$log) # _______
    tifFixed <- paste0(tempFolder, '/in_out_crk_fixed', rv$inCrkSessID, '.tif')

    newtifPath_crk <<- fitRaster2cola(inrasterpath = rv$crkorig,
                                      outrasterpath = tifFixed)

    rv$crk <- ifelse(is.na(newtifPath_crk), yes = rv$crkorig,
                     no = newtifPath_crk)

    file.copy(grep('.csv', input$in_pri_crk$datapath, value = TRUE),
              gsub('.tif', '_quantiles.csv', rv$crk));

    try(file.remove(input$in_pri_crk$datapath))


    if (file.exists( rv$crk)){
      rv$log <- paste0(rv$log, ' --- DONE');updateVTEXT(rv$log) # _______
      rv$crkready <- TRUE

      pdebug(devug=devug,sep='\n',pre='---- LOAD TIF CRK\n','rv$tifready', 'rv$tif', 'rv$inLccSessID') # _____________

      suggestedNewName <- suggestName(rv$layersList, type = 'Kernels')

      shinyalert(html = TRUE, type = "success",
                 title = paste0("Kernels loaded succesfully<br>",
                                'Layer name: ', suggestedNewName)
      )

      rv$layersList <- funLayersList(df = rv$layersList, tempFolder,
                                     inout = 'in', type =  'Kernels',
                                     internal = rv$crk,
                                     public = suggestedNewName)

      # updateSelectizeInput( # inputs
      #   session, "in_name_crk_pri",
      #   choices = unlist(subset(rv$layersList, type == 'Kernels')[,'public']),
      #   selected = getLast(rv$layersList, 'Kernels', 'public')
      #   #, server = TRUE
      # )
#
#       colaUpdateSelectizeInput(
#         ids = c('in_name_crk_pri'),
#         typex = 'Kernels', field = 'public', val = suggestedNewName)
#       #
      updateColaLayersLists(layersList = rv$layersList)

      rv$crk_sp <- terra::rast(rv$crk)
      rv$crk_rng <- rng_newtif <- getMnMx(rv$crk_sp)[1:2]

      params_txt <- updateParamsTEXT(params_txt = params_txt, crk = TRUE)

      # if( is.null (crk_quan) ){
      ## CREATE CRK from uploaded crk
      if( ! file.exists( gsub('.tif', '_quantiles.csv', rv$crk)) ){

        cat(' Calculating quantiles - load in prio\n')

        shinyalert(title = "Calculating quantiles table",
                   text = paste0("The CSV _quantiles.csv file associated to the original ",
                                 ' kernel file can not be found. We are creating and saving one ',
                                 ' to be used in the slider.'),
                   type = "info")

        # rv <- list(crk2s_sp = terra::rast('C:/temp/cola/colaNAZ2024111901553805/in__out_crk_fixedJVH2024111901563605.tif'))
        # rv <- list(crk = 'C:/Users/gonza/Downloads/ele_combined_out_crk_clipped_ii.tif')
        qq0 <- global(terra::rast(rv$crk), fun=quantile, probs = seq(0.01, 1, 0.01), na.rm = TRUE)
        brks <<- as.numeric(gsub('X|\\.', '', names(qq0)))/100
        crk_quan <<- data.frame(q = brks, value = as.numeric(unlist(qq0)))

        outcsv <- gsub('.tif', '_quantiles.csv', rv$crk)
        write.csv(crk_quan, outcsv)
        write.csv(crk_quan, gsub('.tif', '_quantiles.csv', incrk) )
        cat(paste('    Saved at: ', outcsv) )
        cat(paste('    Saved at: ', gsub('.tif', '_quantiles.csv', incrk)) )

      } else {
        ## LOAD CRRK
        crk_quan <- read.csv(gsub('.tif', '_quantiles.csv', rv$crk))
        crk_quan$q <- as.numeric(substr(x = crk_quan$q, 0, 4))
      }
      rv$crk_quan <<- crk_quan

      crk_quan$q <- as.numeric(substr(x = crk_quan$q, 0, 4))
      rv$crk_quan <- crk_quan


      isolate( # small crk
        output$ll_map_pri_prev <- leaflet::renderLeaflet({

          if((rv$crkready)){
            ## Refresh prio tab
            rv$crk2s <- resampIfNeeded(rv$crk)
            rv$crk2s_sp <- terra::rast(rv$crk2s)
            # cat('adding CRK for prio:', rv$crk2s, '\n')

            bounds <- rv$crk2s_sp %>% st_bbox() %>% as.character() %>% as.numeric()

            rv$crk_pal2 <- leaflet::colorNumeric(
              palette = "plasma", reverse = TRUE,
              domain = rv$crk_rng + 0.01 , na.color = "transparent")

            # leafletProxy("ll_map_pri_prev") %>%
            llcrk2 <- leaflet::leaflet() %>% addTiles() %>%
              addRasterImage(x = rv$crk2s_sp, layerId = 'kernel', group = 'kernel',
                             colors = rv$crk_pal2, opacity = .7)
          }
        })
      ) # small crk

      output$ll_map_pri <- leaflet::renderLeaflet({
        makeLL(lastLL = "Kernels" )
      })

    } else {
      rv$log <- paste0(rv$log, '\n -- Error uploading the "Kernels" TIF file')
      shinyalert(title = "Kernels wasn't loaded",
                 text = paste0("Your raster must be less than ", COLA_DSS_UPL_MB,'MB\n',
                               'be a valid GeoTiff file, ',
                               'have a projected coordinate system, and\t',
                               'a valid NoData value.'),
                 type = "error")
    }

  })

  # Run prio
  isolate(observeEvent(input$pri, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      condDist <- 0
      if(rv$crkready & rv$lccready){
        condDist <- 1
      }

      #if(is.null(rv$inpriSessID)){
      (inpriSessID <<- sessionIDgen()) # rv <- list()
      rv$inpriSessID <- inpriSessID
      #}

      if( condDist == 1){
        #input <- c(in_dist_3 = 25000)
        rv$log <- paste0(rv$log, '\n Generating prioritization');updateVTEXT(rv$log) # _______
        out_pri_tif <- paste0(tempFolder, '/out_pri_', rv$inpriSessID, '.tif')
        out_pri_tif_patch <- paste0(tempFolder, '/out_pri_patch_', rv$inpriSessID, '.tif')
        out_pri_shp <- paste0(tempFolder, '/out_pri_', rv$inpriSessID, '.shp')
        out_pri_shp_pol <- paste0(tempFolder, '/out_pri_pol_', rv$inpriSessID, '.shp')
        out_pri_shp_patch <- paste0(tempFolder, '/out_pri_patch_', rv$inpriSessID, '.shp')


        # tempFolder <- '/data/tempR/colaZGI2024051609530805//'; list.files(path = tempFolder)
        # rv <- list(crk = '/data/tempR/colaZGI2024051609530805/out_crk_CFR2024051610192005.tif',
        #      tif = '/data/tempR/colaZGI2024051609530805/in_crk_IIF2024051609552305.tif',
        #      lcc = '/data/tempR/colaZGI2024051609530805/out_lcc_FRE2024051610211205.tif')
        #rv$inpriSessID <- 'sessA'

        #
        # out_pri_tif <- '/data/tempR/colaZGI2024051609530805/out_pri_IF2024011520212105file176c0d2f0a3994.tif'
        # out_pri_shp <- '/data/tempR/colaZGI2024051609530805/out_pri_IF2024011520212105file176c0d2f0a3994.shp'
        # input <- list(in_pri_5 = 0.5, in_lcc_6 = 50000)
        cat("\n --- Prio start\n")

        shinyalert(html = TRUE, type = "info",
                   title = paste0("Task submitted. Please wait until the map is updated."))


        rv2 <<- rv$layersList
        isolate(output$ll_map_pri <- leaflet::renderLeaflet({

          tStartPri <- Sys.time()
          out_pri <- tryCatch(prio_py(
            # tif = rv$tif,
            intif = subset(rv2, public == input$in_name_sur_pri)$internal,
            incrk = subset(rv2, public == input$in_name_crk_pri)$internal,
            inlcc = subset(rv2, public == input$in_name_lcc_pri)$internal,

            maskedcsname = paste0(tempFolder, '/out_pri_temp_', rv$inpriSessID, '.tif'),
            outshppoint = out_pri_shp,
            outshppol = out_pri_shp_pol,
            outshppatch = out_pri_shp_patch,
            outtif = out_pri_tif,
            outtifpatch = out_pri_tif_patch,
            threshold = as.numeric(input$in_pri_5), # 0.5
            tolerance = as.numeric(input$in_pri_6)),
            error = function(e) list(log = as.character(e), file = '', shp = NA))
          ## missing threshold and 8 by user
          cat("\n --- Prio out:\n")
          print(out_pri)

          #out_crk_no_data <- gdal_nodata

          tElapPri <- Sys.time() - tStartPri
          textElapPri <- paste(round(as.numeric(tElapPri), 2), attr(tElapPri, 'units'))

          rv$pritif <- out_pri$tif
          rv$prishp <- out_pri$shp

          if( file.exists(out_pri_tif) ){

            rv$log <- paste0(rv$log, ' --- DONE: ', textElapPri);updateVTEXT(rv$log) # _______

            # rv$lcc <- out_lcc
            # rv$lcc_sp <- out_lcc <- terra::rast(out_lcc)

            # out_crk <- '/data/temp//Z2023090113392605file84467aef57c/out_crk_W2023090113393905file8444afbe785.tif'
            rv$priready <- TRUE
            rv$pritif_sp <- terra::rast(rv$pritif); #plot(newtif)
            rv$prishp_sp <- sf::read_sf(rv$prishp); #plot(newtif)

            #rv$pri_rng <- rng_newtif <- range(rv$crk_sp[], na.rm = TRUE)
            rv$crk_rng <- rng_newtif <- getMnMx(rv$crk_sp)[1:2]
            rv$pri_pal <- tifPal <<- leaflet::colorNumeric(palette = "plasma", reverse = TRUE,
                                                           domain = rng_newtif+0.01, na.color = "transparent")
            # "viridis", "magma", "inferno", or "plasma".
            suggestedName <- suggestName(rv$layersList, type = 'Prioritization')
            shinyalert(html = TRUE, type = "success",
                       title = paste0("Prioritization created succesfully<br>",
                                      'Layer name: ', suggestedName)
            )

            rv$layersList <- funLayersList(
              df = rv$layersList, tempFolder,
              inout = 'out', type =  'Prioritization',
              internal = out_pri_tif, public = suggestedName)

            makeLL(lastLL = 'Prioritization')

          } else {
            rv$log <- paste0(rv$log, ' --- ERROR \n Log:', out_pri$log, '\n');updateVTEXT(rv$log) # _______
            cat(' \ == Error: \n')
            cat(out_pri$log, '\n')
            shinyalert(html = TRUE, type = "error",
                       title = paste0("Prioritization not finished"),
                       text = 'Check console log') # out_pri$log

            #outLL <- leafletProxy("ll_map_pri")
            #print(class(outLL))

            #cat(' \ == if out\n')
            makeLL(lastLL = 'Corridors')
          }
        })
        ) #isolate
        #cat("\n ==== Prio ends\n")
      } else {
        shinyalert(html = TRUE, type = "warning",
                   title = paste0("Inputs not ready"),
                   text = 'Be sure to upload or generate resistance, kernels and corridors before running this tool.'
        )

      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  }))
  # isolate



  # > COMPARE ------------------

  ## Load shp
  observeEvent(input$in_com_shp, {
    if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
    # invisible(suppressWarnings(tryCatch(file.remove(c(in_lcc_shp, newin_lcc_shp)), error = function(e) NULL)))
    pdebug(devug=devug,sep='\n',pre='\n---- LCC - SHP\n','rv$ptsready', 'rv$pts', 'rv$ptsready', 'rv$pts','rv$inLccSessID') # _____________

    rv$log <- paste0(rv$log, '\nLoading scenario shapefile');updateVTEXT(rv$log) # _______

    ## Create session IF if started from this tab
    if(is.null(rv$inComSessID)){
      (inComSessID <<- sessionIDgen())
      rv$inComSessID <- inComSessID
    }

    pdebug(devug=devug,sep='\n',pre='--', 'inComSessID', 'rv$inComSessID') # _____________

    inFiles <- input$in_com_shp #

    inFiles$newFile <- paste0(tempFolder, '/', basename(inFiles$name))
    pdebug(devug=devug,sep='\n',pre='\n--','print(inFiles)', 'inFiles$newFile', 'tempFolder') # _____________

    file.copy(inFiles$datapath, inFiles$newFile);
    # try(file.remove(inFiles$datapath))
    #if(devug){save(inFiles, file = paste0(tempFolder, '/shpfiles.RData'))}

    inShp <<- loadShp(inFiles, tempFolder, rv$inComSessID)
    #save(inShp, inFiles, file = 'debug_edi_shp.RData')

    if (any(class(inShp$shp) %in% 'sf')){
      # if(class(inShp$shp) == 'SpatialPointsDataFrame'){

      rv$comready <- TRUE
      rv$com <- inShp$layer
      rv$comshp <- inShp$shp
      rv$log <- paste0(rv$log, ' -- Comparisson shapefile loaded');
      updateVTEXT(rv$log) # _______

      pdebug(devug=devug,sep='\n',pre='---- LOAD SCE SHP\n','rv$comready', 'rv$com', 'rv$inComSessID') # _____________

      com <- st_transform(inShp$shp, crs = sf::st_crs("+proj=longlat +datum=WGS84"))
      rv$com_sp <- com


      proxy <- leafletProxy("ll_map_com")
      # print(getwd())
      # save(com, file = 'com_debug_shp.RData'); print (com)
      # (load('com_debug_shp.RData'))

      # proxy <- leaflet() %>% addTiles()
      bounds <- com %>% st_bbox() %>% as.character()

      proxy %>% #remove(layerId = 'SurfaceResistance') %>%
        removeShape('layerId') %>%
        leaflet::addPolygons(data = com, color = 'darkblue', fillColor = 'darkblue', group = "layerId") %>%
        fitBounds(bounds[1], bounds[2], bounds[3], bounds[4])

      # output$ll_map_edi <- leaflet::renderLeaflet({
      #  makeLL( )
      # })
    }
  })


  ## Run comparisson
  observeEvent(input$com_py, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
      rv$log <- paste0(rv$log, ' \n Comparing scenarios --- ');updateVTEXT(rv$log) # _______

      in_com_ly <- input$in_com_ly
      if(!in_com_ly %in% c('Corridors', 'Dispersal kernels')){
        rv$log <- paste0(rv$log, ' \n Select a data type first --- ');updateVTEXT(rv$log) # _______
      } else {

        (compID <- sessionIDgen(short = TRUE))

        # in_com_ly <- 'Dispersal kernels'
        # in_com_ly <- 'Corridors'
        # tempFolder <- '/data/temp/scenario_folder'
        #' layer_type_compare <- switch(in_com_ly,
        #'                              #'Surface resistance' = 'out_surface_.+.tif$',
        #'                              'Dispersal kernels' = 'out_crk_.+.tif$',
        #'                              'Corridors' = 'out_lcc_.+.tif$')
        #' # layer_type_compare <- 'out_lcc_.+.tif$'
        #' (avail_layers <- list.files(path = tempFolder,
        #'                             pattern = layer_type_compare,
        #'                             full.names = TRUE))
        #'
        #' (avail_layers <- grep('resam.tif$', avail_layers, value = TRUE, invert = TRUE))
        #'
        #' if(any( length(grep('resam.tif$', avail_layers, invert = FALSE))) ) {
        #'   #pri nt(1)
        #'   (avail_layers <- grep('resam.tif$', avail_layers, value = TRUE, invert = TRUE))
        #' }
        #' # avail_layers <- rev(avail_layers)
        #' (avail_layers <<- avail_layers[order( gsub('[[:punct:]]|[a-zA-Z]', '',
        #'                                            basename(avail_layers)) )])
        #' (avail_layers <- avail_layers[order( gsub('[[:punct:]]|[a-zA-Z]', '',
        #'                                           basename(avail_layers)) )])
        ## ///
        layer_type_compare2 <- switch(in_com_ly,
                                      #'Surface resistance' = 'out_surface_.+.tif$',
                                      'Dispersal kernels' = 'Kernels',
                                      'Corridors' = 'Corridors')

        # tempFolder <- '/data/temp/scenario_folder'
        laylist <- rv$layersList
        avail_layers  <<- laylist$internal[laylist$public %in% input$in_com_sX]
        sce0 <- laylist$internal[laylist$public == input$in_com_s0]
        sceX <- laylist$internal[laylist$public %in% input$in_com_sX]
        ## ///

        # mssg2Display <- paste0(length(avail_layers), ' layer found for ', in_com_ly, ': ', paste0(basename(avail_layers), collapse = ' '))
        cat(' Compare: ', in_com_ly, '\n')
        (compID <- sessionIDgen(short = TRUE))
        if(in_com_ly == 'Corridors'){
          prefcomp <- '_lcc_'
        } else if(in_com_ly == 'Dispersal kernels'){
          prefcomp <- '_crk_'
        }

        (outComFolder <- paste0(tempFolder, '/comp', prefcomp, compID))
        # outComFolder <- 'C:/tempR/RtmpqMdjZ4/colaFYJ2024122012523105/comp_lcc_RIJ2024122012555405'

        rv$comFolder <- outComFolder
        (outComPngAbs <- paste0(outComFolder, '/compAbs.png'))
        (outComPngRel <- paste0(outComFolder, '/compRel.png'))

        (outComCsvAbs <- paste0(outComFolder, '/compAbs.csv'))
        (outComCsvRel <- paste0(outComFolder, '/compRel.csv'))

        dir.create(outComFolder, recursive = TRUE)

        pdebug(devug=devug,sep='\n',pre='---COMP\n', "rv$comready", 'rv$com','in_com_ly') # = = = = = = = = = = = = = = = = = = =
        inCompShp <- 'None'
        inCompShpField <- 'None'
        if (isTRUE(rv$comready) & is.null(rv$com)){
          if (file.exists(rv$com)){
            inCompShp <- rv$com
          }
        }

        (
          cond <- all(file.exists(avail_layers)) & (length(avail_layers) >=2 )
        )

        if (cond ){

          output$ll_map_com <- leaflet::renderLeaflet({
            if(in_com_ly == 'Corridors'){

              comp_out <- tryCatch(
                lcc_compare_py(intif = sce0,
                               intifs = paste0('"', paste0(c(sce0, sceX), collapse = ','), '"'),
                               outcsvabs = outComCsvAbs,
                               outcsvrel = outComCsvRel,
                               outpngabs = outComPngAbs,
                               outpngrel = outComPngRel,
                               outfolder = outComFolder,
                               inshp = inCompShp,
                               shpfield = inCompShpField), error = function(e) NULL)
              cat("\n --- LCC Compare out:\n")
              cat(comp_out, '\n')


            } else if(in_com_ly == 'Dispersal kernels'){

              comp_out <- tryCatch(
                crk_compare_py(intif = sce0,
                               intifs = paste0('"', paste0(c(sce0, sceX), collapse = ','), '"'),
                               outcsvabs = outComCsvAbs,
                               outcsvrel = outComCsvRel,
                               outpngabs = outComPngAbs,
                               outpngrel = outComPngRel,
                               outfolder = outComFolder,
                               inshp = inCompShp,
                               shpfield = inCompShpField), error = function(e) NULL)
              cat("\n --- CRK Comp out:\n")
              print(comp_out)

            }
            com_tifs <- list.files(outComFolder, pattern = '.tif$', full.names = TRUE)

            # cat("\n --- Comp out:\n")
            # print(comp_out)

            if (is.null(comp_out)){

              rv$log <- paste0(rv$log, ' -- Comparisson failed');

            } else if (!is.null(comp_out) ){
              if(file.exists(comp_out$file)){


                # outComCsvAbs <- 'C:/cola//colaUBR2024121811410805//comp_crk_DCT2024121811441405/compAbs.csv'
                # outComCsvRel <- 'C:/cola//colaUBR2024121811410805//comp_crk_DCT2024121811441405/compRel.csv'

                #mypal <- c("#BC3C29FF", "#0072B5FF", "#E18727FF","#20854EFF", "#7876B1FF", "#6F99ADFF","#FFDC91FF","#EE4C97FF")

                csvAbs <- read.csv(outComCsvAbs)
                csvAbs$val <- csvAbs[, 2]
                csvAbs$col <- "#0072B5FF"
                #csvAbs$col <- ifelse(csvAbs$val >= csvAbs$val[1], "#0072B5FF", "#BC3C29FF")
                csvAbs$col[1] <- '#482173FF'

                csvRel <- read.csv(outComCsvRel)
                csvRel$val <- csvRel[, 2]
                csvRel$col <- '#0072B5FF'
                csvRel$col <- ifelse(csvRel$val >= 0, "#0072B5FF", "#BC3C29FF")


                output$png1 <- renderImage({
                  ## Following three lines CREATE a NEW image. You do not need them
                  #outfile <- tempfile(fileext = '.png')
                  #png(outfile, width = 400, height = 300) # Generate the PNG
                  #dev.off()
                  list(src = outComPngAbs, contentType = 'image/png', width = 400, height = 300,
                       alt = "Absolute values")
                }, deleteFile = TRUE)

                output$png2 <- renderImage({
                  list(src = outComPngRel, contentType = 'image/png', width = 400, height = 300,
                       alt = "Relative values")
                }, deleteFile = TRUE)


                output$hccomp1 <- highcharter::renderHighchart({
                  hcchart1 <<- hchart(csvAbs, type = 'column', hcaes(x = Scenario, y = val, color = col)) %>%
                    hc_exporting(enabled = TRUE) %>%
                    # hc_add_series(data = csvAbs, name = 'Absolute values',
                    #        type = "column", hcaes(x = 'Scenario', y = 'val')) %>%
                    # hc_xAxis(categories = csvAbs$Scenario) %>%
                    hc_title( text = "Corridor Movement Comparison") %>%
                    hc_add_theme(hc_theme(chart = list(backgroundColor = 'white'))) %>%
                    hc_yAxis(title = list(text = paste(in_com_ly, " Sum")))
                })



                output$hccomp2 <- highcharter::renderHighchart({
                  hcchart2 <<- hchart(csvRel, type = 'column', hcaes(x = Scenario, y = val, color = col)) %>%
                    hc_exporting(enabled = TRUE) %>%
                    hc_title( text = "Relative Corridor Movement Comparison") %>%
                    # hc_xAxis(categories = csvRel$Scenario) %>%
                    # hc_add_series(data = csvRel, name = 'Relative difference', type = "column", hcaes(x = 'Scenario', y = 'val')) %>%
                    hc_add_theme(hc_theme(chart = list(backgroundColor = 'white'))) %>%
                    hc_yAxis(title = list(text = "% Change Relative to Baseline"))

                })


                #outComFolder <- '/tmp/RtmplWdZFP/colaBJM2024073022213505/compJJV2024073022250605'
                # outComFolder <- 'C:/temp/cola/colaWYC2024111905173905/comp_crk_PLN2024111905332505'
                # outComFolder <- 'C:/tempR/Rtmp8aHJhD/colaZQL2024122013391005/comp_lcc_ZJE2024122013440405'
                com_tifs <- list.files(outComFolder, pattern = '.tif$', full.names = TRUE)
                com_rast <- lapply(as.list(com_tifs), terra::rast)
                com_stack <- do.call(c, com_rast)
                #terra::NAflag(com_stack) <- 0
                com_rng <- terra::global(com_stack, fun="range", na.rm = TRUE)
                com_rng2 <- range(com_rng, na.rm = TRUE)

                papalette <- 'RdBu'
                #com_rng2 <- c(-1, -5)
                #print(com_rng2)
                com_rng2[is.infinite(com_rng2)] <- 0
                rrev <- FALSE

                if( any ( com_rng2 < 0) & any(com_rng2 > 0 ) ) {
                  com_rng2 <- max(abs(range(com_rng2))) * c(-1, 1)
                  papalette <- 'RdBu'
                  rrev <- FALSE

                } else if ( all(com_rng2 < 0) ) {
                  com_rng2 <- min(range(com_rng2)) * c(0, 1)
                  papalette <- 'Reds'
                  rrev <- TRUE
                } else if( all(com_rng2 > 0)){
                  com_rng2 <- max(range(com_rng2)) * c(1, 0)
                  papalette <- 'Blues'
                  rrev <- FALSE

                };

                #cat (' ori_rng for comp: ', com_rng2[1], ' ', com_rng2[2], ' | Palette: ', papalette, '\n')


                com_pal <- leaflet::colorNumeric(palette = papalette, reverse = rrev,
                                                 domain = com_rng2, na.color = "transparent")
                # "viridis", "magma", "inferno", or "plasma".

                ori_rast <- lapply(as.list(avail_layers), terra::rast)
                ori_stack <- do.call(c, ori_rast)
                names(ori_stack) <- paste0('L', seq_along(names(ori_stack))-1)
                ori_rng <- terra::global(ori_stack, fun="range")
                #ori_rng2 <- max(abs(range(ori_rng))) * c(-1, 1)
                ori_rng2 <- range(ori_rng, na.rm = TRUE)

                ori_pal <- leaflet::colorNumeric(palette = "viridis",
                                                 domain = ori_rng2+ c(0.001,0),
                                                 reverse = TRUE,
                                                 na.color = "transparent")

                {
                  # ## OPT1: sync 3 layers
                  # lls <- leaflet::leaflet() %>% leaflet::addTiles() %>% #clearBounds() %>%
                  #
                  #  leaflet::addProviderTiles( "Esri.WorldImagery", group = "Esri.WorldImagery" ) %>%
                  #  leaflet::addMeasure( position = "topright",
                  #            primaryLengthUnit = "kilometers", primaryAreaUnit = "sqkilometers",
                  #            activeColor = "#3D535D",completedColor = "#7D4479")
                  #
                  # llsA <- lls %>%
                  #  addRasterImage(x = ori_stack[[1]], colors = ori_pal,
                  #         opacity = .7,
                  #         group = names(ori_stack)[1],
                  #         layerId = names(ori_stack)[1]) %>%
                  #  addLegend(pal = ori_pal, values = ori_rng2,
                  #       position = 'bottomleft', title = names(ori_stack)[1]) %>%
                  #  leaflet::addLayersControl(
                  #   baseGroups = c("OpenStreetMap", "Esri.WorldImagery"),
                  #   overlayGroups = c(names(ori_stack)[1]),
                  #   options = leaflet::layersControlOptions(collapsed = FALSE))
                  #
                  # llsB <- lls %>%
                  #  addRasterImage(x = ori_stack[[2]], colors = ori_pal,
                  #         opacity = .7,
                  #         group = names(ori_stack)[2],
                  #         layerId = names(ori_stack)[2]) %>%
                  #  addLegend(pal = ori_pal, values = ori_rng2,
                  #       position = 'bottomleft', title = names(ori_stack)[2]) %>%
                  #  leaflet::addLayersControl(
                  #   baseGroups = c("OpenStreetMap", "Esri.WorldImagery"),
                  #   overlayGroups = c(names(ori_stack)[2]),
                  #   options = leaflet::layersControlOptions(collapsed = FALSE))
                  #
                  # llsC <- lls %>%
                  #  addRasterImage(x = com_stack[[1]], colors = com_pal,
                  #         opacity = .7,
                  #         group = names(com_stack)[1],
                  #         layerId = names(com_stack)[1]) %>%
                  #  addLegend(pal = com_pal, values = com_rng2,
                  #       position = 'bottomleft', title = names(com_stack)[1]) %>%
                  #  leaflet::addLayersControl(
                  #   baseGroups = c("OpenStreetMap", "Esri.WorldImagery"),
                  #   overlayGroups = c(names(com_stack)[1]),
                  #   options = leaflet::layersControlOptions(collapsed = FALSE))
                  #
                  #
                  # leafsync::sync(llsA, llsB, llsC, no.initial.sync = TRUE)
                }

                # OPT2: all layers
                #if (FALSE) {
                llc <- leaflet::leaflet() %>% leaflet::addTiles() %>% #clearBounds() %>%

                  leaflet::addProviderTiles( "Esri.WorldImagery", group = "Esri.WorldImagery" ) %>%
                  leaflet::addMeasure( position = "topright",
                                       primaryLengthUnit = "kilometers", primaryAreaUnit = "sqkilometers",
                                       activeColor = "#3D535D",completedColor = "#7D4479") %>%
                  leaflet::addMiniMap( tiles = leaflet::providers$Esri.WorldStreetMap, toggleDisplay = TRUE)


                ## Orig layers
                for (x1 in 1:length(names(ori_stack)) ){ # x1 <- 1
                  suppressWarnings(
                    llc <- llc %>% addRasterImage(x = ori_stack[[x1]], colors = ori_pal,
                                                  opacity = .7,
                                                  group = names(ori_stack)[x1],
                                                  layerId = names(ori_stack)[x1])
                  )
                }

                ## Compare layers
                # terra::NAflag(com_stack) <- 0

                for (x2 in 1:length(names(com_stack)) ){ # x2 <- 1
                  #xr2 <- com_stack[[x2]]
                  # terra::NAflag(xr2) <- 0
                  llc <- llc %>% addRasterImage(x = com_stack[[x2]], colors = com_pal,
                                                opacity = .7,
                                                group = names(com_stack)[x2],
                                                layerId = names(com_stack)[x2])
                }

                # in_com_ly <- 'kernels'
                llc <- llc %>%
                  addLegend(pal = ori_pal, values = ori_rng2,
                            group = in_com_ly, layerId = in_com_ly,
                            position = 'bottomleft', title = in_com_ly) %>%

                  addLegend(pal = com_pal, values = com_rng2,
                            group = in_com_ly, layerId = 'Comparison',
                            position = 'bottomleft', title = 'Difference') %>%
                  leaflet::addLayersControl(
                    baseGroups = c("OpenStreetMap", "Esri.WorldImagery"),
                    overlayGroups = c(names(com_stack), names(ori_stack)),
                    options = leaflet::layersControlOptions(collapsed = FALSE))
                # }
              }
            }

            llc
          })
        }
      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })

  ## Update list of layers to compare
  observeEvent( input$in_com_ly, {

    if(input$in_com_ly != ''){
      # in_com_ly <- 'Dispersal kernels'
      # choices <- c('Surface resistance', 'Dispersal kernels', 'Least cost path corridors')
      #tempFolder <- '/data/temp/scenario_folder'

      in_com_ly <- input$in_com_ly
      layer_type_compare <- switch(in_com_ly,
                                   #'Surface resistance' = 'out_surface_.+.tif$',
                                   'Dispersal kernels' = 'out_crk_.+.tif$',
                                   'Corridors' = 'out_lcc_.+.tif$')

      layer_type_compare2 <- switch(in_com_ly,
                                    #'Surface resistance' = 'out_surface_.+.tif$',
                                    'Dispersal kernels' = 'Kernels',
                                    'Corridors' = 'Corridors')

      # tempFolder <- '/data/temp/scenario_folder'
      avail_layers <- list.files(path = tempFolder, pattern = layer_type_compare,
                                 full.names = TRUE)
      (avail_layers <<- grep('resam.tif$', avail_layers, value = TRUE, invert = TRUE))
      laylist <- rv$layersList
      avail_layers2  <<- laylist$public[laylist$type %in% layer_type_compare2]
      mssg2Display <- paste0(length(avail_layers), ' layer(s) found for ', in_com_ly, ': ',
                             paste0(basename(avail_layers2), collapse = ' '))
      output$vout_com <- renderText({isolate( mssg2Display )})

      updateSelectInput(session, "in_com_s0", label = 'Reference:',
                        choices = avail_layers2,
                        selected = avail_layers2[1])
      updateCheckboxGroupInput(session, "in_com_sX", choices = avail_layers2[-1],
                               selected = avail_layers2[-1])
    }
  })

  isolate(observeEvent( input$in_com_s0, {
    if( exists('avail_layers2')){

      optscomp <- setdiff(avail_layers2, input$in_com_s0)
      updateCheckboxGroupInput(session, "in_com_sX",
                               choices = optscomp, selected = optscomp)
    }
  }))

  # > Change session folder ------------------
  observeEvent(input$sessPath, {
    sessInput <- input$sessInput
    newTempFolder <- paste0(dataFolder, sessInput)
    print(paste('---New session: ', newTempFolder))
    if(dir.exists(newTempFolder)){
      tempFolder <<- paste0(sessInput, '/')
      output$sessLog <- renderText({isolate( 'Session folder found' )})
    } else {
      output$sessLog <- renderText({isolate( 'No session folder found' )})
    }

  })

  # > Errors read ------------------

  updateSelectizeInput(session, inputId = 'sel_error',
                       choices = validLogs,
                       selected = NA, server = TRUE)

  observeEvent(input$read_error, {
    output$outerror <- renderText({
      txtPath <- file.path(path_error, input$sel_error)
      if(file.exists(txtPath)){
        txt2show <- read.delim(txtPath,header = FALSE)[, 1]
      }
      else {
        txt2show <- 'No files'
      }
      paste0(txt2show, collapse = '\n')
    })
    # read.delim('/var/log/shiny-server/cola-shiny-20231011-230516-33145.log', header = FALSE)[, 1]
  })




  # > Priv showcase ------------------

  observeEvent(input$in_priv_rdata, {

    output$ll_map_showPriv <- leaflet::renderLeaflet({


      llgrp <- NULL; ll_priv <- leaflet::leaflet() %>% leaflet::addTiles() %>%
        leaflet::addMeasure( position = "topright",
                             primaryLengthUnit = "kilometers", primaryAreaUnit = "sqkilometers",
                             activeColor = "#3D535D",completedColor = "#7D4479") %>%
        leaflet::addMiniMap( tiles = leaflet::providers$Esri.WorldStreetMap, toggleDisplay = TRUE)

      colPts <- colorFactor(palette = 'RdYlGn', 1:10)
      rdata2load <<- input$in_priv_rdata$datapath
      #rdata2load <- '/home/shiny/scenarios.RData'
      files2load <<- load(rdata2load)
      file.remove(input$in_priv_rdata$datapath)

      inputsPoints <- grep('poinfts', files2load, value = TRUE)
      inputsRaster <- grep('points', value = TRUE, invert = TRUE,
                           grep('userinput__', files2load, value = TRUE))
      outputsRaster <- grep('points', value = TRUE, invert = TRUE,
                            grep('useroutput__', files2load, value = TRUE))

      if(length(inputsPoints) > 0){
        for(i in 1:length(inputsPoints)){ # i = 1
          assign("pt2ll", eval(parse(text = inputsPoints[i])))

          if(class(pt2ll) == 'SpatialPointsDataFrame'){
            pt2ll <- sf::st_transform(pt2ll, crs = sf::st_crs('EPSG:4326'))
            pt2ll[, c('ln', 'lt')] <- st_coordinates(pt2ll)
            ptname <- gsub('userinput__|useroutput__', "", inputsPoints[i])

            ll_priv <- ll_priv %>%
              addCircleMarkers(lng = pt2ll$ln,
                               lat = pt2ll$lt, color = colPts(sample(1:10, 1)),
                               group = ptname, radius = 1)
            llgrp <- c(llgrp, ptname)
          }
        }
      }

      if(length(inputsRaster) > 0){
        for(i in 1:length(inputsRaster)){ # i = 1
          assign("rast2ll", eval(parse(text = inputsRaster[i])))

          if(class(rast2ll) == 'RasterLayer'){
            ptname <- gsub('userinput__|useroutput__', "", inputsRaster[i])

            r_pal <-leaflet::colorNumeric(palette = sample(c('viridis', 'magma', 'inferno', 'plasma'), 1),
                                          reverse = TRUE,
                                          domain= getMnMx(rast2ll, na.rm = TRUE) + 0.0,
                                          na.color = "transparent")

            ll_priv <- ll_priv %>%
              addRasterImage(rast2ll, colors = r_pal, opacity = .7,
                             group = ptname,
                             layerId = ptname) %>%
              addLegend(pal = r_pal, values= getMnMx(rast2ll, na.rm = TRUE),
                        group = ptname, layerId = ptname,
                        position = 'bottomleft', title = ptname)

            llgrp <- c(llgrp, ptname)
          }
        }
      }

      if(length(outputsRaster) > 0){
        for(i in 1:length(outputsRaster)){ # i = 1
          assign("rast2ll", eval(parse(text = outputsRaster[i])))

          if(class(rast2ll) == 'RasterLayer'){
            ptname <- gsub('userinput__|useroutput__', "", outputsRaster[i])

            r_pal <- leaflet::colorNumeric(palette = sample(c('viridis', '
                           magma',
                                                              'inferno', 'plasma'), 1),
                                           reverse = TRUE,
                                           domain= getMnMx(rast2ll[], na.rm = TRUE) + 0.0,
                                           na.color = "transparent")

            ll_priv <- ll_priv %>%
              addRasterImage(rast2ll, colors = r_pal, opacity = .7,
                             group = ptname,
                             layerId = ptname) %>%
              addLegend(pal = r_pal, values= getMnMx(rast2ll[], na.rm = TRUE),
                        group = ptname, layerId = ptname,
                        position = 'bottomleft', title = ptname)

            llgrp <- c(llgrp, ptname)
          }
        }
      }

      ll_priv <- ll_priv %>%
        leaflet::addProviderTiles( "Esri.WorldImagery", group = "Esri.WorldImagery" ) %>%
        leaflet::addLayersControl(baseGroups = c("OpenStreetMap", "Esri.WorldImagery"),
                                  overlayGroups = llgrp,
                                  options = leaflet::layersControlOptions(collapsed = FALSE))

    })

    # pdebug(devug=devug,pre='\n\t Load RDATA\n', sep='\n','files2load', 'rdata2load')



  })

  #
  # > Download buttons ------------------
  # out_crk$file points_file$file out_pri_tif
  {
    #rv$comFolder <- outComFolder

    ## Download cdpop
    output$cdpDwn <- downloadHandler(
      filename = paste0('cdpop',
                        #"_",
                        #ifelse(!is.null(rv$inPtsSessID), rv$inPtsSessID, rv$sessionID),
                        '.zip'),
      content = function(filename) {
        if(!is.null( rv$cdpFolder) ){
          #rv <- list(tempFolder = '/data/tempR/colaHEB2025051214375205/', sessionID = 'colaHEB2025051214375205')
          #rv$cdpFolder <- file.path(rv$tempFolder, '/HGQ__1747079235')

          # setwd(rv$tempFolder)
          #filename <- paste0('points_', rv$inPointsSessID , '.zip')
          zip_file <- paste0(tempfile(), '_tempCDPOP.zip')
          print(paste0(' - Making temp CDPOP zip file: ', zip_file))

          #'',
          #file.path(rv$tempFolder ,
          #filename)
          #)
          #zip_file <- file.path(tempdir(), filename)
          # print(paste0('Making temp zip file: ', zip_file))
          # invars_file_path <- file.path(rv$tempFolder, 'invars_edited.csv')


          com_files <- c(rv$ptsxy,
                         invars_file_path,
                         list.files(path = rv$cdpFolder,
                                    recursive = TRUE,
                                    all.files = TRUE, include.dirs = TRUE,
                                    #pattern = "out_simpts_",
                                    full.names = TRUE))
          print(paste0(' Preparing: ', zip_file))


          if (os == 'Windows'){
            zip(zipfile = zip_file, files = paste0(com_files), flags = '-r9X')
          } else {

            # the following zip method works for me in linux but substitute with whatever method working in your OS
            zip_command <<- paste("zip ", zip_file,
                                  paste(com_files, collapse = " "))

            #pdebug(devug=devug,sep='\n',pre='\n---- Write COMP\n', 'filename', 'zip_file') # _____________ , 'zip_command'

            system(zip_command)
          }
          # copy the zip file to the file argument
          file.copy(zip_file, filename)
          # remove all the files created
          try(file.remove(zip_file))
        }
      })


    ## Download comparison
    output$comDwn <- downloadHandler(
      filename = paste0('comparison',
                        #"_",
                        #ifelse(!is.null(rv$inPtsSessID), rv$inPtsSessID, rv$sessionID),
                        '.zip'),
      content = function(filename) {
        if(!is.null( rv$comFolder) ){
          # rv <- list(tempFolder = '/data/temp/O2023090713414105file522721b3f66/', sessionID = 'O2023090713414105file522721b3f66')
          # rv <- list(comFolder = "/mnt/c/tempRLinux/RtmpaEKrMb/colaCQT2024080119231805//comp_crk_XNM2024080119481905")
          #filename <- paste0('points_', rv$inPointsSessID , '.zip')
          zip_file <- paste0(tempfile(), '_tempComp.zip')
          #'',
          #file.path(rv$tempFolder ,
          #filename)
          #)
          #zip_file <- file.path(tempdir(), filename)
          print(paste0(' - Making comparison temp zip file: ', zip_file))

          com_files <- list.files(path = rv$comFolder,
                                  all.files = TRUE, include.dirs = TRUE,
                                  #pattern = "out_simpts_",
                                  full.names = TRUE)
          otherFiles <- list.files(full.names = TRUE, include.dirs = FALSE,
                                   path = dirname(rv$comFolder),
                                   pattern = layer_type_compare2
                                   # gsub('comp_|_.+', '', basename(rv$comFolder))
          )

          files2down <- c(com_files, otherFiles)
          #files2down <- c(avail_layers, com_tifs)
          # paste0(c(com_files, '||||', otherFiles)
          print(paste(' Zip incluiding: ', paste(files2down, collapse = ' ')))

          if (os == 'Windows'){
            zip(zipfile = zip_file, files = files2down, flags = '-r9X')

          } else {

            # the following zip method works for me in linux but substitute with whatever method working in your OS
            zip_command <<- paste("zip -j",
                                  zip_file,
                                  paste(files2down, collapse = " "))

            pdebug(devug=devug,sep='\n',pre='\n---- Write COMP\n',
                   'filename', 'zip_file') # _____________ , 'zip_command'
            system(zip_command)
          }
          # copy the zip file to the file argument
          file.copy(zip_file, filename)
          # remove all the files created
          try(file.remove(zip_file))
        }
      })

    ## Download prio
    output$priDwn <- downloadHandler(
      filename = paste0('prioritization',
                        '',
                        #ifelse(!is.null(rv$inPriSessID), rv$inPriSessID, rv$sessionID),
                        '.zip'),
      content = function(filename) {
        if(!is.null( rv$pritif ) & !is.null( rv$prishp ) ){

          #status("running"); showStartStop(  ); delay(1,{ # actionherestart
          zip_file <- paste0(tempfile(), '_tempPrio.zip')
          print(paste0('Making prioritization temp zip file: ', zip_file))

          #zip_file <- file.path(tempdir(), filename)
          shp_files <- list.files(path = rv$tempFolder,
                                  pattern = rv$inpriSessID, full.names = TRUE)

          if (os == 'Windows'){
            zip(zipfile = zip_file, shp_files, flags = '-r9X')
          } else {

            # the following zip method works for me in linux but substitute with whatever method working in your OS
            zip_command <<- paste("zip -j", zip_file, paste(shp_files, collapse = " "))

            pdebug(devug=devug,sep='\n',pre='\n---- WritePTI\n',
                   'filename', 'zip_file') # _____________ , 'zip_command'

            system(zip_command)
          }

          # showStartStop( FALSE ) ; status("finished") }) # actionhereclose
          # copy the zip file to the file argument
          file.copy(zip_file, filename)
          # remove all the files created
          try(file.remove(zip_file))
        }
      })

    ## Download points
    output$ptsDwn <- downloadHandler(
      filename = paste0('points',
                        #"_",
                        #ifelse(!is.null(rv$inPtsSessID), rv$inPtsSessID, rv$sessionID),
                        '.zip'),
      content = function(filename) {
        if(!is.null( rv$pts) ){
          # rv <- list(tempFolder = '/data/temp/O2023090713414105file522721b3f66/', sessionID = 'O2023090713414105file522721b3f66')
          #filename <- paste0('points_', rv$inPointsSessID , '.zip')
          zip_file <- paste0(tempfile(), '_tempPts.zip')
          #'',
          #file.path(rv$tempFolder ,
          #filename)
          #)
          #zip_file <- file.path(tempdir(), filename)
          print(paste0('Making temp zip file: ', zip_file))

          shp_files <- list.files(path = rv$tempFolder,
                                  pattern = "out_simpts_", full.names = TRUE)
          print(paste0('incluiding: ', paste0(zip_file, collapse = ' ')))


          if (os == 'Windows'){
            zip(zipfile = zip_file, files = paste0(shp_files), flags = '-r9X')
          } else {

            # the following zip method works for me in linux but substitute with whatever method working in your OS
            zip_command <<- paste("zip -j",
                                  zip_file,
                                  paste(shp_files, collapse = " "))

            pdebug(devug=devug,sep='\n',pre='\n---- WritePTS\n',
                   'filename', 'zip_file') # _____________ , 'zip_command'

            system(zip_command)
          }
          # copy the zip file to the file argument
          file.copy(zip_file, filename)
          # remove all the files created
          try(file.remove(zip_file))
        }
      })


    ## Download surface
    output$tifDwn <- downloadHandler(
      filename = paste0('sur_',
                        #ifelse(exists('inSurSessID'), inSurSessID, rv$inSurSessID),
                        ifelse(!is.null(rv$inSurSessID), rv$inSurSessID, rv$sessionID),
                        '.tif'),
      content = function(filename) {
        if(!is.null( rv$tif) ){
          terra::writeRaster(rv$tif_sp,
                             filename=filename,
                             #options="INTERLEAVE=BAND",
                             #format="GTiff",
                             overwrite=TRUE)
        }
      })

    ## Download csv
    output$csvDwn <- downloadHandler(
      filename = paste0('cdmat_',
                        ifelse(!is.null(rv$inDistSessID), rv$inDistSessID, rv$sessionID),
                        # rv$inDistSessID ,
                        '.csv'),
      content = function(filename) {
        if(!is.null( rv$cdm) ){
          write.csv(rv$cdm_sp,
                    file = filename, row.names = FALSE, quote = FALSE)
        }
      })

    ## Download lcc
    output$lccDwn <- downloadHandler(
      filename = paste0('lcc_',
                        ifelse(!is.null(rv$inLccSessID), rv$inLccSessID, rv$sessionID),
                        #rv$inLccSessID ,
                        '.tif'),
      content = function(filename) {
        if(!is.null( rv$lcc) ){
          terra::writeRaster(rv$lcc_sp,
                             filename=filename,
                             #options="INTERLEAVE=BAND",
                             #format="GTiff",
                             overwrite=TRUE)
        }
      })

    ## Download crk
    output$crkDwn <- downloadHandler(
      filename = paste0('crk_',
                        ifelse(!is.null(rv$inCrkSessID), rv$inCrkSessID, rv$sessionID),
                        # rv$inCrkSessID ,
                        '.tif'),
      content = function(filename) {
        if(!is.null( rv$crk) ){
          terra::writeRaster(rv$crk_sp,
                             filename=filename,
                             #options="INTERLEAVE=BAND",
                             #format="GTiff",
                             overwrite=TRUE)
        }
      })

    ## Download edit surface
    output$editifDwn <- downloadHandler(
      filename = paste0('scenarioSurfRes_',
                        ifelse(!is.null(rv$inEdiSessID2), rv$inEdiSessID2, rv$sessionID),
                        # rv$inEdiSessID2 ,
                        '.tif'),
      content = function(filename) {
        if(!is.null( rv$tif) ){
          terra::writeRaster(rv$tif_sp,
                             filename=filename,
                             #options="INTERLEAVE=BAND",
                             #format="GTiff",
                             overwrite=TRUE)
        }
      })
  }

  # Earth Ranger ----

  observeEvent(input$in_er_savedir, {
    if(input$in_er_savedir){
      # Use default path/names
      enable("in_er_localpath")
      enable("in_er_localshp")
      enable("in_er_localtif")
      enable("folderer")
    } else {
      ## define path
      disable("in_er_localpath")
      disable("in_er_localshp")
      disable("in_er_localtif")
      disable("folderer")
    }
  })

  isolate({
    observeEvent(
      input$folderer, {
        volumes <- get_roots() # getVolumes()() # this makes the directory at the base of your computer.
        shinyDirChoose(input, 'folderer', roots=volumes, filetypes=c('', 'tif'))
        inpf <- input$folderer
        #
        if ( 'character' %in% class('inpf') & !is.null( names(inpf) ) ){
          roo <- inpf$root
          paa <- inpf$path
          un <- unlist(paa)
          (roo <- gsub('.+\\(|\\)', '', roo))
          new_wd <- file.path(roo, paste0(paa[paa != ''], collapse = '/'))
          updateTextInput(session, inputId = 'in_er_localpath',
                          value = new_wd, label = 'Local path:',
                          placeholder = 'Local path')
        }
      })
  })


  (observeEvent(input$in_er_go, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart

      # print(input$in_er_server)
      # print(input$in_er_username)
      # print(input$in_er_pwd)
      # print(input$in_er_subject)
      # print(as.character(input$in_er_datestart) != '')
      # print(as.character(input$in_er_dateend))
      # print(input$in_er_localpath)


      if (!dir.exists(tempFolder)) {dir.create(tempFolder)}

      if ( !( input$in_er_server != '' & input$in_er_username != '' &
              input$in_er_pwd != '' & input$in_er_subject != '' &
              as.character(input$in_er_datestart) != '' &
              as.character(input$in_er_dateend)  != '' &
              input$in_er_localpath != '' & input$in_er_localshp != "")
      ){
        shinyalert(html = TRUE, type = "error",
                   title = paste0("Some parameters are missing"),
                   text = paste0(' Please complete the inputs before running the function')
        )

      } else {
        shinyalert(html = TRUE, type = "info",
                   title = paste0("Connecting to Earth Ranger \n Please close this window and wait few seconds")
        )

        if (!dir.exists(input$in_er_localpath)) {
          dir.create(input$in_er_localpath, recursive = TRUE )
        }

        # input <- list( in_er_server = 'https://twiga.pamdas.org',
        #                in_er_username = 'IGonzalez',
        #                in_er_pwd = 'temp12345',
        #                in_er_datestart = '2010-12-16',
        #                in_er_dateend = '2027-12-16',
        #                in_er_subject = 'NAM_test',
        #                in_er_localpath = 'C:/cola/er',
        #                in_er_localshp = 'b1.shp',
        #                in_er_localtif = 'b1.tif',
        #                in_er_dokde= 1,
        #                in_er_resmeters= 10000
        # )

        outshp <- file.path(input$in_er_localpath, input$in_er_localshp)
        if(file.exists(outshp)){
          outshp <- paste0(gsub('.shp$', sessionIDgen(only3 = T), outshp), '.shp')
          shinyalert(html = TRUE, type = "warning",
                     title = "Layer exists",
                     text = paste0(' Point file already exists. Using this one instead: ',
                                   outshp))
        }
        outtif <- 0
        if(input$in_er_dokde){
          outtif <- file.path(input$in_er_localpath, input$in_er_localtif)
          if(file.exists(outtif)){
            outtif <- paste0(gsub('.tif$', sessionIDgen(only3 = T), outshp), '.tif')
            shinyalert(html = TRUE, type = "warning",
                       title = "Layer exists",
                       text = paste0(' KDE raster file already exists. Using this one instead: ',
                                     outtif))
          }
        }

        rv$log <- paste0(rv$log, ' Connecting to ER ... please wait');updateVTEXT(rv$log) # _______

        if( input$in_er_crs == '' ){
          shinyalert(html = TRUE, type = "warning",
                     title = "CRS not defined",
                     text = paste0('The script will estimate a flat projection with the form [326X] or',
                                   ' [327X]. This projection might not be recognized in Google Earth engine',
                                   ' if you plan to use CoLa2. If that happens, use the *_latlon.shp generated',
                                   ' in this function. '))
        }

        er_crs <- 0
        if(!input$in_er_crs == ''){
          er_crs <- crs_df$crs_code[crs_df$label %in% input$in_er_crs]
        }

        cat(' Using ER CRS:', er_crs,  input$er_crs, '\n', sep = '')

        tStartER <- Sys.time()
        earthR <- earthRanger_py(
          # py = "C:/Users/gonza/AppData/Local/r-miniconda/envs/earthranger/python.exe",
          # pyscript = 'N:/My Drive/git/cola/inst/ee/cml_connectER.py',
          server = input$in_er_server,
          username = input$in_er_username,
          pwd = input$in_er_pwd,
          datefrom = as.character(input$in_er_datestart),
          dateto = as.character(input$in_er_dateend),
          subject = input$in_er_subject,
          outtif = outtif,
          crss = er_crs,
          outshp = outshp,
          outshpll = paste0(tools::file_path_sans_ext(outshp), "_latlon.", tools::file_ext(outshp)),
          # outdir = input$in_er_localpath,
          dokde = (input$in_er_dokde & input$in_er_localtif != '' & input$in_er_localpath != ''),
          spatresinmeters = input$in_er_resmeters,

          show_cml = TRUE, show_result = TRUE,
          dry_run = FALSE)

        tElapER <- Sys.time() - tStartER
        textElapER <- paste(round(as.numeric(tElapER), 2), attr(tElapER, 'units'))

        # The function worked.
        cond  <- tryCatch(file.exists(outshp), error = function(e) FALSE)
        cond2 <- tryCatch(file.exists(outtif), error = function(e) FALSE)

        # Worked
        if(cond){
          shinyalert(html = TRUE, type = "success",
                     title = paste0("Earth Ranger connected!"),
                     text = paste0(' Request finished. Check your layers in ', input$in_er_localpath)
          )
          shinyalert(html = TRUE, type = "warning",
                     title = paste0("Is your map empty? Check your projection"),
                     text = paste0('Some projections can not be displayed correctly. ',
                     'If this happens and your map is grey, consider using another projection for be used in this GUI. ',
                     'Please open your layer in a external GIS software to validate your results. The ')
          )

          ## Import layer
          if(input$in_er_loadcola != 'No'){
            ## Import points
            rv$log <- paste0(rv$log, ' Points finised: ',textElapER,' --- DONE');updateVTEXT(rv$log) # _______

            params_txt <- updateParamsTEXT(params_txt = params_txt, pts = TRUE)
            rv$pts <- outshp
            rv$ptsready <- TRUE

            suggestedNewName <- suggestName(rv$layersList, type = 'Points')

            shinyalert(html = TRUE, type = "success",
                       title = paste0("Points created succesfully<br>",
                                      'Layer name: ', suggestedNewName)
            )

            rv$layersList <- funLayersList(df = rv$layersList, tempFolder,
                                           inout = 'out', type =  'Points',
                                           internal =  outshp,
                                           public = suggestedNewName)

            #pdebug(devug=devug,sep='\n',pre='-',"rv$log")

            points_shp <- sf::read_sf(outshp)
            points_shp$sortID <- 1:nrow(points_shp)
            rv$pts_sp <<- points_shp
            rv$pts_sp_gcs <- sf::st_transform(points_shp, crs = sf::st_crs("+proj=longlat +datum=WGS84"))

            if(grepl('Suitability', in_points_ly )){
              lastLLx <-  'Habitat suitability'
            } else if(grepl('Resistance', in_points_ly )){
              lastLLx <- 'Surface resistance'
            }


            ###################
            if(cond2){ # kernels exists
              ## Import raster into CoLa

              ## Load KDE raster as Kernels
              if (input$in_er_loadcola == 'Kernels'){

                suggestedName <- suggestName(rv$layersList, type = input$in_er_loadcola)
                shinyalert(html = TRUE, type = "success",
                           title = paste0("Resistant kernels created succesfully<br>",
                                          'Layer name: ', suggestedName)
                )

                rv$layersList <- funLayersList(
                  df = rv$layersList, tempFolder,
                  inout = 'out', type =  'Kernels',
                  internal = outtif, public = suggestedName)

                updateColaLayersLists(layersList = rv$layersList)

                params_txt <- updateParamsTEXT(params_txt = params_txt, crk = TRUE)

                rv$crkready <- TRUE
                rv$crk <- outtif
                rv$crk_sp <- terra::rast(outtif);
                #rv$crk_rng <- rng_newtif <- range(rv$crk_sp[], na.rm = TRUE)
                rv$crk_rng <- rng_newtif <- getMnMx(rv$crk_sp)
                lastLLx <- 'Kernels'
              } else {
                ## Load KDE raster as Suitability
                suggestedNewName <- suggestName(rv$layersList, type = 'Suitability')

                shinyalert(html = TRUE, type = "success",
                           title = paste0("Surface resistance loaded succesfully<br>",
                                          'Layer name: ', suggestedNewName)
                )

                rv$layersList <- funLayersList(df = rv$layersList, tempFolder,
                                               inout = 'in', type =  'Suitability',
                                               internal = outtif, public = suggestedNewName)

                updateColaLayersLists(layersList = rv$layersList)

                params_txt <- updateParamsTEXT(params_txt = params_txt, hs = TRUE)
                rv$hs <- outtif
                rv$hsready <- TRUE

                pdebug(devug=devug,sep='\n',pre='-',"tempFolder","inSurSessID",
                       "rv$inSurSessID", "newtifPath")

                rv$log <- paste0(rv$log, '--- DONE')
                updateVTEXT(rv$log)

                rv$hs_sp <- terra::rast(rv$hs)
                rv$hs_rng <- rng_newtif <- getMnMx(rv$hs)

                updateTextInput(session, inputId = "in_sur_3",
                                value = max(rv$hs_rng[1], 0, na.rm = TRUE))
                updateTextInput(session, inputId = "in_sur_4", value = rv$hs_rng[2])

                rv$hs_pal <- hsPal <<- leaflet::colorNumeric(palette = "magma", reverse = TRUE,
                                                             domain = rng_newtif, na.color = "transparent")

                makeLL(lastLL = "Habitat suitability")
              }
            }
            updateColaLayersLists(layersList = rv$layersList)
          }
          makeLL(lastLL = lastLLx)

        } else {
          # No worked
          shinyalert(html = TRUE, type = "error",
                     title = paste0("Earth Ranger not connected"),
                     text = paste0(earthR)
          )

          rv$log <- paste0(rv$log, ' --- Error creating points');updateVTEXT(rv$log) # _______
          shinyalert(html = TRUE, type = "error",
                     title = paste0("Points no generated"),
                     text = earthR$log)
          lastLLx <- NULL

        }
      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })) # end isolate

  # EE server ------
  # Enables EE tab ony if is installed and not a server or debug mode
  output$tabee <- renderMenu({
    #print(rv$eecola)
    #print('rv$eecola == 1')
    if(rv$eecola |  COLA_DEBUG){ # & (!COLA_SERVER | COLA_DEBUG)
      #print( ' rv$eecola == 1 ')
      menuItem("GEE Suitability", tabName = "tabee", icon = icon("map")
      )
    }
  })


  # Enables EE tab
  output$taber <- renderMenu({
    #print(rv$eecola)
    #print('rv$eecola == 1')
    if(rv$eecola){
      #print( ' rv$eecola == 1 ')
      menuItem("Earth Ranger points", tabName = "taber", icon = icon("paw")
      )
    }
  })

  observeEvent(input$in_eefull_source ,{
    if (input$in_eefull_source == 'modis'){
      enable('in_eefull_goexp')
      enable('in_eefull_gogap')
      enable('in_eefull_gomet')
    } else {
      disable('in_eefull_goexp')
      disable('in_eefull_gogap')
      disable('in_eefull_gomet')
    }
  })

  # SRV EE connects ---------
  (observeEvent(input$in_ee_connect, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart

      if (!dir.exists(tempFolder)) {dir.create(tempFolder)}

      (py <- cola::adaptFilePath(Sys.getenv("COLA_PYTHON_PATH")))
      # (py <- 'C:/Users/gonza/AppData/Local/r-miniconda/envs/cola/python.exe')
      # (ee_scr_path <- system.file(package = 'cola', 'sat_ts_fusion'))
      (ee_scr_path <- system.file(package = 'cola', 'ee'))
      (ee_scr <- system.file(package = 'cola', 'ee/cml_connectEE.py'))


      if (!file.exists(ee_scr)){
        shinyalert(html = TRUE, type = "error",
                   title = paste0("Script not found"),
                   text = paste0(' Files for this task not found<br>')
        )

      } else {

        shinyalert(html = TRUE, type = "info",
                   title = paste0("Connecting to Earth Engine \n Please close this window and wait few seconds")
        )

        # param1 = sys.argv[1] # project name
        # param2 = sys.argv[2] # shapefile path
        # param3 = sys.argv[3] # ee asset
        # <- <- list(in_ee_project = 'gonzalezivan')

        cmdee <- paste0(py, ' ',
                        cola::quotepath(file.path(ee_scr_path,'cml_connectEE.py'))
                        , ' ',
                        input$in_ee_project, ' ',
                        tempFolder, ' ')
        #cmdee <- '/home/shiny/.local/share/r-miniconda/envs/cola/bin/python /srv/shiny-server/cola2/in_ee_connect.py gonzalezivan /data/cola/colaXGY2026030209460105 2>&1'
        # cmdee <- 'C:/Users/gonza/AppData/Local/r-miniconda/envs/cola/python.exe C:/cola/cola2/cml_connectEE.py gonzalezivan C:/cola/colaIJD2026030509435605/ 2>&1'

        cat(' ==== START ', paste(rep('=', 40), collapse = ''), '\n')
        cat(' Cola2: Connecting to EE\n')
        cat(cmdee, '\n')

        intCMD <- tryCatch(
          #capture.output(
          system( cmdee , ignore.stdout = FALSE,
                  ignore.stderr = FALSE,
                  intern = TRUE)
          #)
          ,
          error = function(e) e$message)

        cat('\n',intCMD[intCMD != ''], sep = '\n')

        cond <- !any(grep('ERROR', intCMD))

        if(cond){
          output$box1 <- shinydashboard::renderValueBox({
            valueBox(width = 12, "Connected", "EE ready", icon = icon("thumbs-up", lib = "glyphicon"),
                     color = "green"
            )
          })

          # tempFolder <- 'C:/cola/colaWTG2026111216323005/'
          eecsvOK <- FALSE
          eecsvOK <- tryCatch({
            gee_assets <- read.csv(file.path(tempFolder, 'gee_assets_inventory.csv'));
            gee_tasks <- read.csv(file.path(tempFolder, 'gee_tasks_eecu.csv'));
            gee_usage <- read.csv(file.path(tempFolder, 'gee_eecu_monthly_summary.csv'));
            eecsvOK <- TRUE
          }, error = function(e)  FALSE)

          if( eecsvOK ) {
            gee_assets$ID <- 1:nrow(gee_assets)
            output$out_ee_userfiles <- DT::renderDataTable(
              datatable(gee_assets[, c('ID', 'Type', 'Name')], editable = T,
                        options = list(
                          paging =TRUE ,
                          pageLength = 50 # nrow(rv$data)
                        ) )
            )

            consumption <- paste0( tail(gee_usage$Month,1), ': ',
                                   round(tail(gee_usage$eecu,1)), ' seconds')
            output$vout_eeinfo <- renderText({isolate(consumption)})
          }

          cat(' ==== END ', paste(rep('=',40), collapse = ''), '\n')
          shinyalert(html = TRUE, type = "success",
                     title = paste0("Earth engine connected!"),
                     text = paste0(input$in_ee_project, ' project found.',
                                   ' Check EE available assets, tasks and EECU summary CSV files in ',
                                   ' the session folder \n', tempFolder)
          )

        } else {
          shinyalert(html = TRUE, type = "error",
                     title = paste0("Earth engine not connected"),
                     text = paste0(intCMD)
          )
        }

      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })) # end isolate

  output$box1 <-  shinydashboard::renderValueBox({
    valueBox( "Disconnected", 'EE not ready',
              icon = icon("xmark", lib = "glyphicon"),
              # icon = icon("thumbs-up", lib = "glyphicon")
              # https://fontawesome.com/search?q=edit&o=r&m=free
              color = "red"
    )
  })


  # SRV EE upload  ------

  isolate(observeEvent(input$ee_fcupload, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      if (!dir.exists(tempFolder)) {dir.create(tempFolder)}

      (py <- Sys.getenv("COLA_PYTHON_PATH"))
      (ee_scr_path <- system.file(package = 'cola', 'ee'))
      if(ee_scr_path == ''){
        (ee_scr_path <- ('C:/Users/gonza/AppData/Local/R/win-library/4.5/cola/sat_ts_fusion'))
      }

      if (input$ee_eeptspath == ''){
        shinyalert(html = TRUE, type = "error",
                   title = paste0("No EE path provided"),
                   text = paste0(' Write your the feature EE path to be saved. Something like "projects/USERHERE/assets/MYFOLDER/MYLAYER')
        )
      } else{ # No empty username

        if (!file.exists(ee_scr_path) ){
          shinyalert(html = TRUE, type = "error",
                     title = paste0("No EE scripts found in CoLa installation"),
                     text = paste0(' Try reinstalling CoLa to ensure the proper availability of EE scripts')
          )
        } else { ## scirpts founded

          ## Check local files
          files2upload <- input$ee_localfile
          # cat(' ee_localfile : \n')
          # print(input$ee_localfile)
          #
          # cat(' files2upload : \n')
          # print(files2upload)

          if(sum(grepl('.csv$|.shp$', files2upload)) >= 2){
            shinyalert(html = TRUE, type = "error",
                       title = paste0("Multiple spatial files detected. Use either SHP or CSV, but no both"),
                       text = paste0(' You provided: ', paste(files2upload, collapse = ','))
            )
          } else if (!any(grep('.csv$|.shp$', files2upload))) {
            shinyalert(html = TRUE, type = "error",
                       title = paste0(" You provided no valid spatial files. Upload either SHP or CSV, but no both"),
                       text = paste0(' You provided: ', paste(files2upload, collapse = ','))
            )
          } else { # One real valid spatial file to upload
            file2upload <- grep('.csv$|.shp$', files2upload, value = TRUE)

            shinyalert(html = TRUE, type = "info",
                       title = paste0("Submitting the task"),
                       text = paste0(' Please wait meanwhile the task is submitted.Check thr R and Google Earth Engine console.')
            )
            # param1 = sys.argv[1] # project name
            # param2 = sys.argv[2] # shapefile path
            # param3 = sys.argv[3] # ee asset

            # input <- list(in_ee_project = 'gonzalezivan', local_file = 'C:/cola/Anoa/Anoa_present_ardianti.shp', ee_pts = 'cola/anoa')

            #          name size      type                                                                          datapath
            # 1 amazon1.dbf   77      C:\\Users\\gonza\\AppData\\Local\\Temp\\Rtmp4O0IRd/7735083a0aeddacdcb791dec/0.dbf
            # 2 amazon1.prj  411      C:\\Users\\gonza\\AppData\\Local\\Temp\\Rtmp4O0IRd/7735083a0aeddacdcb791dec/1.prj
            # 3 amazon1.shp  128      C:\\Users\\gonza\\AppData\\Local\\Temp\\Rtmp4O0IRd/7735083a0aeddacdcb791dec/2.shp
            # 4 amazon1.shx  108      C:\\Users\\gonza\\AppData\\Local\\Temp\\Rtmp4O0IRd/7735083a0aeddacdcb791dec/3.shx

            intCMD <-  localPoints2ee_py(
              ee_project = input$in_ee_project,
              point_path = cola::adaptFilePath(file2upload),
              ee_layer = input$ee_eeptspath,
              num_abs = input$ee_numabs,
              # presence_col = NULL,
              # block_size = NULL,
              abs_meth = input$ee_absmet,
            )

            # cmdee <- paste(cola::adaptFilePath(py),
            #                 cola::adaptFilePath(system.file(package = 'cola', 'ee/cml_uploadFeature.py')),
            #                 #cola::quotepath('N:/My Drive/git/cola/inst/ee/cml_uploadFeature.py'), ' ',
            #                 #ee_scr_path,'/cml_uploadFeature.py ',
            #                 '--ee_project', input$in_ee_project,
            #                 '--point_path', cola::adaptFilePath(file2upload),
            #                 '--ee_layer', input$ee_eeptspath,
            #                '--number_abs', input$ee_numabs
            #                # , '--abs_method'
            #                # , '--block_size 1000' #'  2>&1'
            # )

            # cat(' CMD Uploading points EE:\n')
            # cat(cmdee,  '\n')
            #
            # intCMD <- tryCatch(
            #   capture.output(
            #     system( cmdee , ignore.stdout = FALSE,
            #             ignore.stderr = FALSE, intern = TRUE)),
            #   error = function(e) e$message)
            #
            # cat(intCMD, sep = '\n')
            #
            # cond <- !any(grep('ERR', intCMD))

            if(cond){
              taskid <- grep('Upload submitted', intCMD, value = TRUE)

              shinyalert(html = TRUE, type = "info",
                         title = paste0("Task submitted"),
                         text = paste0(' Task submitted to Earth Engine. Please check your earth engine console <br>', taskid,
                                       'The next assets will be created: <br>',
                                       input$ee_eeptspath, '<br>',
                                       input$ee_eeptspath, '_box'
                         )
              )

            } else {
              shinyalert(html = TRUE, type = "error",
                         title = paste0("Task  not submitted"),
                         text = paste0(intCMD)
              )
            }
          }
          #  ee.Authenticate()
          # ee.Initialize(project='gonzalezivan')
          #
        }
      }

      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  }
  ))

  observeEvent(
    input$filein, {
      shinyjs::enable('ee_fcupload')
      volumes <- get_roots() # getVolumes()() # this makes the directory at the base of your computer.
      shinyFileChoose(input, "filein", roots = volumes, session = session,
                      filetypes = c('shp', 'gpkg', 'csv'))
      inpf <- input$filein
      # print(0)
      # print(inpf)
      # print(1)
      # print( class('inpf') )
      # print(2)
      # print( names(inpf) )
      # print(3)

      # Display selected file path
      if ( ! 'root' %in%  names(inpf) ) {

        # if (  'character' %in% class('inpf') & !is.null( names(inpf) )) {
        # print("No file selected")
      } else {
        #input$file
        # print("File selected")
        #print(inpf)
        newfile <- as.character(unname(parseFilePaths(volumes, inpf)$datapath))
        updateTextInput(
          session, inputId = 'ee_localfile',
          value = newfile,
          label = 'Local file path:',
          placeholder = 'Local file path')

        # print('newfile')
        # print(newfile)

        if( file.exists(newfile) ){ #
          # print(4)
          lf <- newfile
          # lf <- 'C:/cola/anoa_rand_abs_101.shp'
          # lf <- 'C:/cola/anoa/anoa_presabs_202_year.shp'
          vectt <- sf::read_sf(lf)
          vectt <- st_cast(vectt, "POINT")

          vectt <<- st_transform(vectt, crs = 4326)
          extent_poly <<- st_as_sfc(st_bbox(vectt))
          if(!is.null(input$ee_buffabsloc)) {
            if(input$ee_buffabsloc != 0) {
              # distt <- input$ee_buffabsloc
              # distt <- 1
              sf_use_s2(FALSE)
              extent_poly <- sf::st_buffer(
                extent_poly,
                dist = input$ee_buffabsloc)
            }
          }

          if( any(grepl('pres', colnames(vectt) )) ){
            coname <- grep('pres', colnames(vectt), value = TRUE)[1]
          } else {
            if( any(grepl('pre', colnames(vectt))) ){
              coname <- grep('pre', colnames(vectt), value = TRUE)[1]
            } else {

              numcol <- sapply(vectt, function(x){
                if ('numeric' %in% class(x)){
                  if (all(c(0, 1) %in% unique(x))){
                    TRUE
                  } else { FALSE }
                } else { FALSE }
              })

              if (any(numcol)){
                coname <- names(numcol)[numcol][1]
              } else {
                coname <- 'one'
                vectt$one <- 1
              }
            }
          }
          colcol <- c('darkred', 'darkblue')[ unlist(st_drop_geometry(vectt[, c(coname)] )) + 1]

          output$ll_map_eeu <- leaflet::renderLeaflet({
            leaflet() %>%
              addTiles() %>%
              # addMeasure(primaryLengthUnit = "meters") %>%
              addCircleMarkers(data = vectt, radius = 1,
                               color = colcol) %>%
              # addCircleMarkers(data = rv$pts_sp_gcs, #label = ~sortID, # group = 'Points', radius = 5)
              addPolygons(data = extent_poly, layerId = 'buf', color = 'red')
          })
        }
      }
    })

  # Update ee map buffer in degrees
  observeEvent(input$ee_buffabsloc, {

    if(is.numeric(input$ee_buffabsloc)) {
      if(input$ee_buffabsloc != 0) {
        # distt <- input$ee_buffabsloc
        # distt <- 1
        sf_use_s2(FALSE)
        extent_poly <- sf::st_buffer(
          extent_poly,
          dist = input$ee_buffabsloc)

        leafletProxy("ll_map_eeu", session) %>%
          removeShape("buf") %>%
          addPolygons(data = extent_poly,
                      layerId = 'buf', color = 'red')
      }
    }
  })

  observeEvent(input$ee_localfile, {
    shinyjs::enable('ee_fcupload')
      # input <- list(ee_localfile = 'C:/cola/earthranger/s.csv, EPSG:32733')

    spatLayer <- input$ee_localfile
    crslayer <- NULL
    # if value CSV
    if ( any( grep('\\.csv,', gsub(' ', '', input$ee_localfile)) ) ){
      layerinfo <- strsplit(gsub(' ', '', input$ee_localfile), ',')[[1]]
      spatLayer <- layerinfo[1]
      crslayer <- layerinfo[2]
    }

    if( file.exists(spatLayer)){

      initLayers <- tryCatch(st_layers(spatLayer), error = function(e) {data.frame(name = 'NA')})
      # input <- list(ee_localfile = 'C:/cola/earthranger/s.shp')
      fiveRows <- tryCatch(read_sf(spatLayer,
                          query = paste0("SELECT * FROM ",initLayers$name," LIMIT 10")),
                          error = function(e) NULL)

      if(is.null(fiveRows)){
        shinyalert(
          html = TRUE, type = "error",
          title = paste0("Can't open the layer"),
          text = paste0("Check if this a valid point layer, and try a different file:\n",
                        input$ee_localfile))

      } else {
        binCols <- apply(fiveRows, 2, function(x)
          all(x %in% c(0, 1))
          )

        selCols <- colnames(fiveRows)[binCols]
        if(length(selCols) == 0){
          selCols <- c('preabs (to create)' = 'preabs')
        }

        updateSelectizeInput(session, inputId = 'ee_preabsfield',
                             choices = selCols,
                             selected = selCols[1], server = TRUE)
      }

    }
  })

  # SRV EE export -----
  # folder Extraction button
  isolate({
    observeEvent(
      input$folderext, {
        volumes <- get_roots() # getVolumes()() # this makes the directory at the base of your computer.
        shinyDirChoose(input, 'folderext', roots=volumes, filetypes=c('', 'xyz'))
        inpf <- input$folderext
        #
        if ( 'character' %in% class('inpf') & !is.null( names(inpf) ) ){
          roo <- inpf$root
          paa <- inpf$path
          un <- unlist(paa)
          (roo <- gsub('.+\\(|\\)', '', roo))
          new_wd <- file.path(roo, paste0(paa[paa != ''], collapse = '/'))
          updateTextInput(session, inputId = 'in_eeext_localpath',
                          value = new_wd, label = 'Local path:',
                          placeholder = 'Local path')
        }
      })
  })


  # Full
  observeEvent( input$in_eeexp_gomodis, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart

      if ( all(input$in_ee_project != '' & input$in_eeexp_label  != '' & input$in_eeexp_targetyear != '' & input$in_eeexp_maxconc  != '' &
               input$in_eeexp_gap  != '' & input$in_eeexp_yy[1] != '' & input$in_eeexp_yy[2] != '' & input$in_eeexp_crs != '' &
               input$in_eeexp_scale != '' & input$in_eeexp_tiles != '' & input$in_eeexp_aoi != '' & input$in_eeexp_eepath != '') ) {

        if (!input$in_eeexp_checkbox){
          # Full Run
          shinyalert(
            html = TRUE, type = "info",
            title = paste0("Task submmited. Full MODIS extraction. Please wait."),
            text = paste0("Wait for results in your R console and Earth Engine app.",
                          " Don't close R until you see a Finish message"))
        }

        cmdd <- sdm_modis_export_py(
          run_mode = 'full', # test
          stage = 'export_annual', # 'export_annual', 'gap_fill', 'reduce_to_metrics'
          ee_project = input$in_ee_project, species = input$in_eeexp_label,
          gee_assets = input$in_eeexp_eepath, # result folder
          range_asset = input$in_eeexp_aoi, # aoi
          target_year = input$in_eeexp_targetyear, gap_years = input$in_eeexp_gap,
          min_year = input$in_eeexp_yy[1], max_year = input$in_eeexp_yy[2],
          crs = input$in_eeexp_crs, scale = input$in_eeexp_scale,
          tile_degrees = input$in_eeexp_tiles, max_concurrent = input$in_eeexp_maxconc,
          show_cml = TRUE, show_result = TRUE, dry_run = input$in_eeexp_checkbox)

        if (input$in_eeexp_checkbox){
          # only code
          shinyalert(html = TRUE, type = "info",
                     title = paste0("Run this code in your console:"),
                     text = paste0(cmdd$cmd))
        } else {
          # Full Run
          logid <- sessionIDgen(letter = FALSE)
          write.table( c(cmdd$cmd , cmdd$log),
                       file = paste0(tempFolder, '/cola2EE_A-MODISexp_', logid, '.txt'))
          shinyalert(
            html = TRUE, type = "success",
            title = paste0("Task finished. Check the results in your R console",
                           " and Earth Engine app."),
            text = paste0(cmdd$cmd))
        }
      } else {
        # Incomplete params
        shinyalert(html = TRUE, type = "error",
                   title = paste0("Complete the parameters. Some are missing"),
                   text = paste0(''))
      }

      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })

  ## Test
  observeEvent( input$in_eeexp_gomodistest, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      if ( all(input$in_ee_project != '' & input$in_eeexp_label  != '' & input$in_eeexp_targetyear != '' & input$in_eeexp_maxconc  != '' &
               input$in_eeexp_gap  != '' & input$in_eeexp_yy[1] != '' & input$in_eeexp_yy[2] != '' & input$in_eeexp_crs != '' &
               input$in_eeexp_scale != '' & input$in_eeexp_tiles != '' & input$in_eeexp_aoi != '' & input$in_eeexp_eepath != '') ) {

        if (!input$in_eeexp_checkbox){
          # Full Run
          shinyalert(
            html = TRUE, type = "info",
            title = paste0("Task submmited. Full MODIS extraction. Please wait."),
            text = paste0("Wait for results in your R console and Earth Engine app.",
                          " Don't close R until you see a Finish message"))
        }

        cmdd <- sdm_modis_export_py(
          run_mode = 'test', # test
          stage = 'export_annual', # 'export_annual', 'gap_fill', 'reduce_to_metrics'
          ee_project = input$in_ee_project, species = input$in_eeexp_label,
          range_asset = input$in_eeexp_aoi,
          gee_assets = input$in_eeexp_eepath,
          target_year = input$in_eeexp_targetyear, gap_years = input$in_eeexp_gap,
          min_year = input$in_eeexp_yy[1], max_year = input$in_eeexp_yy[2],
          crs = input$in_eeexp_crs, scale = input$in_eeexp_scale,
          tile_degrees = input$in_eeexp_tiles, max_concurrent = input$in_eeexp_maxconc,
          show_cml = TRUE, show_result = TRUE, dry_run = input$in_eeexp_checkbox)

        if (input$in_eeexp_checkbox){
          # only code
          shinyalert(html = TRUE, type = "info",
                     title = paste0("Run this code in your console:"),
                     text = paste0(cmdd$cmd))
        } else {
          # Full Run
          logid <- sessionIDgen(letter = FALSE)
          write.table( c(cmdd$cmd , cmdd$log),
                       file = paste0(tempFolder, '/cola2EE_A-MODISexp_', logid, '_test.txt'))
          shinyalert(
            html = TRUE, type = "success",
            title = paste0("Task finished. Check the results in your R console",
                           " and Earth Engine app."),
            text = paste0(cmdd$cmd))
        }
      } else {
        # Incomplete params
        shinyalert(html = TRUE, type = "error",
                   title = paste0("Complete the parameters. Some are missing"),
                   text = paste0(''))
      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })

  ## GAP
  # Full
  observeEvent( input$in_eeexp_gogaps, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      if ( all(input$in_ee_project != '' & input$in_eeexp_label  != '' & input$in_eeexp_targetyear != '' & input$in_eeexp_maxconc  != '' &
               input$in_eeexp_gap  != '' & input$in_eeexp_yy[1] != '' & input$in_eeexp_yy[2] != '' & input$in_eeexp_crs != '' &
               input$in_eeexp_scale != '' & input$in_eeexp_tiles != '' & input$in_eeexp_aoi != '' & input$in_eeexp_eepath != '') ) {

        if (!input$in_eeexp_checkbox){
          # Full Run
          shinyalert(
            html = TRUE, type = "info",
            title = paste0("Task submmited. Full MODIS extraction. Please wait."),
            text = paste0("Wait for results in your R console and Earth Engine app.",
                          " Don't close R until you see a Finish message"))
        }

        cmdd <- sdm_modis_export_py(
          run_mode = 'full', # test
          stage = 'gap_fill', # 'export_annual', 'gap_fill', 'reduce_to_metrics'
          ee_project = input$in_ee_project, species = input$in_eeexp_label,
          gee_assets = input$in_eeexp_eepath, range_asset = input$in_eeexp_aoi,
          target_year = input$in_eeexp_targetyear, gap_years = input$in_eeexp_gap,
          min_year = input$in_eeexp_yy[1], max_year = input$in_eeexp_yy[2],
          crs = input$in_eeexp_crs, scale = input$in_eeexp_scale,
          tile_degrees = input$in_eeexp_tiles, max_concurrent = input$in_eeexp_maxconc,
          show_cml = TRUE, show_result = TRUE, dry_run = input$in_eeexp_checkbox)

        if (input$in_eeexp_checkbox){
          # only code
          shinyalert(html = TRUE, type = "info",
                     title = paste0("Run this code in your console:"),
                     text = paste0(cmdd$cmd))
        } else {
          # Full Run
          logid <- sessionIDgen(letter = FALSE)
          write.table( c(cmdd$cmd ,  cmdd$log),
                       file = paste0(tempFolder, '/cola2EE_B-MODISgap_', logid, '.txt'))
          shinyalert(
            html = TRUE, type = "success",
            title = paste0("Task finished. Check the results in your R console",
                           " and Earth Engine app."),
            text = paste0(cmdd$cmd))
        }
      } else {
        # Incomplete params
        shinyalert(html = TRUE, type = "error",
                   title = paste0("Complete the parameters. Some are missing"),
                   text = paste0(''))
      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })

  ## Test
  observeEvent( input$in_eeexp_gogaptest, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      if ( all(input$in_ee_project != '' & input$in_eeexp_label  != '' & input$in_eeexp_targetyear != '' & input$in_eeexp_maxconc  != '' &
               input$in_eeexp_gap  != '' & input$in_eeexp_yy[1] != '' & input$in_eeexp_yy[2] != '' & input$in_eeexp_crs != '' &
               input$in_eeexp_scale != '' & input$in_eeexp_tiles != '' & input$in_eeexp_aoi != '' & input$in_eeexp_eepath != '') ) {

        if (!input$in_eeexp_checkbox){
          # Full Run
          shinyalert(
            html = TRUE, type = "info",
            title = paste0("Task submmited. Full MODIS extraction. Please wait."),
            text = paste0("Wait for results in your R console and Earth Engine app.",
                          " Don't close R until you see a Finish message"))
        }

        cmdd <- sdm_modis_export_py(
          run_mode = 'test', # test
          stage = 'gap_fill', # 'export_annual', 'gap_fill', 'reduce_to_metrics'
          ee_project = input$in_ee_project, species = input$in_eeexp_label,
          gee_assets = input$in_eeexp_eepath, range_asset = input$in_eeexp_aoi,
          target_year = input$in_eeexp_targetyear, gap_years = input$in_eeexp_gap,
          min_year = input$in_eeexp_yy[1], max_year = input$in_eeexp_yy[2],
          crs = input$in_eeexp_crs, scale = input$in_eeexp_scale,
          tile_degrees = input$in_eeexp_tiles, max_concurrent = input$in_eeexp_maxconc,
          show_cml = TRUE, show_result = TRUE, dry_run = input$in_eeexp_checkbox)

        if (input$in_eeexp_checkbox){
          # only code
          shinyalert(html = TRUE, type = "info",
                     title = paste0("Run this code in your console:"),
                     text = paste0(cmdd$cmd))
        } else {
          # Full Run
          logid <- sessionIDgen(letter = FALSE)
          write.table( c(cmdd$cmd ,  cmdd$log),
                       file = paste0(tempFolder, '/cola2EE_B-MODISgap_', logid, '_test.txt'))
          shinyalert(
            html = TRUE, type = "success",
            title = paste0("Task finished. Check the results in your R console",
                           " and Earth Engine app."),
            text = paste0(cmdd$cmd))
        }
      } else {
        # Incomplete params
        shinyalert(html = TRUE, type = "error",
                   title = paste0("Complete the parameters. Some are missing"),
                   text = paste0(''))
      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })

  ## Metrics

  # Full
  observeEvent( input$in_eeexp_gometrics, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      if ( all(input$in_ee_project != '' & input$in_eeexp_label  != '' & input$in_eeexp_targetyear != '' & input$in_eeexp_maxconc  != '' &
               input$in_eeexp_gap  != '' & input$in_eeexp_yy[1] != '' & input$in_eeexp_yy[2] != '' & input$in_eeexp_crs != '' &
               input$in_eeexp_scale != '' & input$in_eeexp_tiles != '' & input$in_eeexp_aoi != '' & input$in_eeexp_eepath != '') ) {

        if (!input$in_eeexp_checkbox){
          # Full Run
          shinyalert(
            html = TRUE, type = "info",
            title = paste0("Task submmited. Full MODIS extraction. Please wait."),
            text = paste0("Wait for results in your R console and Earth Engine app.",
                          " Don't close R until you see a Finish message"))
        }

        cmdd <- sdm_modis_export_py(
          run_mode = 'full', # test
          stage = 'reduce_to_metrics', # 'export_annual', 'gap_fill', 'reduce_to_metrics'
          ee_project = input$in_ee_project, species = input$in_eeexp_label,
          gee_assets = input$in_eeexp_eepath, range_asset = input$in_eeexp_aoi,
          target_year = input$in_eeexp_targetyear, gap_years = input$in_eeexp_gap,
          min_year = input$in_eeexp_yy[1], max_year = input$in_eeexp_yy[2],
          crs = input$in_eeexp_crs, scale = input$in_eeexp_scale,
          tile_degrees = input$in_eeexp_tiles, max_concurrent = input$in_eeexp_maxconc,
          show_cml = TRUE, show_result = TRUE, dry_run = input$in_eeexp_checkbox)

        if (input$in_eeexp_checkbox){
          # only code
          shinyalert(html = TRUE, type = "info",
                     title = paste0("Run this code in your console:"),
                     text = paste0(cmdd$cmd))
        } else {
          # Full Run
          logid <- sessionIDgen(letter = FALSE)
          write.table( c(cmdd$cmd , cmdd$log),
                       file = paste0(tempFolder, '/cola2EE_C-MODISmet_', logid, '.txt'))
          shinyalert(
            html = TRUE, type = "success",
            title = paste0("Task finished. Check the results in your R console",
                           " and Earth Engine app."),
            text = paste0(cmdd$cmd))
        }
      } else {
        # Incomplete params
        shinyalert(html = TRUE, type = "error",
                   title = paste0("Complete the parameters. Some are missing"),
                   text = paste0(''))
      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })

  ## Test
  observeEvent( input$in_eeexp_gometricstest, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      if ( all(input$in_ee_project != '' & input$in_eeexp_label  != '' & input$in_eeexp_targetyear != '' & input$in_eeexp_maxconc  != '' &
               input$in_eeexp_gap  != '' & input$in_eeexp_yy[1] != '' & input$in_eeexp_yy[2] != '' & input$in_eeexp_crs != '' &
               input$in_eeexp_scale != '' & input$in_eeexp_tiles != '' & input$in_eeexp_aoi != '' & input$in_eeexp_eepath != '') ) {

        if (!input$in_eeexp_checkbox){
          # Full Run
          shinyalert(
            html = TRUE, type = "info",
            title = paste0("Task submmited. Full MODIS extraction. Please wait."),
            text = paste0("Wait for results in your R console and Earth Engine app.",
                          " Don't close R until you see a Finish message"))
        }

        cmdd <- sdm_modis_export_py(
          run_mode = 'test', # test
          stage = 'reduce_to_metrics', # 'export_annual', 'gap_fill', 'reduce_to_metrics'
          ee_project = input$in_ee_project, species = input$in_eeexp_label,
          gee_assets = input$in_eeexp_eepath, range_asset = input$in_eeexp_aoi,
          target_year = input$in_eeexp_targetyear, gap_years = input$in_eeexp_gap,
          min_year = input$in_eeexp_yy[1], max_year = input$in_eeexp_yy[2],
          crs = input$in_eeexp_crs, scale = input$in_eeexp_scale,
          tile_degrees = input$in_eeexp_tiles, max_concurrent = input$in_eeexp_maxconc,
          show_cml = TRUE, show_result = TRUE, dry_run = input$in_eeexp_checkbox)

        if (input$in_eeexp_checkbox){
          # only code
          shinyalert(html = TRUE, type = "info",
                     title = paste0("Run this code in your console:"),
                     text = paste0(cmdd$cmd))
        } else {
          # Full Run
          logid <- sessionIDgen(letter = FALSE)
          write.table( c(cmdd$cmd , cmdd$log),
                       file = paste0(tempFolder, '/cola2EE_C-MODISmet_', logid, '_test.txt'))
          shinyalert(
            html = TRUE, type = "success",
            title = paste0("Task finished. Check the results in your R console",
                           " and Earth Engine app."),
            text = paste0(cmdd$cmd))
        }
      } else {
        # Incomplete params
        shinyalert(html = TRUE, type = "error",
                   title = paste0("Complete the parameters. Some are missing"),
                   text = paste0(''))
      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })

  # SRV EE extract -----

  observeEvent( input$in_eeext_go, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      if ( all(input$in_ee_project != '' & input$in_eeext_label  != '' & input$in_eeext_geepath != '' &
               input$in_eeext_occasset  != '' &
               input$in_eeext_colname  != '' & input$in_eeext_modelid != '' & input$in_eeext_localpath != '' ) ) {

        if (!input$in_eeext_checkbox){
          # Full Run
          shinyalert(
            html = TRUE, type = "info",
            title = paste0("Task submmited. Full MODIS extraction. Please wait."),
            text = paste0("Wait for results in your R console and Earth Engine app.",
                          " Don't close R until you see a Finish message"))
        }
        # Sys.sleep(5)
        #
        # cat('1', input$in_ee_project, '\n2',
        #   input$in_eeext_label,'\n3',
        #   input$in_eeext_geepath,'\n4',
        #   input$in_eeext_occasset,'\n5',
        #   input$in_eeext_colname,'\n6',
        #   input$in_eeext_modelid,'\n7',
        #   input$in_eeext_localpath,'\n8',
        #   tolower(input$in_eeext_mode),'\n9',
        #   input$in_eeext_batchyear,'\n10',
        #   input$in_eeext_batchnum,'\n11',
        #   input$in_eeext_batchsize,'\n12',
        #   input$in_eeext_yy[1],'\n13',
        #   input$in_eeext_yy[2],'\n14',
        #   input$in_eeext_maxconc,'\n15',
        #   input$in_eeext_gap,'\n16',
        #   input$in_eeext_scale,'\n17',
        #   input$in_eeext_pbuffer,'\n18',
        #   input$in_eeext_checkbox, '\n19')

        cmdd <- sdm_extract_py(
          ee_project = input$in_ee_project,
          species = input$in_eeext_label,
          gee_assets = input$in_eeext_geepath,
          occurrence_asset = input$in_eeext_occasset,
          column_train = input$in_eeext_colname,
          model_id = input$in_eeext_modelid,
          working_dir = input$in_eeext_localpath,
          run_mode = tolower(input$in_eeext_mode),
          batch_year = input$in_eeext_batchyear,
          batch_num = input$in_eeext_batchnum,
          batch_size = input$in_eeext_batchsize,
          predictor_source = input$in_eefull_source,
          max_concurrent = input$in_eeext_maxconc,
          gap_years = input$in_eeext_gap,
          target_scale = input$in_eeext_scale,
          # point_buffer = input$in_eeext_pbuffer,

          show_cml = TRUE, show_result = TRUE,
          dry_run = input$in_eeext_checkbox)

        if (input$in_eeext_checkbox){
          # only code
          shinyalert(html = TRUE, type = "info",
                     title = paste0("Run this code in your console:"),
                     text = paste0(cmdd$cmd))
        } else {
          # Full Run
          logid <- sessionIDgen(letter = FALSE)
          write.table( c(cmdd$cmd , cmdd$log),
                       file = paste0(tempFolder, '/cola2EE_D-MODISext_', logid, '.txt'))
          shinyalert(
            html = TRUE, type = "success",
            title = paste0("Task finished. Check the results in your R console",
                           " and Earth Engine app."),
            text = paste0(cmdd$cmd))
        }
      } else {
        # Incomplete params
        shinyalert(html = TRUE, type = "error",
                   title = paste0("Complete the parameters. Some are missing"),
                   text = paste0(''))
      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })


  # SRV EE train -----

  ## folder train button
  isolate({
    observeEvent(
      input$foldertra, {
        volumes <- get_roots() # getVolumes()() # this makes the directory at the base of your computer.
        shinyDirChoose(input, 'foldertra', roots=volumes, filetypes=c('', 'xyz'))
        inpf <- input$foldertra
        #
        if ( 'character' %in% class('inpf') & !is.null( names(inpf) ) ){
          roo <- inpf$root
          paa <- inpf$path
          un <- unlist(paa)
          (roo <- gsub('.+\\(|\\)', '', roo))
          new_wd <- file.path(roo, paste0(paa[paa != ''], collapse = '/'))
          updateTextInput(session, inputId = 'in_eetra_localpath',
                          value = new_wd, label = 'Local path:',
                          placeholder = 'Local path')
        }
      })
  })

  observeEvent( input$in_eetra_go, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      if ( all(input$in_ee_project != '' & input$in_eetra_label != '' &
               input$in_eetra_modelid != '' &
               input$in_eetra_modex != '' &
               input$in_eetra_label != '' &
               input$in_eetra_label != '' & input$in_eetra_eepath != '') ) {

        if (!input$in_eetra_checkbox){
          # Full Run
          shinyalert(
            html = TRUE, type = "info",
            title = paste0("Task submmited. Full MODIS extraction. Please wait."),
            text = paste0("Wait for results in your R console and Earth Engine app.",
                          " Don't close R until you see a Finish message"))
        }

        logid <- sessionIDgen(letter = FALSE)
        train_csv <- paste0(tempFolder, '/cola2EE_E-MODIStra_', logid, '_log.txt')

        cmdd <-  sdm_model_fitting_py(
          ee_project = input$in_ee_project,
          species = input$in_eetra_label,
          model_id = input$in_eetra_modelid,
          modex = tolower(input$in_eetra_modex),
          target_col = input$in_eetra_colname,
          gee_assets = input$in_eetra_path,
          working_dir = input$in_eetra_localpath,
          predictor_source = input$in_eefull_source, ## fix this
          local_csv = train_csv,
          imp_thresh = input$in_eetra_impthr,
          categorical_threshold = input$in_eetra_catthr,
          show_cml = TRUE, show_result = TRUE,
          dry_run = input$in_eetra_checkbox)


        if (input$in_eetra_checkbox){
          # only code
          shinyalert(html = TRUE, type = "info",
                     title = paste0("Run this code in your console:"),
                     text = paste0(cmdd$cmd))
        } else {
          # Full Run
          logid <- sessionIDgen(letter = FALSE)
          write.table( c(cmdd$cmd , cmdd$log),
                       file = paste0(tempFolder, '/cola2EE_E-MODIStrain_', logid, '_test.txt'))
          shinyalert(
            html = TRUE, type = "success",
            title = paste0("Task finished. Check the results in your R console",
                           " and Earth Engine app."),
            text = paste0(cmdd$cmd))
        }
      } else {
        # Incomplete params
        shinyalert(html = TRUE, type = "error",
                   title = paste0("Complete the parameters. Some are missing"),
                   text = paste0(''))
      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })




  # SRV EE prediction  -----
  ## Prediction folder
  isolate({
    observeEvent(
      input$folderpre, {
        volumes <- get_roots() # getVolumes()() # this makes the directory at the base of your computer.
        shinyDirChoose(input, 'folderpre', roots=volumes, filetypes=c('', 'xyz'))
        inpf <- input$folderpre
        #
        if ( 'character' %in% class('inpf') & !is.null( names(inpf) ) ){
          roo <- inpf$root
          paa <- inpf$path
          un <- unlist(paa)
          (roo <- gsub('.+\\(|\\)', '', roo))
          new_wd <- file.path(roo, paste0(paa[paa != ''], collapse = '/'))
          updateTextInput(session, inputId = 'in_eepre_localpath',
                          value = new_wd, label = 'Local path:',
                          placeholder = 'Local path')
        }
      })
  })


  observeEvent( input$in_eepre_go, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      if ( all(input$in_ee_project != '' & input$in_eepre_label != '' &
               input$in_eepre_modelid != '' &
               input$in_eepre_aoi != '' &
               input$in_eepre_path != '' ) ) {

        if (!input$in_eepre_checkbox){
          # Full Run
          shinyalert(
            html = TRUE, type = "info",
            title = paste0("Task submmited. Full MODIS extraction. Please wait."),
            text = paste0("Wait for results in your R console and Earth Engine app.",
                          " Don't close R until you see a Finish message"))
        }


        cmdd <- sdm_prediction_py(
          pyscript = system.file(package = 'cola', 'ee/sat_ts_fusion/fusion/sdm_wall_to_wall.py'),
          ee_project = input$in_ee_project,
          species = input$in_eepre_label,
          model_id = input$in_eepre_modelid,
          gee_assets = input$in_eepre_path,
          range_asset = input$in_eepre_aoi,
          tile_degrees = input$in_eepre_tiles,
          target_year  = (input$in_eepre_target),
          run_mode = tolower(input$in_eepre_runmode),
          max_concurrent = input$in_eepre_maxconc,
          use_exported_metrics = TRUE, # metrics come from the MODIS export steps
          crs = input$in_eepre_crs,
          scale = input$in_eepre_scale,
          # min_year = input$in_eepre_yy[1],
          # max_year = input$in_eepre_yy[2],
          show_cml = TRUE, show_result = TRUE,
          dry_run =  input$in_eepre_checkbox)

        if (input$in_eepre_checkbox){
          # only code
          shinyalert(html = TRUE, type = "info",
                     title = paste0("Run this code in your console:"),
                     text = paste0(cmdd$cmd))
        } else {
          # Full Run
          logid <- sessionIDgen(letter = FALSE)
          write.table( c(cmdd$cmd , cmdd$log),
                       file = paste0(tempFolder, '/cola2EE_F-MODIStpred_', logid, '_test.txt'))
          shinyalert(
            html = TRUE, type = "success",
            title = paste0("Task finished. Check the results in your R console",
                           " and Earth Engine app."),
            text = paste0(cmdd$cmd))
        }
      } else {
        # Incomplete params
        shinyalert(html = TRUE, type = "error",
                   title = paste0("Complete the parameters. Some are missing"),
                   text = paste0(''))
      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })

  # SRV EE GEE to Google drive  ----

  observeEvent( input$in_eedow_go, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      if ( all(input$in_ee_project != '' & input$in_eedow_path != '' &
               input$in_eedow_aoi != '' &
               input$in_eedow_drive != '' &
               input$in_eedow_prefix != '' &
               input$in_eedow_modelid != '' &
               input$in_eedow_target != '' &
               input$in_eedow_go != ''
      ) ) {
        # Complete parameters

        if (!dir.exists(tempFolder)) {dir.create(tempFolder)}

        (py <- cola::adaptFilePath(Sys.getenv("COLA_PYTHON_PATH")))
        # (py <- 'C:/Users/gonza/AppData/Local/r-miniconda/envs/cola/python.exe')
        # (ee_scr_path <- system.file(package = 'cola', 'sat_ts_fusion'))
        (ee_scr_path <- system.file(package = 'cola', 'ee'))
        (ee_scr <- system.file(package = 'cola', 'ee/cml_EEtoGD.py'))

        cmdee <- paste0(cola::adaptFilePath(py), ' ', cola::adaptFilePath(ee_scr),
                        ' --in_ee_project ', input$in_ee_project, ' ',
                        ' --ee_folder ', input$in_eedow_path, ' ',
                        ' --gd_folder ', input$in_eedow_drive, ' ',
                        ' --prefix ', input$in_eedow_prefix, ' ',
                        ' --scale ', input$in_eedow_scale, ' ',
                        ' --region ', input$in_eedow_aoi)

        if (!input$in_eedow_checkbox){  # Full Run
          shinyalert(
            html = TRUE, type = "warning",
            title = paste0("Task submmited. Exporting raster to Google Drive, please wait."),
            text = paste0("Wait for results in your R console and Earth Engine app.",
                          " Don't close R until you see a Finish message"))

          shinyalert(
            html = TRUE, type = "info",
            title = paste0("Task submmited. Exporting raster to Google Drive, please wait."),
            text = paste0("Wait for results in your R console and Earth Engine app.",
                          " Don't close R until you see a Finish message"))

          # python gee_to_gd.py --in_ee_project project --ee_folder projects/PROJECT/assets/FOLDER \
          # --gd_folder gee/gd_export --prefix cola2 --crs EPSG:4326 --scale 250 \
          # --gee_assets projects/PROJ/assets --region projects/PROJ/assets/AOI

          cat(' Exporting layer from Earth Engine to Google Drive\n')
          cat(cmdee, '\n')

          intCMD <- tryCatch(
            capture.output(
              system( cmdee , ignore.stdout = FALSE,
                      ignore.stderr = FALSE,
                      intern = TRUE)),
            error = function(e) e$message)

          cat(intCMD, sep = '\n')
          cond <- !any(grep('ERROR', intCMD))

          if(cond){ # Success
            logid <- sessionIDgen(letter = FALSE)
            write.table( c(cmdee , intCMD),
                         file = paste0(tempFolder, '/cola2EE_G-Export_', logid, '.txt'))

            shinyalert(
              html = TRUE, type = "success",
              title = paste0("Tasks submitted"),
              text = paste0('Please check your Earth Engine console and Google Drive')
            )

            shinyalert(
              html = TRUE, type = "info",
              title = paste0("Look for duplicated folders"),
              text = paste0('Google Drive might create more than one folder with the same name and save the layer among them')
            )

          } else { # Error
            errormessage <- paste0('Error: ', intCMD, '')
            shinyalert(html = TRUE, type = "error",
                       title = paste0("Tasks not submitted"),
                       text = errormessage)
          }

        } else if (input$in_eedow_checkbox){
          # only code
          shinyalert(html = TRUE, type = "info",#
                     title = paste0("Run this code in your console:"),
                     text = paste0(cmdee))
        }

      } else {
        # Incomplete params
        shinyalert(html = TRUE, type = "error",
                   title = paste0("Complete the parameters. Some are missing"),
                   text = paste0(''))
      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })

  # SRV EE Compile local files ---------
  observeEvent( input$in_eecom_go, {
  })


  # SRV EE full workflow ------
  ## local folder
  isolate({
    observeEvent(
      input$folderfull, {
        volumes <- get_roots() # getVolumes()() # this makes the directory at the base of your computer.
        shinyDirChoose(input, 'folderfull', roots=volumes)
        inpf <- input$folderfull
        #
        if ( 'character' %in% class('inpf') & !is.null( names(inpf) ) ){
          roo <- inpf$root
          paa <- inpf$path
          un <- unlist(paa)
          (roo <- gsub('.+\\(|\\)', '', roo))
          new_wd <- file.path(roo, paste0(paa[paa != ''], collapse = '/'))
          updateTextInput(session, inputId = 'in_eefull_localpath',
                          value = new_wd, label = 'Local path:',
                          placeholder = 'Local path')
        }
      })
  })

  observeEvent( input$in_eefull_go, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart

      if ( all(input$in_ee_project != '' &
               input$in_eefull_aoi != '' &
               input$in_eefull_geepath != '' &
               input$in_eefull_label != '' &
               # input$in_eefull_yy != '' &
               input$in_eefull_targetyear != '' &
               input$in_eefull_gap != '' &
               input$in_eefull_maxconc != '' &
               input$in_eefull_tiles != '' &
               input$in_eefull_scale != '' &
               input$in_eefull_colname != '' &
               input$in_eefull_modelid != '' &
               input$in_eefull_localpath != '' &
               input$in_eefull_gdfolder != '' &
               input$in_eefull_occasset != '')
      ) {


        if (!input$in_eetra_checkbox){
          # Full Run
          shinyalert(
            html = TRUE, type = "info",
            title = paste0("Full workflow submitted. Please wait and ensure battery and internet connection"),
            text = paste0("Wait for results in your R console and Earth Engine app.",
                          " Don't close R until you see a Finish message. This will take a while ",
                          "depending on the number of years, points, and extent of your analysis."))
        }


        ### A Export ----
        cmdA <- sdm_modis_export_py(
          run_mode = tolower(input$in_eefull_modepre), #'full', # test
          stage = 'export_annual', # 'export_annual', 'gap_fill', 'reduce_to_metrics'
          ee_project = input$in_ee_project, species = input$in_eefull_label,
          gee_assets = input$in_eefull_geepath, # result folder
          range_asset = input$in_eefull_aoi, # aoi
          target_year = input$in_eefull_targetyear,
          gap_years = input$in_eefull_gap,
          # min_year = input$in_eefull_yy[1], max_year = input$in_eefull_yy[2],
          # crs = input$in_eefull_crs,
          scale = input$in_eefull_scale,
          tile_degrees = input$in_eefull_tiles,
          max_concurrent = input$in_eefull_maxconc,
          show_cml = TRUE, show_result = TRUE, dry_run = input$in_eefull_checkbox)

        ### B Gap ----
        cmdB <- sdm_modis_export_py(
          run_mode = tolower(input$in_eefull_modepre), #  full test
          stage = 'gap_fill', # 'export_annual', 'gap_fill', 'reduce_to_metrics'
          ee_project = input$in_ee_project, species = input$in_eefull_label,
          gee_assets = input$in_eefull_geepath, # result folder
          range_asset = input$in_eefull_aoi, # aoi
          target_year = input$in_eefull_targetyear,
          gap_years = input$in_eefull_gap,
          # min_year = input$in_eefull_yy[1], max_year = input$in_eefull_yy[2],
          # crs = input$in_eefull_crs,
          scale = input$in_eefull_scale,
          tile_degrees = input$in_eefull_tiles,
          max_concurrent = input$in_eefull_maxconc,
          show_cml = TRUE, show_result = TRUE, dry_run = input$in_eefull_checkbox)

        ### C Metrics ----
        cmdC <- sdm_modis_export_py(
          run_mode = tolower(input$in_eefull_modepre), #  full test
          stage = 'reduce_to_metrics', # 'export_annual', 'gap_fill', 'reduce_to_metrics'
          ee_project = input$in_ee_project, species = input$in_eefull_label,
          gee_assets = input$in_eefull_geepath, # result folder
          range_asset = input$in_eefull_aoi, # aoi
          target_year = input$in_eefull_targetyear,
          gap_years = input$in_eefull_gap,
          # min_year = input$in_eefull_yy[1], max_year = input$in_eefull_yy[2],
          # crs = input$in_eefull_crs,
          scale = input$in_eefull_scale,
          tile_degrees = input$in_eefull_tiles,
          max_concurrent = input$in_eefull_maxconc,
          show_cml = TRUE, show_result = TRUE, dry_run = input$in_eefull_checkbox)

        ### D Extract ----
        cmdD <- sdm_extract_py( #
          ee_project = input$in_ee_project,
          species = input$in_eefull_label,
          gee_assets = input$in_eefull_geepath,
          occurrence_asset = input$in_eefull_occasset,
          column_train = input$in_eefull_colname,
          model_id = input$in_eefull_modelid,
          working_dir = input$in_eefull_localpath,
          run_mode = tolower(input$in_eefull_modeext), # single full resume
          batch_year = input$in_eefull_batchyear,
          batch_num = input$in_eefull_batchnum,
          batch_size = input$in_eefull_batchsize,
          predictor_source = input$in_eefull_source,
          max_concurrent = input$in_eefull_maxconc,
          gap_years = input$in_eefull_gap,
          target_scale = input$in_eefull_scale,
          # point_buffer = input$in_eefull_pbuffer,
          show_cml = TRUE, show_result = TRUE,
          dry_run = input$in_eefull_checkbox)


        ### E Fit ----

        logid <- sessionIDgen(letter = FALSE)
        logfile <- paste0(tempFolder, '/cola2EE_E-MODIStra_', logid, '_log.txt')
        train_csv <- paste0(tempFolder, '/cola2EE_E-MODIStra_', logid, '.csv')

        cmdE <-  sdm_model_fitting_py(
          ee_project = input$in_ee_project,
          species = input$in_eefull_label,
          model_id = input$in_eefull_modelid,
          modex = tolower(input$in_eefull_modex),
          target_col = input$in_eefull_colname,
          gee_assets = input$in_eefull_geepath,
          working_dir = input$in_eefull_localpath,
          predictor_source = input$in_eefull_source, ## fix this
          local_csv = train_csv,
          scale = input$in_eefull_scale,
          imp_thresh = input$in_eetra_impthr,
          categorical_threshold = input$in_eetra_catthr,
          show_cml = TRUE, show_result = TRUE,
          dry_run = input$in_eetra_checkbox)


        ### F Predict ----

        cmdF <- sdm_prediction_py(
          ee_project = input$in_ee_project,
          species = input$in_eefull_label,
          model_id = input$in_eefull_modelid,
          gee_assets = input$in_eefull_geepath,
          range_asset = input$in_eefull_aoi,
          tile_degrees = input$in_eefull_tiles,
          target_year  = (input$in_eefull_targetyear),
          run_mode = tolower(input$in_eefull_modepre), #  full test
          max_concurrent = input$in_eefull_maxconc,
          use_exported_metrics = TRUE, # metrics come from the MODIS export steps
          # crs = input$in_eefull_crs,
          scale = input$in_eefull_scale,
          # min_year = input$in_eefull_yy[1], max_year = input$in_eefull_yy[2],
          show_cml = TRUE, show_result = TRUE,
          dry_run =  input$in_eefull_checkbox)


        ### G Download ----

        (py <- cola::adaptFilePath(Sys.getenv("COLA_PYTHON_PATH")))
        # (py <- 'C:/Users/gonza/AppData/Local/r-miniconda/envs/cola/python.exe')
        # (ee_scr_path <- system.file(package = 'cola', 'sat_ts_fusion'))
        (ee_scr_path <- system.file(package = 'cola', 'ee'))
        (ee_scr <- system.file(package = 'cola', 'ee/cml_EEtoGD.py'))
        # # output$out_status <- renderUI({
        #   tags$span(" Running, wait... ", style = "color: red;")
        # })

        cmdeG <- paste0(cola::adaptFilePath(py), ' ', cola::adaptFilePath(ee_scr),
                        ' --in_ee_project ', input$in_ee_project, ' ',
                        ' --ee_folder ', input$in_eefull_geepath, ' ',
                        ' --gd_folder ', input$in_eefull_gdfolder, ' ',
                        ' --prefix ', input$in_eefull_prefix, ' ',
                        ' --scale ', input$in_eefull_scale, ' ',
                        ' --gee_assets ', input$in_eefull_geepath, ' ',
                        ' --region ', input$in_eefull_aoi)

        cat(' Exporting layer from Earth Engine to Google Drive\n')
        cat(cmdee, '\n')

        if (input$in_eefull_checkbox){

          intCMD <- tryCatch(
            capture.output(
              system( cmdee , ignore.stdout = FALSE,
                      ignore.stderr = FALSE,
                      intern = TRUE)),
            error = function(e) e$message)

          cat(intCMD, sep = '\n')
          cond <- !any(grep('ERROR', intCMD))

          # output$out_status <- renderUI({
          #   tags$span("Finished", style = "color: blue;")
          # })

        }

        if (input$in_eefull_checkbox){
          # only code
          shinyalert(html = TRUE, type = "info",
                     title = paste0("Run this code in your console:"),
                     text = paste0(cmdd$cmd))
        } else {
          # Full Run
          logid <- sessionIDgen(letter = FALSE)
          write.table( c(cmdd$cmd , cmdd$log),
                       file = paste0(tempFolder, '/cola2EE_E-MODIStrain_', logid, '_test.txt'))
          shinyalert(
            html = TRUE, type = "success",
            title = paste0("Task finished. Check the results in your R console",
                           " and Earth Engine app."),
            text = paste0(cmdd$cmd))
        }
      } else {
        # Incomplete params
        shinyalert(html = TRUE, type = "error",
                   title = paste0("Complete the parameters. Some are missing"),
                   text = paste0(''))
      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })


  # SRV EE full export A  ------

  observeEvent( input$in_eefull_goexp, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      if ( all(input$in_ee_project != '' & input$in_eefull_label  != '' &
               input$in_eefull_maxconc  != '' &
               input$in_eefull_gap  != '' & #input$in_eefull_crs != '' &
               input$in_eefull_scale != '' & input$in_eefull_tiles != '' &
               input$in_eefull_aoi != '' & input$in_eefull_geepath != '')  ) {

        if (!input$in_eefull_checkbox){
          # Full Run
          shinyalert(
            html = TRUE, type = "info",
            title = paste0("MODIS extraction (1/3) task submitted. Please wait."),
            text = paste0("Creating the results in this path:<br>",
                          "<i>{GEE_ASSETS}/{SPECIES}_SDM_modis_{SCALE}m_{TARGET_YEAR}/temp:</i><br><p>",
                          input$in_eefull_geepath, "/", input$in_eefull_label,
                          "_SDM_modis_",input$in_eefull_scale,"m_",input$in_eefull_targetyear,"/temp</p><br>",
                          "Wait for results in your R console and Earth Engine app.",
                          " Don't close R until you see a Finish message"))
        }

        # output$out_status <- renderUI({
        #   tags$span(" Running, wait... ", style = "color: red;")
        # })

        cmdd <- sdm_modis_export_py(
          run_mode = tolower(input$in_eefull_modepre), #  full test
          stage = 'export_annual', # 'export_annual', 'gap_fill', 'reduce_to_metrics'
          ee_project = input$in_ee_project,
          species = input$in_eefull_label,
          gee_assets = input$in_eefull_geepath, # result folder
          range_asset = input$in_eefull_aoi, # aoi
          target_year = input$in_eefull_targetyear,
          gap_years = input$in_eefull_gap,
          # min_year = input$in_eefull_yy[1], max_year = input$in_eefull_yy[2],
          # crs = input$in_eefull_crs,
          scale = input$in_eefull_scale,
          tile_degrees = input$in_eefull_tiles, max_concurrent = input$in_eefull_maxconc,
          show_cml = TRUE, show_result = TRUE, dry_run = input$in_eefull_checkbox)

        # output$out_status <- renderUI({
        #   tags$span("Finished", style = "color: blue;")
        # })

        if (input$in_eefull_checkbox){
          # only code
          shinyalert(html = TRUE, type = "info",
                     title = paste0("Run this code in your console for Export covariates:"),
                     text = paste0(cmdd$cmd))
        } else {
          # Full Run
          logid <- sessionIDgen(letter = FALSE)
          write.table( c(cmdd$cmd , cmdd$log),
                       file = paste0(tempFolder, '/cola2EE_A-MODISexp_', logid, '.txt'))
          shinyalert(
            html = TRUE, type = "success",
            title = paste0("Task finished. Check the results in your R console",
                           " and Earth Engine app."),
            text = paste0('Results in: ',input$in_eefull_geepath, "/", input$in_eefull_label,
                          "_SDM_modis_",input$in_eefull_scale,"m_",input$in_eefull_targetyear,"/temp"))
        }
      } else {
        # Incomplete params
        shinyalert(html = TRUE, type = "error",
                   title = paste0("Complete the parameters. Some are missing"),
                   text = paste0(''))
      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })

  # SRV EE full gap B  ------
  observeEvent( input$in_eefull_gogap, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      if ( all(input$in_ee_project != '' & input$in_eefull_label  != '' &
               input$in_eefull_maxconc  != '' &
               input$in_eefull_gap  != '' & #input$in_eefull_crs != '' &
               input$in_eefull_scale != '' & input$in_eefull_tiles != '' &
               input$in_eefull_aoi != '' & input$in_eefull_geepath != '') ) {

        if (!input$in_eefull_checkbox){
          # Full Run
          shinyalert(
            html = TRUE, type = "info",
            title = paste0("MODIS extraction (2/3 - gap filling) task submitted. Please wait."),
            text = paste0("Creating the results in this path:<br>",
                          "<i>{GEE_ASSETS}/{SPECIES}_SDM_modis_{SCALE}m_{TARGET_YEAR}/temp</i><br><p>",
                          input$in_eefull_geepath, "/", input$in_eefull_label,
                          "_SDM_modis_",input$in_eefull_scale,"m_",input$in_eefull_targetyear,"/temp</p><br>",
                          "Wait for results in your R console and Earth Engine app.",
                          " Don't close R until you see a Finish message"))
        }
        # output$out_status <- renderUI({
        #   tags$span(" Running, wait... ", style = "color: red;")
        # })

        cmdd <- sdm_modis_export_py(
          run_mode = tolower(input$in_eefull_modepre), #  full test
          stage = 'gap_fill', # 'export_annual', 'gap_fill', 'reduce_to_metrics'
          ee_project = input$in_ee_project, species = input$in_eefull_label,
          gee_assets = input$in_eefull_geepath, # result folder
          range_asset = input$in_eefull_aoi, # aoi
          target_year = input$in_eefull_targetyear, gap_years = input$in_eefull_gap,
          # min_year = input$in_eefull_yy[1], max_year = input$in_eefull_yy[2],
          # crs = input$in_eefull_crs,
          scale = input$in_eefull_scale,
          tile_degrees = input$in_eefull_tiles, max_concurrent = input$in_eefull_maxconc,
          show_cml = TRUE, show_result = TRUE, dry_run = input$in_eefull_checkbox)

        # output$out_status <- renderUI({
        #   tags$span("Finished", style = "color: blue;")
        # })

        if (input$in_eefull_checkbox){
          # only code
          shinyalert(html = TRUE, type = "info",
                     title = paste0("Run this code in your console for Gap filling:"),
                     text = paste0(cmdd$cmd))
        } else {
          # Full Run
          logid <- sessionIDgen(letter = FALSE)
          write.table( c(cmdd$cmd ,  cmdd$log),
                       file = paste0(tempFolder, '/cola2EE_B-MODISgap_', logid, '.txt'))
          shinyalert(
            html = TRUE, type = "success",
            title = paste0("Task finished. Check the results in your R console",
                           " and Earth Engine app."),
            text = paste0('Results in: ',input$in_eefull_geepath, "/", input$in_eefull_label,
                          "_SDM_modis_",input$in_eefull_scale,"m_",input$in_eefull_targetyear,"/temp"))
        }
      } else {
        # Incomplete params
        shinyalert(html = TRUE, type = "error",
                   title = paste0("Complete the parameters. Some are missing"),
                   text = paste0(''))
      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })

  # SRV EE full metrics C  ------
  observeEvent( input$in_eefull_gomet, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      if ( all(input$in_ee_project != '' & input$in_eefull_label  != '' &
               input$in_eefull_maxconc  != '' &
               input$in_eefull_gap  != '' & #input$in_eefull_crs != '' &
               input$in_eefull_scale != '' & input$in_eefull_tiles != '' &
               input$in_eefull_aoi != '' & input$in_eefull_geepath != '') ) {

        if (!input$in_eefull_checkbox){
          # Full Run
          shinyalert(
            html = TRUE, type = "info",
            title = paste0("MODIS extraction (3/3 - metrics) task submitted. Please wait."),
            text = paste0("Creating the results in this path:<br>",
                          "<i>{GEE_ASSETS}/{SPECIES}_SDM_modis_{SCALE}m_{TARGET_YEAR}/metrics</i><br><p>",
                          input$in_eefull_geepath, "/", input$in_eefull_label,
                          "_SDM_modis_",input$in_eefull_scale,"m_",input$in_eefull_targetyear,"/metrics</p><br>",
                          "Wait for results in your R console and Earth Engine app.",
                          " Don't close R until you see a Finish message"))
        }
        # output$out_status <- renderUI({
        #   tags$span(" Running, wait... ", style = "color: red;")
        # })

        cmdd <- sdm_modis_export_py(
          run_mode = tolower(input$in_eefull_modepre), #  full test
          stage = 'reduce_to_metrics', # 'export_annual', 'gap_fill', 'reduce_to_metrics'
          ee_project = input$in_ee_project, species = input$in_eefull_label,
          gee_assets = input$in_eefull_geepath, # result folder
          range_asset = input$in_eefull_aoi, # aoi
          target_year = input$in_eefull_targetyear, gap_years = input$in_eefull_gap,
          # min_year = input$in_eefull_yy[1], max_year = input$in_eefull_yy[2],
          # crs = input$in_eefull_crs,
          scale = input$in_eefull_scale,
          tile_degrees = input$in_eefull_tiles, max_concurrent = input$in_eefull_maxconc,
          show_cml = TRUE, show_result = TRUE, dry_run = input$in_eefull_checkbox)

        # output$out_status <- renderUI({
        #   tags$span("Finished", style = "color: blue;")
        # })

        if (input$in_eefull_checkbox){
          # only code
          shinyalert(html = TRUE, type = "info",
                     title = paste0("Run this code in your console for Metrics calculation:"),
                     text = paste0(cmdd$cmd))
        } else {
          # Full Run
          logid <- sessionIDgen(letter = FALSE)
          write.table( c(cmdd$cmd , cmdd$log),
                       file = paste0(tempFolder, '/cola2EE_C-MODISmetrics_', logid, '.txt'))
          shinyalert(
            html = TRUE, type = "success",
            title = paste0("Task finished. Check the results in your R console",
                           " and Earth Engine app."),
            text = paste0('Results in: ',input$in_eefull_geepath, "/", input$in_eefull_label,
                          "_SDM_modis_",input$in_eefull_scale,"m_",input$in_eefull_targetyear,"/metrics"))      }
      } else {
        # Incomplete params
        shinyalert(html = TRUE, type = "error",
                   title = paste0("Complete the parameters. Some are missing"),
                   text = paste0(''))
      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })

  # SRV EE full extract  ------
  observeEvent( input$in_eefull_goext, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      if ( all(input$in_ee_project != '' &
               input$in_eefull_label  != '' &
               input$in_eefull_geepath != '' &
               input$in_eefull_occasset  != '' &
               input$in_eefull_colname  != '' &
               input$in_eefull_modelid != '' &
               input$in_eefull_localpath != '' ) ) {

        if (!input$in_eefull_checkbox){
          # Full Run
          shinyalert(
            html = TRUE, type = "info",
            title = paste0("Task submmited. Points + image extraction. Please wait."),
            text = paste0("Creating the results in this path:<br>",
                          "<br><i>{GEE_ASSETS}/{SPECIES}_SDM_{SOURCE}_{SCALE}m_exports_{MODEL}</i><br>",
                          input$in_eefull_geepath, "/", input$in_eefull_label,
                          "_SDM_modis_",input$in_eefull_scale,"m_exports_",input$in_eefull_modelid,"<br>",
                          "Wait for results in your R console and Earth Engine app.",
                          " Don't close R until you see a Finish message"))
        }
        # output$out_status <- renderUI({
        #   tags$span(" Running, wait... ", style = "color: red;")
        # })

        cmdd <- sdm_extract_py( #
          ee_project = input$in_ee_project,
          species = input$in_eefull_label,
          gee_assets = input$in_eefull_geepath,
          occurrence_asset = input$in_eefull_occasset,
          column_train = input$in_eefull_colname,
          model_id = input$in_eefull_modelid,
          working_dir = input$in_eefull_localpath,
          run_mode = tolower(input$in_eefull_modeext),
          batch_year = input$in_eefull_batchyear,
          batch_num = input$in_eefull_batchnum,
          batch_size = input$in_eefull_batchsize,
          predictor_source = input$in_eefull_source,
          max_concurrent = input$in_eefull_maxconc,
          gap_years = input$in_eefull_gap,
          target_scale = input$in_eefull_scale,
          # point_buffer = input$in_eefull_pbuffer,

          show_cml = TRUE, show_result = TRUE,
          dry_run = input$in_eefull_checkbox)

        # output$out_status <- renderUI({
        #   tags$span("Finished", style = "color: blue;")
        # })

        if (input$in_eefull_checkbox){
          # only code
          shinyalert(html = TRUE, type = "info",
                     title = paste0("Run this code in your console for Values extraction:"),
                     text = paste0(cmdd$cmd))
        } else {
          # Full Run
          logid <- sessionIDgen(letter = FALSE)
          write.table( c(cmdd$cmd , cmdd$log),
                       file = paste0(tempFolder, '/cola2EE_D-MODISext_', logid, '.txt'))
          shinyalert(
            html = TRUE, type = "success",
            title = paste0("Task finished. Check the results in your R console",
                           " and Earth Engine app."),
            text = paste0("Creating the results in this path:<br>",
                          input$in_eefull_geepath, "/", input$in_eefull_label,
                          "_SDM_modis_",input$in_eefull_scale,"m_exports_",input$in_eefull_modelid,"<br>")
          )
        }
      } else {
        # Incomplete params
        shinyalert(html = TRUE, type = "error",
                   title = paste0("Complete the parameters. Some are missing"),
                   text = paste0(''))
      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })

  # SRV EE full fit training  ------
  observeEvent( input$in_eefull_gofit, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      if ( all(input$in_ee_project != '' & input$in_eefull_label != '' &
               input$in_eefull_modelid != '' &
               input$in_eefull_modex != '' &
               input$in_eefull_label != '' & input$in_eefull_geepath != '') ) {

        if (!input$in_eefull_checkbox){
          # Full Run
          shinyalert(
            html = TRUE, type = "info",
            title = paste0("Model fitting task submmited. Please wait."),
            text = paste0("Creating the results:<br>",
                          "<i>{GEE_ASSETS}/{MODEL-ID}_...: </i><br>",
                          input$in_eefull_geepath, "/", input$in_eefull_modelid,
                          "_ ... <br>",
                          "<br><i>{LOCAL_FOLDER}/{MODEL-ID}_...:</i> <br>",
                          input$in_eefull_localpath, "/", input$in_eefull_modelid,
                          "_...<br><br>",
                          "Wait for results in your R console and Earth Engine app.",
                          " Don't close R until you see a Finish message"))
        }

        logid <- sessionIDgen(letter = FALSE)
        train_csv <- paste0(tempFolder, '/cola2EE_E-MODIStra_', logid, '_log.txt')

        # output$out_status <- renderUI({
        #   tags$span(" Running, wait... ", style = "color: red;")
        # })

        cmdd <-  sdm_model_fitting_py(
          ee_project = input$in_ee_project,
          species = input$in_eefull_label,
          model_id = input$in_eefull_modelid,
          modex = tolower(input$in_eefull_modex),
          target_col = input$in_eefull_colname,
          gee_assets = input$in_eefull_geepath,
          working_dir = input$in_eefull_localpath,
          predictor_source = input$in_eefull_source,
          local_csv = train_csv,
          scale = input$in_eefull_scale,
          imp_thresh = input$in_eefull_impthr,
          categorical_threshold = input$in_eefull_catthr,
          show_cml = TRUE, show_result = TRUE,
          dry_run = input$in_eefull_checkbox)

        # output$out_status <- renderUI({
        #   tags$span("Finished", style = "color: blue;")
        # })


        if (input$in_eefull_checkbox){
          # only code
          shinyalert(html = TRUE, type = "info",
                     title = paste0("Run this code in your console for Model fitting:"),
                     text = paste0(cmdd$cmd))
        } else {
          # Full Run
          logid <- sessionIDgen(letter = FALSE)
          write.table( c(cmdd$cmd , cmdd$log),
                       file = paste0(tempFolder, '/cola2EE_E-MODIStrain_', logid, '.txt'))
          shinyalert(
            html = TRUE, type = "success",
            title = paste0("Task finished. Check the results in your R console",
                           " and Earth Engine app."),
            text = paste0("Creating the results:<br>",
                          "<i>{GEE_ASSETS}/{MODEL-ID}_... <br>:",
                          input$in_eefull_geepath, "/", input$in_eefull_modelid,
                          "_ ... </i><br>",
                          "<br><i>{LOCAL_FOLDER}/{MODEL-ID}_...: <br>",
                          input$in_eefull_localpath, "/", input$in_eefull_modelid,
                          "_... </i><br>",
                          "Wait for results in your R console and Earth Engine app.",
                          " Don't close R until you see a Finish message")
          )
        }
      } else {
        # Incomplete params
        shinyalert(html = TRUE, type = "error",
                   title = paste0("Complete the parameters. Some are missing"),
                   text = paste0(''))
      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })

  # SRV EE full predict  ------
  observeEvent( input$in_eefull_gopre, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      if ( all(input$in_ee_project != '' & input$in_eefull_label != '' &
               input$in_eefull_modelid != '' &
               input$in_eefull_aoi != '' &
               input$in_eefull_geepath != '' ) ) {

        if (!input$in_eefull_checkbox){
          # Full Run
          shinyalert(
            html = TRUE, type = "info",
            title = paste0("Model prediction task submmited. Please wait."),
            text = paste0("Creating the predictions here:<br>",
                          "<i>{GEE_ASSETS}/{MODEL-ID}_prediction_{TARGET-YEAR}:</i><br>",
                          input$in_eefull_geepath, "/", input$in_eefull_modelid,
                          "_prediction_", input$in_eefull_targetyear,
                          "<br><br>. Wait for results in your R console and Earth Engine app.",
                          " Don't close R until you see a Finish message"))
        }
        # output$out_status <- renderUI({
        #   tags$span(" Running, wait... ", style = "color: red;")
        # })

        cmdd <- sdm_prediction_py(
          ee_project = input$in_ee_project,
          species = input$in_eefull_label,
          model_id = input$in_eefull_modelid,
          gee_assets = input$in_eefull_geepath,
          range_asset = input$in_eefull_aoi,
          tile_degrees = input$in_eefull_tiles,
          target_year  = (input$in_eefull_targetyear),
          run_mode = tolower(input$in_eefull_modepre), #  full test
          max_concurrent = input$in_eefull_maxconc,
          use_exported_metrics = FALSE, # metrics come from the MODIS export steps
          # crs = input$in_eefull_crs,
          scale = input$in_eefull_scale,
          # min_year = input$in_eefull_yy[1], max_year = input$in_eefull_yy[2],
          show_cml = TRUE, show_result = TRUE,
          dry_run =  input$in_eefull_checkbox)

        # output$out_status <- renderUI({
        #   tags$span("Finished", style = "color: blue;")
        # })

        if (input$in_eefull_checkbox){
          # only code
          shinyalert(html = TRUE, type = "info",
                     title = paste0("Run this code in your console for Model prediction:"),
                     text = paste0(cmdd$cmd))
        } else {
          # Full Run
          logid <- sessionIDgen(letter = FALSE)
          write.table( c(cmdd$cmd , cmdd$log),
                       file = paste0(tempFolder, '/cola2EE_F-MODIStpred_', logid, '_test.txt'))
          shinyalert(
            html = TRUE, type = "success",
            title = paste0("Task finished. Check the results in your R console",
                           " and Earth Engine app."),
            text = paste0('Results here: <br>',
                          input$in_eefull_geepath, "/", input$in_eefull_modelid,
                          "_prediction_", input$in_eefull_targetyear))
        }
      } else {
        # Incomplete params
        shinyalert(html = TRUE, type = "error",
                   title = paste0("Complete the parameters. Some are missing"),
                   text = paste0(''))
      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })

  # SRV EE full download  ------
  observeEvent( input$in_eefull_godow, {
    status("running"); showStartStop(  ); delay(1,{ # actionherestart
      if ( all(input$in_ee_project != '' &
               input$in_eefull_geepath != '' &
               input$in_eefull_aoi != '' &
               input$in_eefull_gdfolder != '' &
               input$in_eefull_gdprefix != '' &
               input$in_eefull_modelid != '' &
               input$in_eefull_targetyear != ''
      ) ) {
        # Complete parameters

        if (!dir.exists(tempFolder)) {dir.create(tempFolder)}

        (py <- cola::adaptFilePath(Sys.getenv("COLA_PYTHON_PATH")))
        # (py <- 'C:/Users/gonza/AppData/Local/r-miniconda/envs/cola/python.exe')
        # (ee_scr_path <- system.file(package = 'cola', 'sat_ts_fusion'))
        (ee_scr_path <- system.file(package = 'cola', 'ee'))
        (ee_scr <- system.file(package = 'cola', 'ee/cml_EEtoGD.py'))

        # output$out_status <- renderUI({
        #   tags$span(" Running, wait... ", style = "color: red;")
        # })

        cmdee <- paste0(cola::adaptFilePath(py), ' ', cola::adaptFilePath(ee_scr),
                        ' --ee_project ', input$in_ee_project,
                        ' --ee_folder ', input$in_eefull_geepath, '/',
                        input$in_eefull_modelid, '_prediction_', input$in_eefull_targetyear,
                        ' --gd_folder ', input$in_eefull_gdfolder,
                        ' --prefix ', input$in_eefull_gdprefix,
                        ' --scale ', input$in_eefull_scale,
                        ' --region ', input$in_eefull_aoi)

        # output$out_status <- renderUI({
        #   tags$span("Finished", style = "color: blue;")
        # })


        if (!input$in_eefull_checkbox){  # Full Run
          shinyalert(
            html = TRUE, type = "warning",
            title = paste0("Task submmited. Exporting raster to Google Drive, please wait."),
            text = paste0(" Your results will be here:<br> My Drive/", input$in_eefull_gdfolder,
                          "<br><br>Wait for results in your R console, Earth Engine and Google Drive apps.",
                          " Don't close R until you see a Finish message"))

          # python gee_to_gd.py --in_ee_project project --ee_folder projects/PROJECT/assets/FOLDER \
          # --gd_folder gee/gd_export --prefix cola2 --crs EPSG:4326 --scale 250 \
          # --gee_assets projects/PROJ/assets --region projects/PROJ/assets/AOI

          cat('\n\t CMD Google Earth download to Google Drive:\n', cmdee, '\n\n')

          intCMD <- tryCatch(
            system( cmdee , intern = TRUE),
            error = function(e) e$message)

          # cat('\n\t Task done. \n\n')

          save(intCMD, file = 'intCMD_gee2gd.Rdata')
          cat(intCMD, sep = '\n')
          cond <- !any(grep('ERROR', intCMD))

          if(cond){ # Success
            logid <- sessionIDgen(letter = FALSE)
            write.table( c(cmdee , intCMD),
                         file = paste0(tempFolder, '/cola2EE_G-Export_', logid, '.txt'))

            shinyalert(
              html = TRUE, type = "success",
              title = paste0("Tasks submitted"),
              text = paste0('Please check your Earth Engine console and Google Drive')
            )

          } else { # Error
            errormessage <- paste0('Error: ', intCMD, '')
            shinyalert(html = TRUE, type = "error",
                       title = paste0("Tasks not submitted"),
                       text = errormessage)
          }

        } else if (input$in_eefull_checkbox){
          # only code
          shinyalert(html = TRUE, type = "info",#
                     title = paste0("Run this code in your console:"),
                     text = paste0(cmdee))
        }

      } else {
        # Incomplete params
        shinyalert(html = TRUE, type = "error",
                   title = paste0("Complete the parameters. Some are missing"),
                   text = paste0(''))
      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })

  # SRV EE mosaic ---------

  updateSelectizeInput(session, inputId = 'in_eemos_crs',
                       choices = c("", crs_df$label),
                       selected = NA, server = TRUE)

  updateSelectizeInput(session, inputId = 'in_er_crs',
                       choices = c("", crs_df$label),
                       selected = NA, server = TRUE)

  ## folder mosaic button
  isolate({
    observeEvent(
      input$foldermos, {
        volumes <- get_roots() # getVolumes()() # this makes the directory at the base of your computer.
        shinyDirChoose(input, 'foldermos', roots=volumes, filetypes=c('', 'xyz'))
        inpf <- input$foldermos
        #
        if ( 'character' %in% class('inpf') & !is.null( names(inpf) ) ){
          roo <- inpf$root
          paa <- inpf$path
          un <- unlist(paa)
          (roo <- gsub('.+\\(|\\)', '', roo))
          new_wd <- file.path(roo, paste0(paa[paa != ''], collapse = '/'))
          updateTextInput(session, inputId = 'in_eemos_localpath',
                          value = new_wd, label = 'Local path:',
                          placeholder = 'Local path')

          updateTextInput(session, inputId = 'in_eemos_outfile',
                          value = paste0(new_wd, '/mosaic.tif'), label = 'Local path:',
                          placeholder = 'Local path')

        }
      })
  })

  ## List files
  observeEvent( input$in_eemos_list, {
    message("List button was pressed")

    status("running"); showStartStop(  ); delay(1,{ # actionherestart


      eemos_localpath <- tryCatch(cola::adaptFilePath(input$in_eemos_localpath),
                                  error = function(x){
                                    NULL
                                  })

      ## Invalid path
      if(is.null(eemos_localpath)) {

        shinyalert(html = TRUE, type = "error",
                   title = paste0("Wrong path"),
                   text = "We can't use this folder path. Use slash instead of backslash")

      } else {
        ## Valid path


        # input <- list(in_eemos_localpath = 'C:/cola/anoa/gee', pattern = '*.tif')
        layersA <- list.files(path = cola::adaptFilePath(input$in_eemos_localpath),
                              pattern = input$in_eemos_prefix,
                              full.names = TRUE)

        if( length(layersA) == 0){

          shinyalert(html = TRUE, type = "error",
                     title = paste0("No layers found."),
                     text = "Check if the folder path and the pattern you provided are correct")
        } else {


          isSpatial <- sapply(layersA, function(x){
            # Try reading as a raster
            # x <- layers2CompileEE[1]
            tryCatch({
              r <- rast(x)
              inherits(r, "SpatRaster")
            }, error = function(e) {
              FALSE  # Not a valid raster file
            })
          })

          layers2CompileEE <<- layersA[isSpatial]

          lay2CompEEDf <<- data.frame(full = layers2CompileEE,
                                      short = basename(layers2CompileEE))

          if (devug){
            print(lay2CompEEDf)
          }
          updateSelectizeInput(session
                               , inputId = "in_eemos_layers"
                               , choices = lay2CompEEDf$short
                               , selected = lay2CompEEDf$short
          )

          layProjections <<- sapply(layers2CompileEE, function(x){
            tryCatch(terra::crs(rast(x), proj = TRUE), error = function(e) NULL)
          })


          isLatlonPrj <<- sapply(layers2CompileEE, function(x){
            isGEO <- terra::is.lonlat( rast(x) )
          })

          layersLatLon <- sum(isLatlonPrj)

          layDetails <- cbind.data.frame(row.names = NULL,
                                         name = lay2CompEEDf$short
                                         , proj = layProjections
                                         , LonLat = isLatlonPrj
          )

          print(layDetails, row.names = FALSE)

          layDetails$long <- layers2CompileEE
          if( any(isLatlonPrj)){
            shinyalert(html = TRUE, type = "error",
                       title = paste0(length(layers2CompileEE), " layers found."),
                       text = paste0(layersLatLon,
                                     " layers has no projected coordinates system, and there(s) ",
                                     length(unique(layProjections)),
                                     ' projections. See details in the console. All layers must have the same projection'))
          } else {
            enable('in_eemos_go')
            shinyalert(html = TRUE, type = "info",
                       title = paste0(length(layers2CompileEE), " layers found."),
                       text = paste0("There(s) ", length(unique(layProjections)),
                                     ' projections. See details in the console.'))
          }

        }
      }
      showStartStop( FALSE ) ; status("finished") }) # actionhereclose
  })

  # Merge layers
  observeEvent( input$in_eemos_go,{
    message("  Merging layers")

    if(length(input$in_eemos_layers) != 0  & !file.exists(input$in_eemos_outfile) ){
      shinyalert(html = TRUE, type = "info",
                 title = paste0(length(input$in_eemos_layers)," layers found."),
                 text = paste0("There(s) ", length(unique(layProjections)),
                               ' projections. See details in the console.'))

      status("running"); showStartStop(  ); delay(1,{ # actionherestart

        # print( input$in_eemos_layers )
        # print(0)
        # print(  )

        # gdalbuildvrt(input_file_list=temp_file_list_name,
        #   separate=separate,output.vrt=output.vrt,verbose=verbose,...)

        #out_mosaic_name <- gsub(  x = input$in_eemos_outfile, pattern = input$in_eemos_prefix,  replacement = '')
        out_mosaic_name <- input$in_eemos_outfile

        layers2merge <- lay2CompEEDf$full[ lay2CompEEDf$short %in%  input$in_eemos_layers ]

        if (length(layers2merge) == 0){
          # No layers to merge
          shinyalert(html = TRUE, type = "info",
                     title = "No layers selected",
                     text = "Select some layers to merge/mosaic" )

        } else {
          # Some layers

          if (length(layers2merge) == 1) {
            # only one layer
            message(paste0(' Only one layer for mosaic. File saved as: ', out_mosaic_name) )
            out_mosaic_name <- layers2merge

          } else if (length(layers2merge) > 1) {
            # do merge
            message(paste0(' Saving mosaic file as: ', out_mosaic_name) )
            message(paste0('     +Layers input: ',
                           paste0(layers2merge, collapse = ', ') ))
            mosaicLog <- tryCatch({
              # terra::vrt(layers2merge, out_mosaic_name)
              #(tempListfile <- tempfile(fileext = '.txt', pattern = sessionID))
              #writeLines(text = layers2merge, con = tempListfile)
              #file.edit(tempListfile)
              r_lst <- lapply(layers2merge, rast)
              # create spatial raster collection
              coll <- sprc(x = r_lst)
              # combine all rasters
              mosaic(x = coll, fun = "mean", filename = out_mosaic_name)

            }, error = function(e) e )
          }



          if (file.exists(out_mosaic_name)){
            out_projected_name <- file.path(
              dirname(input$in_eemos_outfile),
              paste0('proj_', basename(input$in_eemos_outfile))
            )

            if(input$in_eemos_crs != '' ){
              tryCatch(
                gdalUtilities::gdalwarp(
                  srcfile = out_mosaic_name,
                  dstfile = out_projected_name,
                  to = crs_df$crs_code[crs_df$label %in% input$in_eemos_crs]
                ), error = function(e) NULL )
            }

            if( input$in_eemos_cola){
              if(file.exists(out_projected_name)){

                params_txt <- updateParamsTEXT(params_txt = params_txt, sr = TRUE)

                suggestedNewName <- suggestName(rv$layersList, type = 'Suitability')

                shinyalert(html = TRUE, type = "success",
                           title = paste0("Surface resistance loaded succesfully<br>",
                                          'Layer name: ', suggestedNewName)
                )

                rv$layersList <- funLayersList(df = rv$layersList, tempFolder,
                                               inout = 'in', type =  'Suitability',
                                               internal = out_projected_name,
                                               public = suggestedNewName)

                updateSelectizeInput( # inputs
                  session, "in_name_hs",
                  choices = unlist(subset(rv$layersList, type == 'Suitability')[,'public']),
                  selected = getLast(rv$layersList, 'Suitability', 'public')
                  #, server = TRUE
                )

                updateSelectizeInput( # inputs points
                  session, "in_points_ly",
                  choices = unlist(subset(rv$layersList, type %in% c('Suitability', 'Resistance'))[,'public']),
                  selected = c(getLast(rv$layersList, 'Resistance', 'public'), getLast(rv$layersList, 'Suitability', 'public'))[1]
                  , server = TRUE
                )

                newOutput <- suggestName(
                  rv$layersList, type = 'Resistance')

                updateTextInput(
                  session, "out_name_sur",
                  value = newOutput
                  #, server = TRUE
                )

                updateColaLayersLists(layersList = rv$layersList)

                params_txt <- updateParamsTEXT(params_txt = params_txt, hs = TRUE)
                rv$hs <- out_projected_name
                rv$hsready <- TRUE

                pdebug(devug=devug,sep='\n',pre='-',"tempFolder","inSurSessID",
                       "rv$inSurSessID", "out_projected_name")

                rv$log <- paste0(rv$log, '--- DONE')
                updateVTEXT(rv$log)


                rv$hs_sp <- terra::rast(rv$hs)
                #rng_newtif <- c(newtif@data@min, newtif@data@max)
                #rv$hs_rng <- rng_newtif <- range(rv$hs_sp[], na.rm = TRUE)
                rv$hs_rng <- rng_newtif <- getMnMx(rv$hs)

                updateTextInput(session, inputId = "in_sur_3",
                                value = max(rv$hs_rng[1], 0, na.rm = TRUE))
                updateTextInput(session, inputId = "in_sur_4", value = rv$hs_rng[2])

                rv$hs_pal <- hsPal <<- leaflet::colorNumeric(palette = "magma", reverse = TRUE,
                                                             domain = rng_newtif, na.color = "transparent")

                makeLL(lastLL = "Habitat suitability")

              } else {
                rv$log <- paste0(rv$log, '\n -- Error creating the "Habitat suitability" TIF file')
                updateVTEXT(rv$log)
                lastLLx <- NULL
                shinyalert(html = TRUE, type = "error",
                           title = paste0("Surface resistance not created succesfully"),
                           text = 'Check the console log')
              }

              output$ll_map_h2r <- leaflet::renderLeaflet({
                makeLL(lastLL = lastLLx)
              })
            }

          } else {
            # error
            shinyalert(html = TRUE, type = "error",
                       title = paste0("Surface resistance not created succesfully. Mosaic failed."),
                       text = paste0('Check the console log. You can mosaic those layer externally and then upload them back',
                                     'in the DSS if the error persists.'))
          }
        }

        showStartStop( FALSE ) ; status("finished") }) # actionhereclose

    } else{
      # error

      if (file.exists(input$in_eemos_outfile)){
        shinyalert(html = TRUE, type = "error",
                   title = paste0("Outfile exists. USe a different name."),
                   text = paste0('You used: ', input$in_eemos_outfile))
      }

      if (length(input$in_eemos_layers) == 0 ){
        shinyalert(html = TRUE, type = "error",
                   title = paste0("No available layer to merge"),
                   text = paste0('Please use another file pattern (try .tif$) or a diferent directory '))
      }
    }
  })



  # SRV EE extcovs ---------
  # isolate(observeEvent(input$in_eeloadcovs, {
  #   if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
  #   shinyjs::enable('in_eeruncovs')
  #   inFiles <- input$in_eeloadcovs #
  #   inFiles$newFile <- paste0(tempFolder, '/', basename(inFiles$name))
  #   eeextcovstable <- read.csv(inFiles$datapath)
  #   #print(eeextcovstable)
  #   #eeextcovstable
  #
  #   output$out_eeextcovstable <- DT::renderDataTable(
  #     if (exists('eeextcovstable')){
  #       rv$eecovstable <<- eeextcovstable <- datatable(eeextcovstable,
  #                                                      editable = TRUE,
  #                                                      options = list( paging = TRUE,
  #                                                                      pageLength = nrow(eeextcovstable)
  #                                                      ))
  #     } else {
  #       rv$eecovstable <<- eeextcovstable <- data.frame(empty = 'empty')
  #     }
  #   )
  # }))


  observeEvent(input$in_eeloadcovssample, {
    if (!dir.exists(tempFolder)) {dir.create(tempFolder)}

    #print(eeextcovstable)
    #eeextcovstable
    (eeextcovsfile <- system.file(package = 'cola', 'ee/params_extcov.csv'))
    if(!file.exists(eeextcovsfile)){
      shinyalert(html = TRUE, type = "Warning",
                 title = paste0(" File not found"),
                 text = paste0(' Sample file is not found.<br>The file params_extcov.csv should exists in the path:<br>',
                               system.file(package = 'cola'))
      )
    } else {
      shinyjs::enable('in_eeruncovs')
      eeextcovstable <- read.csv(eeextcovsfile)
      # output$out_eeextcovstable <- DT::renderDataTable(
      # )
      if (exists('eeextcovstable')){
        rv$eecovstable <<- eeextcovstable

      } else {
        rv$eecovstable <<- dat <- data.frame(empty = 'empty')
      }
    }
  })


  output$out_eeextcovstable <- DT::renderDataTable(
    dat <- datatable(rv$eecovstable, editable = TRUE,
                     options = list(
                       paging =TRUE,
                       pageLength = nrow(rv$eecovstable)
                     ))
  )

  # output$out_eeextcovstable <- DT::renderDataTable(
  #   dat <- datatable(read.csv(eeparamsccd), editable = TRUE,
  #                    options = list(
  #                      paging = FALSE , pageLength = nrow(eeparamsccd)
  #                    ))
  # )

  observeEvent(input$out_eeextcovstable_cell_edit, {
    roww <- input$out_eeextcovstable_cell_edit$row
    clmn <- input$out_eeextcovstable_cell_edit$col
    # print(rv$eecovstable)
    # print(rv$eecovstable[roww, clmn])
    # print(roww)
    # print(clmn)
    # print(input$out_eeextcovstable_cell_edit$value)
    rv$eecovstable[roww, clmn] <- input$out_eeextcovstable_cell_edit$value
  })


  isolate(observeEvent(input$in_eetablecovssave, {
    if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
    ## no params provided
    if (is.null(rv$data3)){
      cat(' // No provided invars. Using default\n')
      cdpop_invars <- read.csv(system.file(package = 'cola', 'sampledata/invars.csv'))
    } else {
      cat(' // Provided invars\n')
      cdpop_invars <- t(rv$data)
      colnames(cdpop_invars) <- colnames(read.csv(system.file(package = 'cola', 'sampledata/invars.csv')))
    }
    invars_file_path <- file.path(tempFolder, 'invars_edited.csv')
    cat(' Saving CDPOP invars: ', invars_file_path, '\n')
    write.csv(cdpop_invars, file = invars_file_path, row.names = FALSE, quote = FALSE)
    print(rv$data)
  }))

  #
  isolate(observeEvent(input$in_eeruncovs, {

    if (!dir.exists(tempFolder)) {dir.create(tempFolder)}
    (ee_scr_path <- system.file(package = 'cola', 'ee'))

    # input <- list(in_ee_project = 'gonzalezivan', local_file = 'C:/cola/Anoa/Anoa_present_ardianti.shp', ee_pts = 'cola/anoa')

    cmdee <- paste0(cola::adaptFilePath(py), ' ', ee_scr_path,'/cml_covsExtraction.py ',
                    input$in_ee_project, ' ',
                    cola::adaptFilePath(input$ee_localfile), ' ', input$ee_eeptspath,
                    ' ', input$in_eeabs,'  2>&1')
    #cmdee <- '/home/shiny/.local/share/r-miniconda/envs/cola/bin/python /srv/shiny-server/cola2/in_ee_connect.py gonzalezivan colaHRI2025081304123905 2>&1'
    # C:\\Users\\gonza\\AppData\\Local\\r-miniconda\\envs\\cola\\python.exe C:\\cola\\cola2\\in_ee_connectEE.py C:\\cola\\colaHRI202508130412390.csv
    cat(' CMD Uploading local points to EE:\n')
    cat(cmdee, '\n')
    cat('\n\n  Check the progress of the tasks in: \n    https://code.earthengine.google.com/#\n\n')


    intCMD <- tryCatch(
      capture.output(
        system( cmdee , ignore.stdout = FALSE,
                ignore.stderr = FALSE,
                intern = TRUE)),
      error = function(e) e$message)

    cat(intCMD, sep = '\n')

    cond <- !any(grep('ERROR', intCMD))

    if(cond){
      taskid <- grep('Upload submitted', intCMD, value = TRUE)

      shinyalert(html = TRUE, type = "success",
                 title = paste0("Earth engine connected"),
                 text = paste0(' Task ID submitted. Please check your earth engine console <br>', taskid)
      )

    } else {
      errormessage <- paste0('Error: ', intCMD, '\n',
                             '\n1. Open a system terminal, and launch CoLa Python by typing in the console: ', py,
                             '\n2. In Python, type: \n import ee\n ee.Authenticate( ) ',
                             '\nee.Initialize(project="YOUR_PROJECT_NAME_HERE")')
      shinyalert(html = TRUE, type = "error",
                 title = paste0("Earth engine not connected. Try to run this in your command line:"),
                 text = errormessage)
    }
    #  ee.Authenticate()
    # ee.Initialize(project='gonzalezivan')
    #
  }
  ))


  session$onSessionEnded(function() {
    stopApp()
  })

} # close server


if (FALSE){ # if FALSE
  ## Debug
  if (TRUE){

    #leafletOutput("mymap", width = "100%", height = "100%")
    # proxy <- leafletProxy("mymap")
    # proxy %>% addCircleMarkers(lng = cmlng, lat = cmlat, group = "draw")


    # tempFolder <- '/data/temp/WH2023090803011605filecd6476238cc/'
    # setwd(tempFolder)
    # list.files()
    #
    # rv <<- list(
    #  tif_sp =terra::rast('in_points_MB2023090803012405filecd647c8b04d.tif'), # path
    #  pts_sp = sf::read_sf('out_simpts_VW2023090803012405filecd6cf4cf6d.shp'), # path
    #  lcc_sp =terra::rast('out_lcc_AL2023090803014605filecd6226e357c.tif'), # spatial object
    #  crk_sp =terra::rast('out_crk_.tif') # spatial object
    # )
    # rv$hs_sp <- 100 - rv$tif_sp
    #
    # rv$hs_rng <- range(rv$tif_sp[], na.rm = TRUE)
    # rv$tif_rng <- range(rv$tif_sp[], na.rm = TRUE)
    # rv$lcc_rng <- range(rv$lcc_sp[], na.rm = TRUE)
    # rv$crk_rng <- range(rv$crk_sp[], na.rm = TRUE)
    #
    #  ## Color pal
    # rv$hs_pal <-leaflet::colorNumeric(palette = "magma", reverse = TRUE,
    #              domain = rv$hs_rng, na.color = "transparent")
    # rv$tif_pal <-leaflet::colorNumeric(palette = "magma", reverse = TRUE,
    #              domain = rv$tif_rng, na.color = "transparent")
    # rv$lcc_pal <-leaflet::colorNumeric(palette = "magma", reverse = TRUE,
    #              domain = rv$lcc_rng, na.color = "transparent")
    # rv$crk_pal <-leaflet::colorNumeric(palette = "magma", reverse = TRUE,
    #               domain = rv$crk_rng, na.color = "transparent")
    # rv$hs <- rv$tif <- rv$lcc <- rv$crk <- 1
    # makeLL()

    # rv$sessionID <- sessionID; rv$tempFolder <- tempFolder
    #
    # llmap <- leaflet::leaflet() %>%leaflet::addTiles() %>%
    #  leaflet::addLayersControl(baseGroups = c("OpenStreetMap", "Esri.WorldImagery"),
    #          options = leaflet::layersControlOptions(collapsed = FALSE)) %>%
    #  leaflet::addProviderTiles( "Esri.WorldImagery", group = "Esri.WorldImagery" ) %>%
    #  setView(lng = 25, lat = -21, zoom = 5) %>%
    #  leaflet.extras::addDrawToolbar(targetGroup='draw', polylineOptions = FALSE,
    #                 rectangleOptions = FALSE, circleOptions = FALSE,
    #                 markerOptions = FALSE, circleMarkerOptions = FALSE,
    #                 editOptions = leaflet.extras::editToolbarOptions())
    # rv$llmap0 <- rv$llmap <- llmap
  }
} #  IF FALSE


# >> UI ---------------------------------------------------------------------------
{
  # https://cran.r-project.org/web/packages/dashboardthemes/vignettes/using_dashboardthemes.html

  css <- '.nav-tabs>li>a {
 font-family: "Lucida Sans", sans-serif;
 color: red;
}'


  ui <- shinydashboard::dashboardPage(
    ## Activate enable / disable buttons
    shinyjs::useShinyjs(),
    #header = shinydashboard::dashboardHeader(
    header = shinydashboardPlus::dashboardHeader(

      #   leftUi = tagList(
      #     dropdownBlock(
      #       id = "sessioninfo",
      #       title = "Session info",
      #       icon = icon("circle-info"),
      #       h4(#sessionID
      #         paste0('Session ID:', sessionID,
      #                ifelse(
      #                  COLA_SERVER == 0,
      #                  paste0('\nCOLA_DATA_PATH:', COLA_DATA_PATH,
      #                         '\nWorking directory:', getwd(),
      #                         '\nR-temp:', cola::adaptFilePath(tempdir())),
      #                  ''
      #                )
      #         )
      #       )
      #     )
      #   ),

      dropdownMenu(
        # https://fontawesome.com/search?q=delet&ip=classic&ic=free-collection
        type = "message", badgeStatus = "primary",
        messageItem('Session ID', message = sessionID, icon = icon('id-badge')),
        messageItem('COLA_DATA_PATH', message = COLA_DATA_PATH, icon = icon('laptop-file')),
        messageItem('Working directory', message = getwd(), icon = icon('folder')),
        messageItem('R-temp folder', message = cola::adaptFilePath(tempdir()), icon = icon('trash-can'))
      ),

      tags$li(class = "dropdown",
              style = "position: absolute; left: 35px; top: 7px; padding: 10px;",
              uiOutput("out_status")),

      #### TITLE ----
      title = paste0("ConnectingLandscapes ", COLA_VERSION)
      #,enable_rightsidebar = TRUE, rightSidebarIcon = "info-circle"
    ), # header


    # SIDEBAR ----
    sidebar =
      shinydashboard::dashboardSidebar(
        shinydashboard::sidebarMenu(
          id = "sidebarid",
          shinydashboard::menuItem("Home", tabName = "tab_home", icon = icon("house-user")),
          #HTML(paste("Habitat suitability <>", "resistance surface", sep="<br/>"))

          # https://fontawesome.com/search?q=edit&o=r&m=free

          menuItemOutput("taber"),
          menuItemOutput("tabee"),


          shinydashboard::menuItem(HTML(paste("Habitat suitability to", "resistance surface", sep="<br/>")),
                                   tabName = "tab_surface", icon = icon("angles-right")),

          conditionalPanel( 'input.sidebarid == "tab_surface"',
                            div(style = "margin-top: -10px"),
                            # textInput('name_tif_sur', label = '', value = "", width = NULL, placeholder = 'Habitat suitability name:'),
                            div(style = "margin-top: -10px"),
                            shiny::fileInput('in_sur_tif', 'Load Suitability',
                                             buttonLabel = 'Search', placeholder = 'No file',
                                             accept=c('.tif'),
                                             #accept= '.zip',
                                             multiple=FALSE),
                            div(style = "margin-top: -30px")
          ),

          shinydashboard::menuItem(HTML(paste("Customize resistance surface", sep="<br/>")),
                                   tabName = "tab_edit", icon = icon("pencil")),
          conditionalPanel( 'input.sidebarid == "tab_edit"',
                            div(style = "margin-top: -10px"),
                            # textInput('name_tif_edi', label = '', value = "", width = NULL, placeholder = 'Surface resistance name:'),
                            div(style = "margin-top: -10px"),
                            shiny::fileInput('in_edi_tif', 'Load resistance',
                                             buttonLabel = 'Search TIF', placeholder = 'No file',
                                             accept=c('.tif'),
                                             #accept= '.zip',
                                             multiple=FALSE),
                            div(style = "margin-top: -30px"),
                            shiny::fileInput('in_edi_shp', 'Load polygon', buttonLabel = 'Search',
                                             placeholder = 'INC SHP, DBF, SHX and PRJ ',
                                             accept=c('.shp','.dbf','.sbn','.sbx','.shx',".prj", '.zip', '.gpkg', '.SQLite', '.GeoJSON', '.csv', '.xy'),
                                             multiple=TRUE),
                            div(style = "margin-top: -30px")
          ),

          shinydashboard::menuItem("Create source points", tabName = "tab_points", icon = icon("map-pin")),
          conditionalPanel( 'input.sidebarid == "tab_points"',
                            div(style = "margin-top: -10px"),
                            # textInput('name_hs_pts', label = '', value = "", width = NULL, placeholder = 'Surface resistance name:'),
                            # div(style = "margin-top: -20px"),
                            shiny::fileInput('in_points_hs', 'Suitability TIF:',
                                             buttonLabel = 'Search TIF', placeholder = 'No file',
                                             accept=c('.tif'),
                                             #accept= '.zip',
                                             multiple=FALSE),
                            div(style = "margin-top: -30px"),
                            # ),
                            # conditionalPanel( 'input.sidebarid == "tab_points"',
                            div(style = "margin-top: -10px"),

                            # textInput('name_tif_pts', label = '', value = "", width = NULL, placeholder = 'Surface resistance name:'),
                            div(style = "margin-top: -10px"),
                            shiny::fileInput('in_points_tif', 'Resistance TIF:',
                                             buttonLabel = 'Search TIF', placeholder = 'No file',
                                             accept=c('.tif'),
                                             #accept= '.zip',
                                             multiple=FALSE),
                            div(style = "margin-top: -30px"),
          ),

          shinydashboard::menuItem("Cost distance matrix", tabName = "tab_distance", icon = icon("border-all")),
          conditionalPanel( 'input.sidebarid == "tab_distance"',
                            div(style = "margin-top: -10px"),
                            # textInput('name_tif_dst', label = '', value = "", width = NULL, placeholder = 'Surface resistance name:'),
                            div(style = "margin-top: -10px"),
                            shiny::fileInput('in_dist_tif', 'Load resistance',
                                             buttonLabel = 'Search TIF', placeholder = 'No file',
                                             accept=c('.tif'), multiple=FALSE),
                            div(style = "margin-top: -30px"),
                            # textInput('name_pts_dst', label = '', value = "", width = NULL, placeholder = 'Points name:'),
                            shiny::fileInput('in_shp', 'Load points files', buttonLabel = 'Search',
                                             placeholder = 'INC SHP, DBF, SHX and PRJ ',
                                             accept=c('.shp','.dbf','.sbn','.sbx','.shx',".prj", '.zip', '.gpkg', '.SQLite', '.GeoJSON', '.csv', '.xy'),
                                             multiple=TRUE),
                            div(style = "margin-top: -30px"),
                            # actionButton("dist_shp", "Load points!"),

          ),

          shinydashboard::menuItem("CDPOP", tabName = "tab_cdpop", icon = icon("hippo")),
          conditionalPanel( 'input.sidebarid == "tab_cdpop"',
                            div(style = "margin-top: -10px"),
                            # textInput('name_tif_crk', label = '', value = "", width = NULL, placeholder = 'Surface resistance name:'),
                            div(style = "margin-top: -10px"),
                            shiny::fileInput('in_cdpop_tif', 'Load resistance',
                                             buttonLabel = 'Search TIF', placeholder = 'No file',
                                             accept=c('.tif'), multiple=FALSE),
                            div(style = "margin-top: -50px"),
                            # textInput('name_pts_ccrk', label = '', value = "", width = NULL, placeholder = 'Points name:'),
                            shiny::fileInput('in_cdpop_shp', 'Load SHP files', buttonLabel = 'Search',
                                             placeholder = 'INC SHP, DBF, SHX and PRJ',
                                             accept=c('.shp','.dbf','.sbn','.sbx','.shx',".prj", '.zip', '.gpkg', '.SQLite', '.GeoJSON', '.csv', '.xy'),
                                             multiple=TRUE),
                            div(style = "margin-top: -30px"),
                            #actionButton("dist_shp", "Load points!"),
          ),
          #shinydashboard::menuItem(HTML(paste("Landscape genetics", "mapping tools", sep="<br/>")),
          #     tabName = "tab_genetics", icon = icon("route")),

          shinydashboard::menuItem(HTML(paste("Connectivity - kernels")), # sep="<br/>"
                                   tabName = "tab_kernels", icon = icon("rainbow")),
          conditionalPanel( 'input.sidebarid == "tab_kernels"',
                            div(style = "margin-top: -10px"),
                            # textInput('name_tif_crk', label = '', value = "", width = NULL, placeholder = 'Surface resistance name:'),
                            div(style = "margin-top: -10px"),
                            shiny::fileInput('in_crk_tif', 'Load resistance',
                                             buttonLabel = 'Search TIF', placeholder = 'No file',
                                             accept=c('.tif'), multiple=FALSE),
                            div(style = "margin-top: -50px"),
                            # textInput('name_pts_crk', label = '', value = "", width = NULL, placeholder = 'Points name:'),
                            shiny::fileInput('in_shp', 'Load points files (all)', buttonLabel = 'Search',
                                             placeholder = 'INC SHP, DBF, SHX and PRJ',
                                             accept=c('.shp','.dbf','.sbn','.sbx','.shx',".prj", '.zip', '.gpkg', '.SQLite', '.GeoJSON', '.csv', '.xy'),
                                             multiple=TRUE),
                            div(style = "margin-top: -30px"),
                            #actionButton("dist_shp", "Load points!"),
          ),

          shinydashboard::menuItem("Connectivity - corridors", tabName = "tab_corridors", icon = icon("route")),
          conditionalPanel( 'input.sidebarid == "tab_corridors"',
                            div(style = "margin-top: -10px"),
                            # textInput('name_tif_lcc', label = '', value = "", width = NULL, placeholder = 'Surface resistance name:'),
                            div(style = "margin-top: -10px"),
                            shiny::fileInput('in_lcc_tif', 'Load resistance',
                                             buttonLabel = 'Search TIF', placeholder = 'No file',
                                             accept=c('.tif'), multiple=FALSE),
                            div(style = "margin-top: -50px"),
                            # textInput('name_pts_lcc', label = '', value = "", width = NULL, placeholder = 'Points name:'),
                            div(style = "margin-top: -10px"),
                            shiny::fileInput('in_shp', 'Load points files (all)', buttonLabel = 'Search',
                                             placeholder = 'INC SHP, DBF, SHX and PRJ ',
                                             accept=c('.shp','.dbf','.sbn','.sbx','.shx',".prj", '.zip', '.gpkg', '.SQLite', '.GeoJSON', '.csv', '.xy'),
                                             multiple=TRUE),
                            div(style = "margin-top: -30px"),
                            #actionButton("dist_shp", "Load points!"),
          ),

          #shinydashboard::menuItem("Plotting", tabName = "tab_plotting", icon = icon("image")),
          #shinydashboard::menuItem("Mapping", tabName = "tab_maping", icon = icon("map")),
          shinydashboard::menuItem("Connectivity - prioritization",
                                   tabName = "tab_priori", icon = icon("trophy")),
          conditionalPanel( 'input.sidebarid == "tab_priori"',
                            div(style = "margin-top: -10px"),
                            # textInput('name_tif_pri', label = '', value = "", width = NULL, placeholder = 'Surface resistance name:'),
                            div(style = "margin-top: -10px"),
                            shiny::fileInput('in_pri_tif', 'Load resistance',
                                             buttonLabel = 'Search TIF', placeholder = 'No file',
                                             accept=c('.tif'),
                                             #accept= '.zip',
                                             multiple=FALSE),
                            div(style = "margin-top: -50px"),
                            # textInput('name_pri_lcc', label = '', value = "", width = NULL, placeholder = 'Corridors name:'),
                            # div(style = "margin-top: -10px"),
                            shiny::fileInput('in_pri_crk', 'Load kernels',
                                             buttonLabel = 'Search TIF', placeholder = 'No file',
                                             accept = c('.tif', '.csv'), multiple = TRUE),
                            div(style = "margin-top: -50px"),
                            # textInput('name_pri_crk', label = '', value = "", width = NULL, placeholder = 'Kernels name:'),
                            shiny::fileInput('in_pri_lcc', 'Load corridors',
                                             buttonLabel = 'Search TIF', placeholder = 'No file',
                                             accept=c('.tif'), multiple=FALSE),
                            # div(style = "margin-top: -10px"),
                            div(style = "margin-top: -30px"),
                            #actionButton("dist_shp", "Load points!"),
          ),


          shinydashboard::menuItem("Compare results", tabName = "tab_compare", icon = icon("clone")),
          conditionalPanel( 'input.sidebarid == "tab_compare"',
                            # div(style = "margin-top: -30px"),
                            # div(style = "margin-top: -10px"),
                            # textInput('field_shp_com', label = '', value = "",
                            #      width = NULL, placeholder = 'Shapefile name'),
                            # div(style = "margin-top: -10px"),
                            shiny::fileInput('in_com_shp', 'Load polygon', buttonLabel = 'Search',
                                             placeholder = 'INC SHP, DBF, SHX and PRJ ',
                                             accept=c('.shp','.dbf','.sbn','.sbx','.shx',".prj", '.zip', '.gpkg', '.SQLite', '.GeoJSON', '.csv', '.xy'),
                                             multiple=TRUE),
                            div(style = "margin-top: -40px"),
                            shiny::fileInput('in_com_crk', 'Load kernels',
                                             buttonLabel = 'Search TIF', placeholder = 'No file',
                                             accept=c('.tif'), multiple=FALSE),
                            div(style = "margin-top: -40px"),
                            # textInput('name_com_lcc', label = '', value = "",
                            #      width = NULL, placeholder = 'Corridors name:'),
                            # div(style = "margin-top: -50px"),
                            # textInput('name_com_crk', label = '', value = "",
                            #      width = NULL, placeholder = 'Kernels name:'),
                            shiny::fileInput('in_com_lcc', 'Load corridors',
                                             buttonLabel = 'Search TIF', placeholder = 'No file',
                                             accept=c('.tif'), multiple=FALSE),
                            div(style = "margin-top: -30px")
          ),
          shinydashboard::menuItem("Assign coords", tabName = "tab_coords", icon = icon("globe")),
          shinydashboard::menuItem("App demo slides", tabName = "tab_pdf", icon = icon("file")),
          shinydashboard::menuItem("Run locally", tabName = "tab_local", icon = icon("code-fork"))
          #,
          # menuItem("Local paths", tabName = "tab_paths", icon = icon("python"))
          # shinydashboard::menuItem("Page 1", tabName = "page1"),
          # conditionalPanel(
          #  'input.sidebarid == "page1"',
          #  sliderInput("bins", "Number of bins:", min = 1, max = 50, value = 30),
          #  selectInput("title", "Select plot title:", choices = c("Hist of x", "Histogram of x"))
          # ),

          # conditionalPanel(
          #  'input.sidebarid <> "pagex"',
          #  verbatimTextOutput("outext")
          # ),
          #shinydashboard::menuItem("Page 2", tabName = "page2")
          # tabhome tabsurface tab_points tab_distance tab_cdpop
          # tab_corridors tab_kernels tab_plotting tab_Mapping tab_priori tab_genetics tablocal
        )
      ),

    # BODY ----
    body =
      shinydashboard::dashboardBody(
        dashboardthemes::shinyDashboardThemes(
          theme = "grey_dark"
        ),
        tags$style(HTML("
        .no-gap > * {
        margin-bottom: 2px !important; /* Reduce vertical gap */
      }
  .tabbable > .nav > li > a {background-color: grey; color:white;}
 ")),
        #         tags$head(tags$style(HTML('
        # .box {margin-top: 2px;margin-left: 0px; margin-right: 0px; margin-bottom:2px;padding:-10px}
        # div {padding: 0 !important;}'
        #         ))),
        shinydashboard::tabItems(

          # UI Tabs ----

          # tab_home tab_surface tab_points tab_distance tab_cdpop
          # tab_corridors tab_kernels tab_plotting tab_Mapping tab_priori tab_genetics tablocal
          shinydashboard::tabItem(
            'tab_home',
            fluidPage(

              # UI TOOLTIPS   ++++ ----
              bsTooltip(id = 'restoreSession', title = 'Restore session if exists in your DATA COLA PATH', placement = 'top'),
              bsTooltip(id = 'session2restore', title = 'Write the Cola session ID here', placement = 'top'),
              bsTooltip(id = 'removeUserData', title = 'Remove your session data. Thanks!', placement = 'top'),



              bsTooltip(id = 'in_sur_3', title = 'The lower value on the input raster to cut off. Pixels with values under the given number will be ignored.'),
              bsTooltip(id = 'in_sur_4', title = 'The upper value on the input raster to cut off. Pixels with values under the given number will be ignored.'),
              bsTooltip(id = 'in_sur_5', title = 'This is the maximum resistance value after transformation from suitability.'),
              bsTooltip(id = 'in_sur_6', title = 'The shape value determines the relationship between suitability and resistance. For a linear relationship, use a value close to 0, such as 0.01. Positive values result in a greater increase in resistance as suitability declines. This is appropriate for animals that are more sensitive to the matrix in between habitats. Negative values result in a smaller increase in resistance as suitability declines.'),
              bsTooltip(id = 'in_sur_7', title = 'The no data value of the input raster. This value will be extracted form the raster if not provided'),
              bsTooltip(id = 'in_name_hs', title = 'Name of the layer to use'),
              bsTooltip(id = 'out_name_sur', title = 'Name of the output'),
              bsTooltip(id = 'h2r', title = 'Run the function'),
              bsTooltip(id = 'tifDwn', title = 'Download TIF raster layer'),
              bsTooltip(id = 'h2rsample', title = 'Load sample data from Hearn et al. 2018. Biol. Conserv. 222(2018), 232-240. '),
              bsTooltip(id = 'in_sur_tif', title = 'Load habitat suitability georreferenced raster. Not LonLat projection allowed'),
              bsTooltip(id = 'in_edi_tif', title = 'Load surface resistance georreferenced raster. Not LonLat projection allowed'),
              bsTooltip(id = 'in_edi_shp', title = 'Load polygon for editing your surface resistance'),
              bsTooltip(id = 'in_edi_val', title = 'Value to add/replace the resistance layer. Use a positive or negative single value other than 0. Please remove existing polygons before running again.' ),
              bsTooltip(id = 'in_edi_wid', title = 'Width to buffer lines geometries in pixel units'),
              bsTooltip(id = 'in_edi_che', title = 'Rasterize all touched pixels?'),
              bsTooltip(id = 'edi', title = 'Add values to the raster layers. The resulting layer will show only raster values greater than 1.'),
              bsTooltip(id = 'rpl', title = 'Value to assign on the overlapping pixels. The resulting layer will show only raster values greater than 1.'),
              bsTooltip(id = 'editifDwn', title = 'Download TIF raster layer'),
              bsTooltip(id = 'in_points_3', title = 'The lower value of the pixels in the raster to consider to simulate the points.'),
              bsTooltip(id = 'in_points_4', title = 'The upper value of the pixels in the raster to consider to simulate the points.'),
              bsTooltip(id = 'in_points_5', title = 'Number of points to simulate'),
              bsTooltip(id = 'in_points_ly', title = 'Layer to use for simulating the points', placement = 'top'),
              bsTooltip(id = 'out_name_pts', title = 'Name of the output'),
              bsTooltip(id = 'points_py', title = 'Simulate points'),
              bsTooltip(id = 'ptsDwn', title = 'Download ZIP file of Shapefile point layer'),
              bsTooltip(id = 'in_points_hs', title = 'Load habitat suitability resistance georreferenced raster. Not LonLat projection allowed'),
              bsTooltip(id = 'in_points_tif', title = 'Load vectorial point layer'),
              bsTooltip(id = 'in_dist_3', title = 'Cost distance threshold'),
              bsTooltip(id = 'out_name_dst', title = 'New matrix name'),
              bsTooltip(id = 'dist_py', title = 'Calculate cost-distance matrix'),
              bsTooltip(id = 'csvDwn', title = 'Download CSV matrix'),
              bsTooltip(id = 'in_dist_tif', title = 'Load surface resistance georreferenced raster. Not LonLat projection allowed'),
              bsTooltip(id = 'in_dist_shp', title = 'Load vectorial point layer'),
              bsTooltip(id = 'cdpop_mort', title = 'Use mortality from the resistance layer? Values will be scaled between 0 and 100%'),
              bsTooltip(id = 'in_cdpop_tif', title = 'Upload a resistance that can be used as mortality layer'),
              bsTooltip(id = 'in_name_sur_cdp', title = 'Resistance layer used as mortality'),

              bsTooltip(id = 'run_cdpop', title = 'Tun CDPOP simulation'),
              bsTooltip(id = 'cdpDwn', title = 'Download ZIP resulting files'),
              bsTooltip(id = 'cdpop_ans_yy', title = 'The generation you want to plot'),
              bsTooltip(id = 'mapcdpop', title = 'Interpolate the selected generation into a map'),
              bsTooltip(id = 'in_cdp_pr', title = 'Percentage of current points to randomly be empty. Empty locations can be filled by new individuals'),
              bsTooltip(id = 'in_cdpop_par', title = 'Load CDPOP CSV parameters files'),
              bsTooltip(id = 'in_cdpop_pardef', title = 'Load default CDPOP CSV parameters files'),
              bsTooltip(id = 'in_crk_tif', title = 'Load surface resistance georreferenced raster. Not LonLat projection allowed'),
              bsTooltip(id = 'in_crk_shp', title = 'Load vectorial point layer'),
              bsTooltip(id = 'in_crk_4', placement = 'left', title = 'In cost units. This is the maximum distance to consider when calculating kernels and should correspond to the maximum dispersal distance of the focal species. Values greater than this will be converted to 0 before summing kernels. For example, if the maximum dispersal distance of the focal species is 10 km, set this value to 10000.'),
              bsTooltip(id = 'in_crk_5', placement = 'top',  title = 'This determines how the probability of dispersal declines with distance from the focal point. "linear" implements the function 1 - (1/dThreshold) * d where dThreshold is the specified distance threshold and d is the distance from the focal point. "gaussian" implements the function exp(-1*((d**2)/(2*(dispScale**2)))) where d is the distance from the focal point and dispScale is equal to dThreshold/4, or is set from the half distance. "exponential" implements the negative exponential 2^(-d/half) = exp(-k*d), k = ln(2)/half (Saura & Pascual-Hortal, Conefor), with half = dThreshold/4 unless a half distance is given. Every kernel is 0 beyond dThreshold.'),
              bsTooltip(id = 'in_crk_h', placement = 'top', title = 'Gaussian and exponential only. In cost units, the distance at which the kernel falls to 0.5 (dispersal probability 0.5). Leave blank for the default: dThreshold/4 for exponential, dispScale = dThreshold/4 for gaussian. From a mean dispersal distance m: gaussian half ~ 0.94 * m, exponential half ~ 0.69 * m (0.35 * m if m is the mean distance to 2D settlement points), with m the mean of the full kernel. From a maximum dispersal distance (about the 95th percentile): gaussian half ~ 0.48 * max, exponential ~ 0.23 * max. Keep dThreshold at least 4 * half. Not used by the heavy option.'),
              bsTooltip(id = 'in_crk_t', placement = 'top', title = 'Transform the kernel volume as done in UNICOR. If NO, kernel volume is ignored'),
              bsTooltip(id = 'in_crk_6', title = 'If 1, the default, the resistant kernel value at the origin is 1 and no kernel volume transformation is applied. If > 1, the parameter value is used to scale distance values by a constant that is determined by the equation kVol * 3/(pi*dThreshold**2) where kVol is the kernel volume parameter, dThreshold is the specified distance threshold, and pi is the mathematical constant pi. The constant is then multiplied by the distances to the focal point resulting in a scaled kernel volume.'),
              bsTooltip(id = 'in_name_sur_crk', title = 'Resistance layer to use for kernels'),
              bsTooltip(id = 'out_name_crk', title = 'Name of the new layer'),
              bsTooltip(id = 'crk', title = 'Run the cumulative resistance kernels'),
              bsTooltip(id = 'crkDwn', title = 'Download TIF raster layer'),
              bsTooltip(id = 'in_lcc_tif', title = 'Load surface resistance georreferenced raster. Not LonLat projection allowed'),
              bsTooltip(id = 'in_lcc_shp', title = 'Load vectorial point layer'),
              bsTooltip(id = 'in_lcc_4', title = 'This is the maximum distance to consider when calculating corridors and should correspond to the maximum dispersal distance of the focal species. For example, if the maximum dispersal distance of the focal species is 10 km, set this value to 10000. Values greater than this will be converted to 0 before summing corridors.'),
              bsTooltip(id = 'in_lcc_5', title = 'The width of the window, in the number of cells, is used to smooth the output corridor surface. If no smoothing is desired, set it to 0. This parameter allows backward compatibility with the original UNICOR functionality, which runs a smoothing window over the least-cost path surface.'),
              bsTooltip(id = 'in_lcc_6', title = 'In cost units. This is the distance beyond the least-cost path that an animal might traverse when moving between source points. Larger values result in wider corridors.'),
              bsTooltip(id = 'in_name_sur_lcc', title = 'Corridors to use'),
              bsTooltip(id = 'out_name_lcc', title = 'New corridors layer name'),
              bsTooltip(id = 'lcc', title = 'Get corridors'),
              bsTooltip(id = 'lcc2', title = 'Run memory safe corridors. Slower but safer for big landscapes'),
              bsTooltip(id = 'lccDwn', title = 'Download TIF raster layer'),
              bsTooltip(id = 'pri_slider', title = 'Quantile to convert kernel layers into binary patches. Higher values select better quality but less area. 0.1 ignores 10% of the lowest pixels, and maintain 90% of higher pixels. 0.9 ignores 90% of the lowest pixels and keeps only 10% of the higher ones. '),
              bsTooltip(id = 'in_pri_5', title = 'Threshold to convert kernels into patches. Must be between 0.01 and 0.99'),
              bsTooltip(id = 'in_pri_6', title = 'Corridor tolerance for the corridors. Must be the same used for creating the corridors'),
              bsTooltip(id = 'in_name_lcc_pri', title = 'Corridor layer to use'),
              bsTooltip(id = 'in_name_crk_pri', title = 'Kernel layer to use'),
              bsTooltip(id = 'out_name_pri', title = 'New results name'),
              bsTooltip(id = 'pri', title = 'Run the prioritization. Only run this tool if you have more than two isolated patches on the kernels layers.'),
              bsTooltip(id = 'in_pr_tif', title = 'Load surface resistance georreferenced raster. Not LonLat projection allowed'),
              bsTooltip(id = 'in_pri_lcc', title = 'Load corridors georreferenced raster. Not LonLat projection allowed'),
              bsTooltip(id = 'in_pri_crk', title = 'Load kernels georreferenced raster. Not LonLat projection allowed'),
              bsTooltip(id = 'in_com_ly', title = 'The type of layer to compare', placement = 'top'),
              bsTooltip(id = 'com_py', title = 'Run the comparisson modue'),
              bsTooltip(id = 'comDwn', title = 'Download ZIP compressed TIF raster layers'),
              bsTooltip(id = 'in_com_shp', title = 'Load vectorial polygon layer for summarizing the comparisson'),
              bsTooltip(id = 'in_com_lcc', title = 'Load corridors georreferenced raster. Not LonLat projection allowed'),
              bsTooltip(id = 'in_com_crk', title = 'Load kernels georreferenced raster. Not LonLat projection allowed'),
              bsTooltip(id = 'in_uncrs_tif', title = 'Load raster layer'),
              bsTooltip(id = 'in_uncrs_pts', title = 'Load vectorial point layer'),
              bsTooltip(id = 'sel_crs', title = 'Select a coordinates system vectorial layer', placement = 'top'),
              bsTooltip(id = 'coo_tif', title = 'Assign selected coordinate system to the raster layer'),
              bsTooltip(id = 'sel_crsvect', title = 'Select a coordinates system for the raster', placement = 'top'),
              bsTooltip(id = 'coo_pts', title = 'Assign selected coordinate system to the vector layer'),


              # trigger: hover, click, focus // options = list(container = "body") # Prevents clipping
              bsTooltip(id = 'in_ee_project', title = 'Username used to connect Google Earth Engine'),
              bsTooltip(id = 'vout_eeinfo', title = 'Consumption monthly quota is usually 150h (900m, 540,000s) EECU'),
              bsTooltip(id = 'in_ee_connect', title = 'Check connection with Earth engine', placement = 'top'),
              bsTooltip(id = 'ee_userquota', title = 'Username'),
              bsTooltip(id = 'ee_quota', title = 'Check quota'),

              bsTooltip(id = 'ee_eeptspath', title = 'Name and path of GEE feature file to be written', placement = 'top'),
              bsTooltip(id = 'ee_localfile', title = 'Spatial files to be uploaded into Google Earth Engine. If is not diplayed correctly, it would have a specific projection not recognized in GEE. Consider using a different projection.', placement = 'top'),
              bsTooltip(id = 'ee_absmet', title = 'Method to simulate absences', placement = 'top'),
              bsTooltip(id = 'ee_numabs', title = 'Number of absences to simulate, either as number of percentage of the layer points. Requiers the % symbol if is percentage (80% or 100%)'),
              bsTooltip(id = 'ee_blocksize', title = 'Pixel size in meters, if the absences simulation method is Blocks or Environmental'),

              bsTooltip(id = 'ee_preabsfield', title = paste0('Column with the training data (0, 1). If no columns has 1-0, then a "preabs" is created and assigns 1 to all the features.',
                                                              ' This condition requires the user to simulate absences, and an equal number of points are suggested'), placement = 'top'),

              bsTooltip(id = 'ee_buffabsloc', title = 'Distance to be applied as buffer in degrees. Use the same number in the *Extraction* module'),
              bsTooltip(id = 'filein', title = 'Select the spatial file (.shp, .gpkg, or .csv). If CSV is used, add a coma and EPSG code next (e.g. C:/path/file.csv,EPSG:4326)'),
              bsTooltip(id = 'ee_fcupload', title = 'Upload file to Earth Engine. If the layer is not displayed correctly on the map, it might have a specific projection not recognized in GEE. Is adviced to use a differen projection.', placement = 'top'),

              #bsTooltip(id = 'in_eeloadcovs', title = 'File with parameters', placement = 'top'),
              bsTooltip(id = 'in_eeloadcovssample', title = 'Load sample file', placement = 'top'),
              bsTooltip(id = 'in_eetablecovs1save', title = 'Save parameters table', placement = 'top'),

              bsTooltip(id = 'in_eecovlc', title = 'Land cover types to include', placement = 'top'),
              bsTooltip(id = 'in_eeabs', title = 'Number of pseudoabsences to simulate. Will add features with 0 in the preabs field, leaving 1 to the remaining features', placement = 'top'),
              bsTooltip(id = 'in_eeruncovs', title = 'Run covariates extraction', placement = 'top'),

              bsTooltip(id = 'in_eeexp_aoi', title = 'Path to GEE asset containing the study area geometry'),
              bsTooltip(id = 'in_eeexp_eepath', title = 'Path to GEE folder where a subfolder with results will be created. An empty folder is prefered'),
              bsTooltip(id = 'in_eeexp_yy', title = 'Temporal range of the MODIS extraction'),
              bsTooltip(id = 'in_eeexp_label', title = 'Label to use as extraction name. e.g. (Puma, or Borneo)'),
              bsTooltip(id = 'in_eeexp_targetyear', title = 'Year to predict the species distribution'),
              bsTooltip(id = 'in_eeexp_gap', title = 'Prior years used for gap-fill'),
              bsTooltip(id = 'in_eeexp_maxconc', title = 'Number of concurrent task on GEE'),
              bsTooltip(id = 'in_eeexp_tiles', title = 'Degrees used as buffer to the study area.'),
              bsTooltip(id = 'in_eeexp_scale', title = 'Pixel size of the resulting MODIS imagery'),
              bsTooltip(id = 'in_eeexp_crs', title = 'Coordinate reference system. Requires ESPG code format'),
              bsTooltip(id = 'in_eeexp_checkbox', title = 'Only provide the code? You can run it on your console'),
              bsTooltip(id = 'in_eeexp_gomodistest', title = 'Run test'),
              bsTooltip(id = 'in_eeexp_gomodis', title = 'Run first step of MODIS extraction. Keep same parameters for B and C. Creates the output {GEE_ASSETS}/{SPECIES}_SDM_modis_{SCALE}m_{TARGET_YEAR}'),
              bsTooltip(id = 'in_eeexp_gogaptest', title = 'Run test'),
              bsTooltip(id = 'in_eeexp_gogaps', title = 'Run second step of MODIS extraction, filling gaps. Requires step A to be finished'),
              bsTooltip(id = 'in_eeexp_gometricstest', title = 'Run test'),
              bsTooltip(id = 'in_eeexp_gometrics', title = 'Calculate spatial metrics of MODIS imagery. Requires step B to be finished. Creates the output {GEE_ASSETS}/{SPECIES}_SDM_modis_{SCALE}m_{TARGET_YEAR}/metrics'),
              bsTooltip(id = 'in_eeext_label', title = 'Label to use as extraction name. e.g. (Puma, or Borneo)'),
              bsTooltip(id = 'in_eeext_geepath', title = 'Path to GEE folder where a MODIS datasets exists. Should be same as *Export* module'),
              bsTooltip(id = 'in_eeext_occasset', title = 'Path to GEE points dataset. Must include the date field in numeric format (yyyy), and a presence/absence column'),
              bsTooltip(id = 'in_eeext_colname', title = 'Name with the presence/absence column. Needs to have 0/1 numeric format'),
              bsTooltip(id = 'in_eeext_aoi', title = 'Path to GEE asset containing the study area geometry'),
              bsTooltip(id = 'in_eeext_modelid', title = 'Unique model ID to add as sufix to the folder, specific to the ocurrence dataset (e.g. pumacolombia, orangutan)'),
              bsTooltip(id = 'folderext', title = 'Local folder where training  files will be saved'),
              bsTooltip(id = 'in_eeext_localpath', title = 'Local folder where log and train files will be saved'),
              bsTooltip(id = 'in_eeext_yy', title = 'Data range to extract values'),
              bsTooltip(id = 'in_eeext_mode', title = 'Execution mode'),
              bsTooltip(id = 'in_eeext_batchyear', title = 'Year for single-batch test run'),
              bsTooltip(id = 'in_eeext_batchnum', title = 'Batch number for single-batch test run'),
              bsTooltip(id = 'in_eeext_batchsize', title = 'Number of points for each batch'),
              bsTooltip(id = 'in_eeext_maxconc', title = 'Max concurrent GEE tasks'),
              bsTooltip(id = 'in_eeext_gap', title = 'Prior years used for gap-fill'),
              bsTooltip(id = 'in_eeext_scale', title = 'Export scale in metres'),
              # bsTooltip(id = 'in_eeext_pbuffer', title = 'Buffer around each point for predictor stack (m)'),
              bsTooltip(id = 'in_eeext_go', title = 'Extract values at points locations from MODIS stack. Creates the output {GEE_ASSETS}/{SPECIES}_SDM_modis_{SCALE}m_exports_{MODEL_ID}'),
              bsTooltip(id = 'in_eeext_checkbox', title = 'Only provide the code? You can run it on your console'),
              bsTooltip(id = 'in_eetra_label', title = 'Label to use as extraction name. e.g. (Puma, or Borneo). Must match with *Extraction* module'),
              bsTooltip(id = 'in_eetra_modelid', title = 'Unique model ID to add as sufix to the folder, specific to the ocurrence dataset (e.g. pumacolombia, orangutan)'),
              bsTooltip(id = 'in_eetra_path', title = 'Path to GEE folder where a MODIS datasets exists. Should be same as *Export* module'),
              bsTooltip(id = 'in_eetra_colname', title = 'Column in the points dataset with the 0/1 values. '),
              bsTooltip(id = 'in_eetra_modex', title = 'Type of run: test or full.'),
              bsTooltip(id = 'foldertra', title = 'Local folder where log files will be saved'),
              bsTooltip(id = 'in_eetra_localpath', title = 'Local folder where files will be saved'),
              bsTooltip(id = 'in_eetra_impthr', title = 'Relative importance threshold for feature pruning'),
              bsTooltip(id = 'in_eetra_catthr', title = 'Max unique values to treat a variable as categorical'),
              bsTooltip(id = 'in_eetra_go', title = 'Run model training / fitting. Creates the output {GEE_ASSETS}/{MODEL_ID}_RF_classifier'),
              bsTooltip(id = 'in_eetra_checkbox', title = 'Only provide the code? You can run it on your console'),
              bsTooltip(id = 'in_eepre_label', title = 'Same label as the *Extraction* module'),
              bsTooltip(id = 'in_eepre_modelid', title = 'Same model ID as *Extraction*'),
              bsTooltip(id = 'in_eepre_runmode', title = 'Type of run: test or full.'),
              bsTooltip(id = 'in_eepre_path', title = 'Path to GEE folder where a MODIS datasets exists. Must be same as *Export* module'),
              bsTooltip(id = 'in_eepre_aoi', title = 'Path to GEE asset with the extraction region. Must be same as *Export* module'),
              bsTooltip(id = 'in_eepre_yy', title = 'Year to predict the species distribution. Must be inclued in the *Export*'),
              bsTooltip(id = 'in_eepre_maxconc', title = 'Number of concurrent task on GEE'),
              bsTooltip(id = 'in_eepre_tiles', title = 'Degrees used as buffer to the study area. Must match to *Export* module'),
              bsTooltip(id = 'in_eepre_scale', title = 'Pixel size of the final suitability map. '),
              bsTooltip(id = 'in_eepre_crs', title = 'Coordinate reference system. Requires ESPG code format'),
              bsTooltip(id = 'in_eepre_checkbox', title = 'Only provide the code? You can run it on your console'),
              bsTooltip(id = 'in_eepre_target', title = 'Year to predict the species distribution. Must be inclued in the *Export*'),
              bsTooltip(id = 'in_eepre_go', title = 'Run model prediction. It will create the output  {GEE_ASSETS}/{MODEL_ID}_prediction_{TARGET_YEAR}/{MODEL_ID}_suitability_{TARGET_YEAR}_{tile}'),

              bsTooltip(id = 'in_eepre_go', title = 'Run model prediction. It will create the output  {GEE_ASSETS}/{MODEL_ID}_prediction_{TARGET_YEAR}/{MODEL_ID}_suitability_{TARGET_YEAR}_{tile}'),
              bsTooltip(id = 'in_eedow_path', title = 'Path to GEE folder where a MODIS datasets exists. Must be same as *Export* module'),
              bsTooltip(id = 'in_eedow_aoi', title = 'Path to GEE asset with the extraction region. Must be same as *Export* module'),
              bsTooltip(id = 'in_eedow_drive', title = 'Path in your Google Drive to be created with the results'),
              bsTooltip(id = 'in_eedow_prefix', title = 'Prefix in all exported files'),
              bsTooltip(id = 'in_eedow_modelid', title = 'Same model ID as *Extraction*'),
              bsTooltip(id = 'in_eedow_target', title = 'Year to predict the species distribution. Must match the *Export* module'),
              bsTooltip(id = 'in_eedow_go', title = 'Run model prediction. It will create the output  {GEE_ASSETS} / {MODEL_ID}_prediction_{TARGET_YEAR} / {MODEL_ID}_suitability_{TARGET_YEAR}_{tile} and will be saved in your folder My Drive/{GDFOLDER} / {PREF}_suitability_{YEAR}_...'),
              bsTooltip(id = 'in_eedow_checkbox', title = 'Only provide the code? You can run it on your console'),
              bsTooltip(id = 'in_eefull_geepath', title = 'Path to GEE folder where a subfolder with results will be created'),
              bsTooltip(id = 'in_eefull_gdfolder', title = 'Folder name in Google Drive to export the images'),
              bsTooltip(id = 'in_eefull_aoi', title = 'Path to GEE asset containing the study area geometry'),
              bsTooltip(id = 'in_eefull_label', title = 'Label to use as extraction name. e.g. (Puma, or Borneo)'),
              bsTooltip(id = 'in_eefull_yy', title = 'Temporal range of the MODIS extraction'),
              bsTooltip(id = 'in_eefull_source', title = 'Imagery source to use as predictors: MODIS 250m, Harmonized Landsat Sentile (HLS) at from Landsat or Sentinel, and  Google embedings', placement = 'top'),
              bsTooltip(id = 'in_eefull_targetyear', title = 'Year to predict the species distribution. Must match the *Export* module'),
              bsTooltip(id = 'in_eefull_gap', title = 'Prior years used for gap-fill'),
              bsTooltip(id = 'in_eefull_maxconc', title = 'Number of concurrent task on GEE'),
              bsTooltip(id = 'in_eefull_tiles', title = 'Degrees used as buffer to the study area.'),
              bsTooltip(id = 'in_eefull_scale', title = 'Pixel size of the resulting MODIS imagery'),
              # bsTooltip(id = 'in_eefull_crs', title = 'Coordinate reference system. Requires ESPG code format'),
              bsTooltip(id = 'in_eefull_occasset', title = 'Path to GEE points dataset. Must include the date field in numeric format (yyyy), and a presence/absence column'),
              bsTooltip(id = 'in_eefull_colname', title = 'Name with the presence/absence column. Needs to have 0/1 numeric format'),
              bsTooltip(id = 'in_eefull_modelid', title = 'Unique model ID to add as sufix to the folder, specific to the ocurrence dataset (e.g. pumacolombia, orangutan)'),
              bsTooltip(id = 'folderfull', title = 'Select / create a local folder'),
              bsTooltip(id = 'in_eefull_localpath', title = 'Local folder where training files will be saved'),
              bsTooltip(id = 'in_eefull_modeext', title = 'Execution mode. single, full or resume'),
              bsTooltip(id = 'in_eefull_modepre', title = 'Execution mode. Type of run: test or full'),
              bsTooltip(id = 'in_eefull_batchsize', title = 'Number of points for each batch'),
              bsTooltip(id = 'in_eefull_batchyear', title = 'Batch number for single-batch test run'),
              bsTooltip(id = 'in_eefull_batchnum', title = 'Year for single-batch test run'),
              # bsTooltip(id = 'in_eefull_pbuffer', title = 'Buffer around each point for predictor stack (m)'),
              bsTooltip(id = 'in_eefull_modex', title = 'Type of algorithm. binary, multiclass, regression'),
              bsTooltip(id = 'in_eefull_impthr', title = 'Relative importance threshold for feature pruning'),
              bsTooltip(id = 'in_eefull_catthr', title = 'Max unique values to treat a variable as categorical'),
              bsTooltip(id = 'in_eefull_checkbox', title = 'Only provide the code? You can run it on your console'),
              bsTooltip(id = 'in_eefull_gdprefix', title = 'Prefix in the downloaded files'),
              bsTooltip(id = 'in_eefull_go', title = 'Run model prediction. It will create the output  {GEE_ASSETS} / {MODEL_ID}_prediction_{TARGET_YEAR} / {MODEL_ID}_suitability_{TARGET_YEAR}_{tile} and will be saved in your folder My Drive/{GDFOLDER} / {PREF}_suitability_{YEAR}_...'),
              bsTooltip(id = 'in_eefull_goexp', title = 'Saves MODIS imagery as EE assets. Creates EE asset.'),
              bsTooltip(id = 'in_eefull_gogap', title = 'Fill MODIS gaps from previous step. Creates EE asset.'),
              bsTooltip(id = 'in_eefull_gomet', title = 'Calculate MODIS metrics from previous step. Creates EE asset.'),
              bsTooltip(id = 'in_eefull_goext', title = 'Extract stack values at points coordinates. Creates EE asset.'),
              bsTooltip(id = 'in_eefull_gofit', title = 'Fits model. Creates EE asset and local file.'),
              bsTooltip(id = 'in_eefull_gopre', title = 'Predicts wall-to-wall from the fitted model. Creates EE asset.'),
              bsTooltip(id = 'in_eefull_godow', title = 'Download EE prediction into Google Drive raster layers.'),

              bsTooltip(id = 'in_eemos_localpath', title = 'Folder with the raster layers. Do not use backslash, only slash (/)'),
              bsTooltip(id = 'in_eemos_prefix', title = 'Pattern used to list layers. E.g. "cola.+tif" means "cola", then anything, then "tif". "tif$" means only files ending with "tif"'),
              bsTooltip(id = 'in_eemos_outfile', title = 'Resulting merged and projected raster layer.'),
              bsTooltip(id = 'in_eemos_cola', title = 'Import the layer as suitability in CoLa?'),
              bsTooltip(id = 'in_eemos_crs', title = 'Projected coordinate system of the final mosaic. E.g. ESRI:102028 or Asian South Albers Equal Area', placement = 'top'),
              bsTooltip(id = 'in_eemos_list', title = 'List layers in the folder with a giver pattern', placement = 'top'),
              bsTooltip(id = 'in_eemos_go', title = 'Mosaic/merge selected layers and reproject if a CRS is selected', placement = 'top'),

              bsTooltip(id = 'in_eemos_go', title = 'Mosaic/merge selected layers and reproject if a CRS is selected', placement = 'top'),

              bsTooltip(id = 'in_er_server', title = 'EarthRanger server name. Inckude "https://" at the beginning ', placement = 'bottom'),
              bsTooltip(id = 'in_er_username', title = 'EarthRanger username', placement = 'bottom'),
              bsTooltip(id = 'in_er_pwd', title = 'EarthRanger account password. Not saved locally', placement = 'bottom'),
              bsTooltip(id = 'in_er_subject', title = 'Species or subjects to query from the database', placement = 'bottom'),
              bsTooltip(id = 'in_er_localpath', title = 'Folder to store the the downloaded data. If not specified, layers will be saved in your CoLa folder', placement = 'bottom'),
              bsTooltip(id = 'in_er_localshp', title = 'Filename of the point layer. Not include folder. If not provided, a automatic name is given.', placement = 'bottom'),
              bsTooltip(id = 'in_er_crs', title = 'Projected coordinate system of point layer. If empty, estimates UTM projection based on the points centroid', placement = 'top'),
              bsTooltip(id = 'in_er_localtif', title = 'Filename of the raster layer. Not include folder. If not provided, a automatic name is given.', placement = 'bottom'),
              bsTooltip(id = 'in_er_resmeters', title = 'Pixel size in meters of the KDE', placement = 'bottom'),
              bsTooltip(id = 'in_er_dokde', title = 'Create Kernel Density Estimate (KDE)?', placement = 'bottom', trigger = "hover"),
              bsTooltip(id = 'in_er_loadcola', title = 'Load results in CoLa? If KDE made, under which type?', placement = 'bottom'),
              bsTooltip(id = 'in_er_savedir', title = 'Use a specific path and names for your results', placement = 'bottom', trigger = "hover"),

              #includeMarkdown("md_intro.md")
              tabsetPanel(
                type = "pills",
                tabPanel(
                  "Home",
                  h2(' '),
                  fluidRow(
                    h4(HTML(paste0('--  Your session ID is: <b>', sessionID, '</b>' ))),
                    column(width = 4,
                           actionButton(width = "100%",
                                        label = 'Restore session',
                                        'restoreSession')),
                    column(width = 4,
                           textInput(width = "100%",
                                     value = '', ## REMOVE
                                     placeholder = 'Restoring sessionID here...',
                                     label =  NULL,
                                     'session2restore')),
                    column(width = 4,
                           actionButton(width = "100%",
                                        label = 'Remove session',
                                        'removeUserData'))
                  ),
                  includeMarkdown(
                    system.file(package = 'cola', 'docs/md_intro.md')
                  )),
                tabPanel(
                  "How it works",

                  h3('The diagram of the DSS elements'),
                  tags$div(
                    class = "container",
                    rowx(
                      #col(6, htmlOutput('pdfviewer')),
                      colx(6, tags$iframe(style="height:600px; width:100%",
                                          #src="http://localhost/ressources/pdf/R-Intro.pdf"
                                          #src="/home/shiny/connecting-landscapes/R/pdf_logoA.pdf"
                                          src="diagram.pdf"
                      )
                      )
                    )
                  )
                ),

                tabPanel(
                  "Users's manual",
                  # includeMarkdown(
                  #  system.file(package = 'cola', 'docs/md_use.md')
                  # )
                  tags$a(href="https://docs.google.com/document/d/1vcb1ZVdUdKpOTRWj9KQih4xpf5UzLJkQjYpY7Hglfyk/edit?tab=t.0",
                         "Check the latests verios of the manual here!"),
                  # h3('Check the latests verios of the manual here'),
                  tags$div(
                    class = "container",
                    rowx(
                      #col(6, htmlOutput('pdfviewer')),
                      colx(6, tags$iframe(style="height:600px; width:100%",
                                          #src="http://localhost/ressources/pdf/R-Intro.pdf"
                                          #src="/home/shiny/connecting-landscapes/R/pdf_logoA.pdf"
                                          src="manual.pdf"
                      )
                      )
                    )
                  )
                ),

                tabPanel(
                  "Performance",

                  tabsetPanel(
                    type = "pills",
                    tabPanel(
                      "Graphs",
                      br(),
                      paste('These results are the comparisson of the developed functions with existing software.',
                            'You can see the results for several scenarios (# of pixels, # of points), in terms ',
                            'of RAM (GB) and time (minutes) spent for both softwares'),
                      # factx logx logy xaxis: npix spix size | 'Total pixels', 'Side-pixels', 'Size order'
                      # " c('Least cost path', 'Kernel density', 'Distance matrix')"
                      fluidRow(
                        column(3,
                               selectInput('xaxis', 'X-axis',
                                           choices = c('Total pixels', 'Side-pixels', 'Size order'),
                                           selected = 'Total pixels', multiple = FALSE,
                                           selectize = TRUE, width = NULL)),
                        column(3,
                               selectInput('soft', 'Software:',
                                           choices =c('Least cost path', 'Kernel density', 'Distance matrix'),
                                           selected = 'Total pixels', multiple = FALSE,
                                           selectize = TRUE, width = NULL)),

                        column(2,
                               checkboxInput('factx', 'Factor X-axis', value = FALSE, width = NULL)),
                        column(2,
                               checkboxInput('logx', 'Log X-axis', value = FALSE, width = NULL)),
                        column(2,
                               checkboxInput('logy', 'Log Y-axis', value = FALSE, width = NULL))
                      ),
                      fluidRow(
                        column(6,
                               highcharter::highchartOutput('hcout1' #, height = "800px"
                               ) %>%shinycssloaders::withSpinner(color="#0dc5c1")),
                        column(6,
                               highcharter::highchartOutput("hcout2"
                                                            #, height = "800px"
                               ) %>%shinycssloaders::withSpinner(color="#0dc5c1"))
                      ),
                      fluidRow(

                      )
                    ),
                    tabPanel(
                      "Scenarios table",
                      h3(' Scenario table'),
                      fluidRow(
                        DT::dataTableOutput(outputId = "scetable")
                      )
                    ),
                    tabPanel(
                      "Results table",
                      h3(' Full details'),
                      DT::dataTableOutput(outputId = "perftable")
                    )
                  )
                )
                #,
                # https://stackoverflow.com/questions/61284247/is-there-a-way-to-display-a-gif-file-in-r-shiny
                # tabPanel("Showcase",
                #     includeMarkdown(
                #      system.file(package = 'cola', 'docs/md_showcase.md')),
                #     fluidRow(
                #      # img(src=file.path(rootPath, 'showcase.gif')
                #      #   #, align = "left",height='250px',width='500px'
                #      # )
                #      fluidPage(
                #       leaflet::leafletOutput("ll_map_show", height = "600px") %>%
                #        shinycssloaders::withSpinner(color="#0dc5c1")
                #      )
                #     )
                # ),
                # tabPanel("ShowcasePriv",
                #     fluidRow(
                #      fluidRow(
                #       column(6,
                #           shiny::fileInput('in_priv_rdata', 'Load your R spatial objects',
                #                   buttonLabel = 'Search RDATA', placeholder = 'No file',
                #                   accept=c('.RData'), multiple=FALSE)),
                #       column(6, )),
                #
                #      # img(src=file.path(rootPath, 'showcase.gif')
                #      #   #, align = "left",height='250px',width='500px'
                #      # )
                #      fluidPage(
                #       leaflet::leafletOutput("ll_map_showPriv", height = "600px") %>%
                #        shinycssloaders::withSpinner(color="#0dc5c1")
                #      )
                #     )
                # )
              )
            )),

          # UI Earth ranger  ----
          shinydashboard::tabItem(
            'taber',
            fluidPage(
              # EE check ---------
              div(style =
                    # "margin-top: -30px"
                    HTML('.box {margin-top: 0px;margin-left: 0px; margin-right: 0px; margin-bottom:0px;padding:-10px}
                    div {padding: 0 !important;}'
                    )),
              fluidRow(
                column(3,
                       tags$td(style = "width: 25%; padding-top:10px; ", align = "top",
                               h3(' Connect to Earth Ranger',
                                  style="text-align: center;vertical-align: top")
                       )),
                column(2, style = "padding-top:10px; ",
                       a("More info of about how to connect Earth Ranger here",
                         href = "https://support.earthranger.com/step-0-what-is-earthranger/how-to-get-earthranger-and-register-your-organization",
                         target = "_blank")
                       # , h4(' Run CDPOP module. ')
                ),
                column(7, verbatimTextOutput("vout_era") , # %>%shinycssloaders::withSpinner(color="#0dc5c1")
                       tags$head(tags$style("#vout_era{overflow-y:scroll; max-height: 70px}")))
              ),


              fluidRow(
                column(width = 2,
                       style = "padding-left:5px; padding-right:5px;",
                       textInput(width = "100%",
                                 value = '',
                                 placeholder = 'Organisation server URL',
                                 label =  'Server:',
                                 'in_er_server')),
                column(width = 2,
                       style = "padding-left:5px; padding-right:5px;width: 8%;",
                       textInput(width = "100%",
                                 value = '',
                                 placeholder = 'Username',
                                 label =  'Username:',
                                 'in_er_username')),

                column(width = 1,
                       style = "padding-left:5px; padding-right:5px;width: 8%;",
                       textInput(width = "100%",
                                 value = '',
                                 placeholder = '***',
                                 label =  'Password:',
                                 'in_er_pwd')),

                column(width = 1,
                       style = "padding-left:5px; padding-right:5px;",
                       dateInput(
                         inputId = "in_er_datestart",
                         label = "Start date:",
                         value = Sys.Date(), # Default to today's date
                         min = "2020-01-01", # Earliest selectable date
                         max = "2030-12-31", # Latest selectable date
                         format = "yyyy-mm-dd", # Display format
                         startview = "month", # Initial view in calendar
                         weekstart = 1, # Week starts on Monday
                         language = "en", # Language for month/day names
                         autoclose = TRUE # Close calendar after selection
                       )),

                column(width = 1,
                       style = "padding-left:5px; padding-right:5px;",
                       dateInput(
                         inputId = "in_er_dateend",
                         label = "Final date:",
                         value = Sys.Date(), # Default to today's date
                         min = "2020-01-01", # Earliest selectable date
                         max = "2030-12-31", # Latest selectable date
                         format = "yyyy-mm-dd", # Display format
                         startview = "month", # Initial view in calendar
                         weekstart = 1, # Week starts on Monday
                         language = "en", # Language for month/day names
                         autoclose = TRUE # Close calendar after selection
                       )),

                column(width = 1,
                       style = "padding-left:3px; padding-right:2;width: 8%;", # 1.5 / 12 * 100
                       textInput(width = "100%",
                                 value = '',
                                 placeholder = 'Subject group as Earth Ranger',
                                 label =  'Subject group:',
                                 'in_er_subject')
                       # , selectInput('temp', label = 'Subject group (2):', choices = c('GroupA', 'GroupB', 'Groupc'))
                ),
                column(2,  style = "padding-left:0px; padding-right:2px; width: 22%",
                       selectizeInput("in_er_crs", "Select CRS:", choices = NULL)),
                # 3.8%

                column(1,   style = "padding-left:2px; padding-right:0px; padding-top:20px; "  #  width: 12%;  1.5 / 12 * 100
                       , checkboxInput(label = 'Do KDE?', value = FALSE, inputId = 'in_er_dokde')),

                column(1, style = "padding-left:0px; padding-right:0px; width: 10%;", #12.5
                       numericInput(width = "100%",min = 0, max = 99999,
                                    step = 1, value = 10000,
                                    label =  'KDE meters:',
                                    inputId = 'in_er_resmeters'))
              ),

              # next row
              fluidRow(
                column(1,   style = "padding-top:15px; padding-left:20px; padding-right:0px; "   # 1.5 / 12 * 100 width: 12.5%;
                       , checkboxInput(label = 'Specify folder', inputId = 'in_er_savedir', value = FALSE)),
                column(1, style = "padding-left:1px; padding-right:20px; padding-top:25px; padding-bottom:5px;" # padding-:5px; padding-right:5px;
                       , shinyDirButton( id = 'folderer',
                                         label = 'Select a folder', title = 'Please select a folder',
                                         multiple = FALSE)),
                column(2,  style = "padding-left:20px; padding-right:10px;  width: 20.8%; ",
                       textInput(width = "100%",  placeholder = 'Local path', value = tempFolder,
                                    label = 'Local results path:', inputId = 'in_er_localpath') ),
                column(2 #, style = "padding-left:20px; padding-right:5px; "
                       , textInput(width = "100%", value = '', placeholder = 'points.shp',
                                    label = 'Point file name:', inputId = 'in_er_localshp') ),
                column(2, textInput(width = "100%", value = '', placeholder = 'KDEraster.tif',
                                    label = 'Raster file name:', inputId = 'in_er_localtif') ),
                column(2, style = "padding-top:15px;padding-left:5px; padding-right:5px;", # width: 12.5%  1.5 / 12 * 100
                       radioButtons(label = 'Import KDE to CoLa as:', inputId = 'in_er_loadcola',
                                    choices  = c('No','Resistance', 'Kernels'),
                                    selected = 'No', inline = TRUE) ),
                column(1, style = "padding-top:20px; padding-left:5px;"   #   1.5 / 12 * 100
                       #, style = "padding-left:-35px; padding-right:0px; padding-top:20px; padding-bottom:5px;"
                       #, style = "padding-top:10px; padding-bottom:0px;" # padding-left:10px; padding-right:10px;
                       , actionButton(width = "100%", label = 'Get data', 'in_er_go'))
              ) # end box ABC
            ), #FR

            # EE upload ---------

            div(style = "margin-top: -20px"),
            #h2('  Map here '),
            fluidRow(
              leaflet::leafletOutput("ll_map_ear", height = "600px") %>%
                shinycssloaders::withSpinner(color="#0dc5c1")
            )
          ),


          # UI EE  ----
          shinydashboard::tabItem(
            'tabee',
            fluidPage(

              # tabsetPanel(
              #   type = "pills",
              #   tabPanel(
              #     "Check + Upload EE",

              # verbatimTextOutput("cola_ee"),
              # checkboxInput(inputId = "eecheckbox", label = "Earth Engine", value = TRUE),

              # EE check ---------
              div(style =
                    # "margin-top: -30px"
                    HTML('.box {margin-top: 0px;margin-left: 0px; margin-right: 0px; margin-bottom:0px;padding:-10px}
                    div {padding: 0 !important;}'
                    )),
              # h2(' Check EE '),
              fluidRow(
                shinydashboard::box( # open box ABC
                  width = 12, solidHeader = T, collapsible = T,
                  title = "Connect to Google Earth Engine", status = "info", collapsed = FALSE
                  ,

                  column(width = 4,
                         textInput(width = "100%",
                                   value = '',
                                   placeholder = 'EE project',
                                   label =  'EE project',
                                   'in_ee_project'),

                         actionButton(width = "100%",
                                      label = 'Check connection',
                                      'in_ee_connect')),
                  column(width = 4,
                         shinydashboard::valueBoxOutput("box1", width = 12)
                  )
                  ,
                  column(width = 4,
                         h4('EE consumption:'),

                         verbatimTextOutput("vout_eeinfo"),
                         #        textInput(width = "100%",
                         #                  value = '',
                         #                  placeholder = 'EE username',
                         #                  label =  'EE username',
                         #                  'ee_userquota'),
                         #
                         #        actionButton(width = "100%",
                         #                     label = 'Check quota',
                         #                     'ee_quota')
                         checkboxInput("in_ee_showassets", label = "Show EE assets", value = FALSE),
                  ),

                  conditionalPanel(
                    condition = "input.in_ee_showassets == true",
                    DT::dataTableOutput(outputId = "out_ee_userfiles")
                  )

                ) # end box ABC
              ), #FR

              # EE upload ---------

              div(style = "margin-top: -20px"),
              h2('  Upload Points '),
              fluidRow(
                column(width = 8,
                       shinydashboard::box( # open box ABC
                         width = 12, solidHeader = T, collapsible = T,
                         title = "Create feature collection and bounding box from local layer", status = "info", collapsed = FALSE
                         ,
                         ###
                         fluidRow(
                           column(2,
                                  style = "padding-left:35px; padding-right:20px; padding-top:25px; padding-bottom:1px;",
                                  shinyFilesButton(
                                    id = 'filein', label = 'Select file',
                                    title = 'Please select a file', multiple = FALSE)),
                           column(5,
                                  style = "padding-left:0px; padding-right:20px;",
                                  textInput(width = "100%", value = '', placeholder = 'Local file path',
                                               label = 'Local points file path:', inputId = 'ee_localfile')
                           ),
                           column(3,
                                  style = "padding-left:0px; padding-right:20px;",
                                  selectizeInput(
                                    selected =  'None (preabs)', label = 'Presence column:',
                                    choices = c('None (preabs)' = 'none'),
                                    inputId = 'ee_preabsfield')
                           ),
                           column(2,
                                  style = "padding-left:0px; padding-right:20px;",
                                  numericInput(width = "100%",min = 0, max = 99999, step = 1, value = 0,
                                               #value = 'projects/gonzalezivan/assets/cola/name',
                                               label =  'Degrees buffer:', inputId = 'ee_buffabsloc')
                           )
                         ),

                         # next col
                         fluidRow(
                           column(width = 5, style = 'width: 40%;padding-right:10px;',
                                  textInput(width = "100%", inputId = 'ee_eeptspath',
                                            #value = 'projects/gonzalezivan/assets/cola/name',
                                            placeholder = 'projects/USER/assets/LAYER',
                                            label =  'Layer to create in EE:')
                                  ),

                           column(width = 2, style = 'width: 20%;padding-left:0px; padding-right:10px;',
                                  numericInput(width = "100%",min = 0, max = 9999, step = 1, value = 0,
                                               #value = 'projects/gonzalezivan/assets/cola/name',
                                               label =  'Absences (% or #):', inputId = 'ee_numabs')
                                  ),
                           column(width = 2, style = "width: 20%;padding-left:0px; padding-right:10px;",
                                  selectizeInput(inputId = 'ee_absmet',
                                    selected =  'None', label = 'Absences method:',
                                    choices = c('None' = 'None', 'Background' = 'background',
                                                'Blocks' = 'blocks', 'Environmental' = 'environmental')
                                    )),

                           column(width = 2, style = 'width: 20%;padding-left:0px;',
                                  numericInput(width = "100%", min = 0, max = 9999, step = 1, value = 1,
                                               #value = 'projects/gonzalezivan/assets/cola/name',
                                               label =  'Block size:', inputId = 'ee_blocksize')
                                )
                                  # radioButtons( inline = TRUE, label = "Units",
                                  #   inputId = "ee_uplbuffunits", choices = list( #"Meters" = 'meters', "Degrees" = 'degrees')
                                  # style = "padding-left:5px; padding-right:0px;",
                                  # div(style = "margin-top: -30px"),
                                  # div(style = "margin-top: 50px")
                                  #)
                           ), # FR
                           fluidRow(
                             column(1, style = "width: 5%;"),
                             column(10,
                                    actionButton(width = "100%", #class = "btn-primary btn-lg",
                                                 label = HTML("Upload points"), 'ee_fcupload',
                                                 style="text-align: center;vertical-align: center")
                             ),
                             column(1, style = "width: 5%;")
                           ) # FR
                           # actionButton("h2rsample", HTML("Load<br/>sample data"), icon = icon("upload")))
                       ) # close box
                ), # FR

                column(width = 4, leaflet::leafletOutput("ll_map_eeu", height = '250px') %>% #, height = '50%' height = "auto" (like "100%", "400px", "auto")
                         shinycssloaders::withSpinner(color="#0dc5c1") ),
              ), #fluid page



              ## Activate tabset here
              # tabsetPanel(
              #   type = "pills",
              #   # EE full workflow ------------
              #   tabPanel( "Complete",

              h2('Complete SDM workflow '),

              shinydashboard::box( # open box ABC
                width = 12, solidHeader = T, collapsible = F,
                title = "Full suitability mapping workflow", status = "info", collapsed = FALSE
                , # ), ## box
                column( width = 6 ,
                        #h5('_____ Paths  _____________ '),

                        textInput(width = "100%", value = '', placeholder = 'projects/USER/assets/FOLDER',
                                  label = 'GEE assets folder:', inputId = 'in_eefull_geepath'),
                        textInput(width = "100%", value = '', placeholder = 'projects/USER/assets/FOLDER/POINTS',
                                  label = 'GEE points dataset file path:', inputId = 'in_eefull_occasset'),
                        textInput(width = "100%", value = '', placeholder = 'projects/USER/assets/FOLDER/AOI',
                                  label = 'GEE region/area of interest dataset file path:', inputId = 'in_eefull_aoi'),
                        textInput(width = "100%", value = '', placeholder = 'column_name',
                                  label = 'Points dataset training column name:', inputId = 'in_eefull_colname'),
                        column( width = 6 ,
                                textInput(width = "100%", placeholder = 'Puma or Sulawesi', value = '',
                                          label = 'Species/Area ID/label:', inputId = 'in_eefull_label'))
                        ,
                        column( width = 6 ,
                                textInput(width = "100%", value = '', placeholder = 'Model_ID',
                                          label = 'Model ID:', inputId = 'in_eefull_modelid') ),
                        column(3, style = "padding-left:10px; padding-right:10px; padding-top:20px; padding-bottom:20px;",
                               shinyDirButton( id = 'folderfull',
                                               label = 'Select a folder', title = 'Please select a folder',
                                               multiple = FALSE)),
                        column(9, textInput(width = "100%", value = '', placeholder = 'Local path',
                                            label = 'Local results path:', inputId = 'in_eefull_localpath') ),
                        shiny::fluidRow(
                          column(9, textInput(width = "100%", value = '', placeholder = 'colaExports',
                                              label = 'Folder in Google Drive:', inputId = 'in_eefull_gdfolder')),
                          column(3, textInput(width = "100%", value = '', placeholder = 'filePrefix',
                                              label = 'Files prefix:', inputId = 'in_eefull_gdprefix'))
                        ),
                        column(4, actionButton( width = "100%", "in_eefull_goexp", "A) Export covs")),
                        column(4, actionButton( width = "100%", "in_eefull_gogap", "B) Fill Gaps")),
                        column(4, actionButton( width = "100%", "in_eefull_gomet", "C) Metrics")),
                        column(3, actionButton( width = "100%", "in_eefull_goext", "D) Extract")),
                        column(3, actionButton( width = "100%", "in_eefull_gofit", "E) Fit model")),
                        column(3, actionButton( width = "100%", "in_eefull_gopre", "F) Predict")),
                        column(3, actionButton( width = "100%", "in_eefull_godow", "G) Download"))
                ),
                column( width = 6 ,
                        # h5('___ Parameters  _____________ '),
                        column(6, style = "padding-left:1px; padding-right:5px;",
                               selectizeInput(
                                 selected =  'MODIS 250m', label = 'Imagery source:',
                                 choices = c('MODIS 250m' = 'modis', 'HLS-L30m' = 'hls_l30',
                                             'HLS-S30m' = 'hls_s30', 'Embeddings10m' = 'embed'                                             ),
                                 inputId = 'in_eefull_source')
                               # sliderInput(ticks = TRUE, sep = "",
                               #                "in_eefull_yy", "Extraction range:",
                               #                min = 2000, max = as.numeric(substr(Sys.Date(), 0, 4)),
                               #                value = as.numeric(substr(Sys.Date(), 0, 4)) - c(4, 0) )
                        )
                        ,
                        column(6, style = "padding-left:5px; padding-right:5px;",
                               #class = "no-gap", offset = -1,
                               numericInput("in_eefull_targetyear", label = "Target year:",
                                            value = as.numeric(substr(Sys.Date(), 0, 4)),
                                            step = 1, max = as.numeric(substr(Sys.Date(), 0, 4)) ) ),
                        column(6, style = "padding-left:5px; padding-right:5px;",
                               numericInput("in_eefull_gap", label = "Gap years:",
                                            value = 2, min = 0, max = 99999 ) ),
                        column(6, style = "padding-left:5px; padding-right:5px;",
                               numericInput("in_eefull_tiles", label = "Tile degrees:",
                                            value = 1, min = 0, max = 10 )),
                        column(6, style = "padding-left:5px; padding-right:5px;",
                               selectizeInput(
                                 choices = c('Single' = 'single', 'Full' = 'full',
                                             'Resume' = 'resume'),
                                 selected =  'full', label = 'Export mode:',
                                 inputId = 'in_eefull_modeext') ),
                        column(6, style = "padding-left:5px; padding-right:5px;",
                               selectizeInput(
                                 choices = c('Full' = 'full', 'Test' = 'test'),
                                 selected =  'Full', label = 'Predict mode:',
                                 inputId = 'in_eefull_modepre')),
                        column(6, style = "padding-left:5px; padding-right:5px;",
                               numericInput("in_eefull_batchsize", label = "Batch size:",
                                            value = 1000, min = 1, max = 99999 ) ),
                        column(6, style = "padding-left:5px; padding-right:5px;",
                               numericInput("in_eefull_batchyear", label = "Batch year:",
                                            value = 2, min = 0, max = 99999 ) ),
                        column(6, style = "padding-left:5px; padding-right:5px;",
                               numericInput("in_eefull_batchnum", label = "Batch number:",
                                            value = 2, min = 0, max = 99999 ) ),
                        column(6, style = "padding-left:5px; padding-right:5px;",
                               numericInput("in_eefull_maxconc", label = "Max. concurrence:",
                                            value = 10, min = 1, max = 100 ) ),
                        # column(6, style = "padding-left:5px; padding-right:5px;",
                        #        numericInput("in_eefull_pbuffer", label = "Point buffer (m):",
                        #                     value = 250, min = 90, max = 99999 ) ),
                        column(6,style = "padding-left:5px; padding-right:5px;",
                               selectizeInput(
                                 choices = c('Binary', 'Regression', 'Multiclass'),
                                 selected =  'EE', label = 'Algorithm:', inputId = 'in_eefull_modex')),

                        column(6, style = "padding-left:5px; padding-right:5px;",
                               numericInput("in_eefull_impthr", label = "Importance threshold:",
                                            value = 0.10, min = 0, max = 1, step = 0.01 )),
                        column(6, style = "padding-left:5px; padding-right:5px;",
                               numericInput("in_eefull_catthr", label = "Categorical threshold:",
                                            value = 20, min = 0, max = 1000, step = 1 )),
                        column(6, style = "padding-left:5px; padding-right:5px;",
                               numericInput("in_eefull_scale", label = "Scale, pixel size (m):",
                                            value = 250, min = 90, max = 99999 )),
                        # column(6, style = "padding-left:5px; padding-right:5px;",
                        #        textInput(width = "100%", value = 'EPSG:4326',
                        #                  placeholder = '', label = 'CRS:',
                        #                  inputId = 'in_eefull_crs')),
                        column(3,  div(style = "margin-top: 10px"), uiOutput("out_status2")),
                        column(3, checkboxInput("in_eefull_checkbox", label = "Only code", value = FALSE)),
                        column(6, actionButton(width = "100%", "in_eefull_go", "Run full workflow"))
                )
              ), # close box

              # SKIP EE full workflow ------------
              ### SKIP the modules part
              # tabsetPanel(
              #   type = "pills",
              #   tabPanel( "Complete",
              #     ), # close tab panel
              #     # EE modules -------
              #     tabPanel( # open tabpanel
              #       "Modules",
              #
              #       # EE MODIS EXPORT  -----
              #       # div(style = "margin-top: -20px"),
              #       h2('Create MODIS covariates stack'),
              #
              #       shinydashboard::box( # open box ABC
              #         width = 12, solidHeader = T, collapsible = T,
              #         title = "Create MODIS stack with covariates", status = "info", collapsed = FALSE
              #         , # ), ## box
              #         column(
              #           width = 4 ,
              #           textInput(width = "100%", placeholder = 'projects/USER/assets/REGION_ASSET', value = '',
              #                     label = 'Area of interest file EE path:', inputId = 'in_eeexp_aoi'),
              #           textInput(width = "100%", value = '',
              #                     placeholder = 'projects/path/folder/results',
              #                     label = 'EE results folder path:', inputId = 'in_eeexp_eepath'),
              #           sliderInput(ticks = TRUE, sep = "",
              #                       "in_eeexp_yy", "Extraction range:",
              #                       min = 2000, max = as.numeric(substr(Sys.Date(), 0, 4)),
              #                       value = as.numeric(substr(Sys.Date(), 0, 4)) - c(4, 0)
              #           )
              #           # div(style = "margin-top: -5px"),
              #         ),
              #         #
              #         column(
              #           width = 4,
              #           textInput(width = "100%", placeholder = 'Puma or Sulawesi',
              #                     #value = 'projects/gonzalezivan/assets/cola/name',
              #                     label = 'Species/Area ID/label:', inputId = 'in_eeexp_label'),
              #           column(6, style = "padding-left:5px; padding-right:5px;padding-bottom:0px;",
              #                  #class = "no-gap", offset = -1,
              #                  numericInput("in_eeexp_targetyear", label = "Target year:",
              #                               value = as.numeric(substr(Sys.Date(), 0, 4)),
              #                               step = 1, max = as.numeric(substr(Sys.Date(), 0, 4)) )
              #           ),
              #           column(6, style = "padding-left:5px; padding-right:5px;",
              #                  #class = "no-gap",
              #                  #offset = -1,
              #                  numericInput("in_eeexp_gap", label = "Gap years:",
              #                               value = 3, step = 1, max = 20, min = 1 )
              #           ),
              #           column(6, style = "padding-left:5px; padding-right:5px;",
              #                  numericInput("in_eeexp_maxconc", label = "Max. concurrence:",
              #                               value = 10, step = 1, max = 100, min = 1 )
              #           ),
              #           column(6, style = "padding-left:5px; padding-right:5px;",
              #                  numericInput("in_eeexp_tiles", label = "Tile degrees:",
              #                               value = 1, min = 0, max = 10 )
              #           ),
              #           br(),
              #           column(6, style = "padding-left:5px; padding-right:5px;",
              #                  numericInput("in_eeexp_scale", label = "Scale, pixel size (m):",
              #                               value = 250, min = 90, max = 99999 )
              #           ),
              #           column(6, style = "padding-left:5px; padding-right:5px;",
              #                  textInput(width = "100%", value = 'EPSG:4326',
              #                            placeholder = '', label = 'CRS:',
              #                            inputId = 'in_eeexp_crs')
              #           ),
              #           # numericInput("in_eeexp_max", label = "Max years:",
              #           #              value = as.numeric(substr(Sys.Date(), 0, 4)),
              #           #              max = as.numeric(substr(Sys.Date(), 0, 4)),
              #           #              step = 1, min = 2000 ),
              #           # numericInput("in_eeexp_min", label = "Min years:",
              #           #              value = as.numeric(substr(Sys.Date(), 0, 4)),
              #           #              max = as.numeric(substr(Sys.Date(), 0, 4)),
              #           #              step = 1, min = 2020 ),
              #         ),
              #         #
              #         column( style = "padding-left:5px; padding-right:5px;padding-top:0px;",
              #                 width = 4, offset = 0,
              #                 #shinydashboard::box( width = 12, solidHeader = T, collapsible = F, title = 'Step A, Obtain MODIS',
              #                 checkboxInput("in_eeexp_checkbox", label = "Only code", value = FALSE),
              #                 h5('Step A: Obtain MODIS'),
              #                 column(3, style = "padding-left:5px; padding-right:5px;",
              #                        actionButton(width = "100%", 'in_eeexp_gomodistest',  label = 'Test')
              #                 ),
              #                 column(9, style = "padding-left:5px; padding-right:5px;",
              #                        actionButton(width = "100%", 'in_eeexp_gomodis',  label = 'Create stack')
              #                 ),
              #                 # shinydashboard::box( width = 12, solidHeader = T, collapsible = F, title = 'Step B, fill gaps',
              #                 div(style = "margin-top: 50px"),
              #
              #                 h5(HTML('Step B: Fill gaps')),
              #                 column(3, style = "padding-left:5px; padding-right:5px;",
              #                        actionButton(width = "100%", 'in_eeexp_gogaptest',  label = 'Test')
              #                 ),
              #                 column(9, style = "padding-left:5px; padding-right:5px;",
              #                        actionButton(width = "100%", "in_eeexp_gogaps", "Fill gaps")
              #                 ),
              #                 # shinydashboard::box( width = 12, solidHeader = T, collapsible = F, title = 'Step C, calculate metrics',
              #                 div(style = "margin-top: 50px"),
              #                 h5('Step C: Calculate metrics'),
              #                 column(3, style = "padding-left:5px; padding-right:5px;",
              #                        actionButton(width = "100%", 'in_eeexp_gometricstest',  label = 'Test')
              #                 ),
              #                 column(9, style = "padding-left:5px; padding-right:5px;",
              #                        actionButton(width = "100%", "in_eeexp_gometrics", "Create metrics")
              #                 )
              #
              #         )
              #       ), ## box
              #
              #       # EE extcovs ---------
              #       #div(style = "margin-top: -30px"),
              #       h2('Extract covariates from points '),
              #
              #       shinydashboard::box( # open box ABC
              #         width = 12, solidHeader = T, collapsible = T,
              #         title = "Extract MODIS stack values at points locations", status = "info", collapsed = FALSE
              #         , # ), ## box
              #         column( width = 6 ,
              #                 textInput(width = "100%", placeholder = 'Puma or Sulawesi', value = '',
              #                           label = 'Species/Area ID/label:', inputId = 'in_eeext_label'),
              #                 textInput(width = "100%", value = '', placeholder = 'projects/USER/assets/FOLDER',
              #                           label = 'GEE assets folder:', inputId = 'in_eeext_geepath'),
              #                 textInput(width = "100%", value = '', placeholder = 'projects/USER/assets/FOLDER/POINTS',
              #                           label = 'GEE points dataset file path:', inputId = 'in_eeext_occasset'),
              #                 textInput(width = "100%", value = '', placeholder = 'column name',
              #                           label = 'Points dataset training column name:', inputId = 'in_eeext_colname'),
              #                 textInput(width = "100%", value = '', placeholder = 'Model_ID',
              #                           label = 'Model ID:', inputId = 'in_eeext_modelid'),
              #                 column(4, style = "padding-left:10px; padding-right:20px; padding-top:20px; padding-bottom:20px;",
              #                        shinyDirButton(
              #                          id = 'folderext',
              #                          label = 'Select a folder', title = 'Please select a folder',
              #                          multiple = FALSE)),
              #                 column(8, textInput(width = "100%", value = '', placeholder = 'Local path',
              #                                     label = 'Local results path:', inputId = 'in_eeext_localpath') )
              #         ),
              #         column( width = 6 ,
              #                 sliderInput(ticks = TRUE, sep = "",
              #                             "in_eeext_yy", "Extraction range:",
              #                             min = 2000, max = as.numeric(substr(Sys.Date(), 0, 4)),
              #                             value = as.numeric(substr(Sys.Date(), 0, 4)) - c(4, 0)
              #                 ),
              #                 column(6, style = "padding-left:5px; padding-right:5px;",
              #
              #                        selectizeInput(
              #                          choices = c('Single' = 'single', 'Full' = 'full', 'Resume' = 'resume'),
              #                          selected =  'Full', label = 'Execution mode:',
              #                          inputId = 'in_eeext_mode')
              #                 ),
              #                 column(6, style = "padding-left:5px; padding-right:5px;",
              #                        numericInput("in_eeext_batchsize", label = "Batch size:",
              #                                     value = 1000, min = 1, max = 99999 )
              #                 ),
              #                 column(6, style = "padding-left:5px; padding-right:5px;",
              #                        numericInput("in_eeext_batchyear", label = "Batch year:",
              #                                     value = 2, min = 0, max = 99999 )
              #                 ),
              #                 column(6, style = "padding-left:5px; padding-right:5px;",
              #                        numericInput("in_eeext_batchnum", label = "Batch number:",
              #                                     value = 2, min = 0, max = 99999 )
              #                 ),
              #                 column(6, style = "padding-left:5px; padding-right:5px;",
              #                        numericInput("in_eeext_maxconc", label = "Max. concurrence:",
              #                                     value = 10, min = 1, max = 100 )
              #                 ),
              #                 column(6, style = "padding-left:5px; padding-right:5px;",
              #                        numericInput("in_eeext_gap", label = "Gap years:",
              #                                     value = 2, min = 0, max = 99999 )
              #                 ),
              #                 column(6, style = "padding-left:5px; padding-right:5px;",
              #                        numericInput("in_eeext_scale", label = "Scale, pixel size (m):",
              #                                     value = 250, min = 90, max = 99999 )
              #                 ),
              #                 column(6, style = "padding-left:5px; padding-right:5px;",
              #                        numericInput("in_eeext_pbuffer", label = "Point buffer (m):",
              #                                     value = 250, min = 90, max = 99999 )
              #                 ),
              #                 column(7, actionButton(width = "100%", "in_eeext_go", "Extract values")),
              #                 column(5, checkboxInput("in_eeext_checkbox", label = "Only code", value = FALSE))
              #         )
              #       ), ## box
              #
              #       # shinydashboard::box( # open box ABC
              #       #   width = 12, solidHeader = TRUE, collapsible = FALSE,
              #       #   title = "Create a table with covariates layers from points",
              #       #   status = "info", collapsed = FALSE
              #       #   , # ), ## box
              #       #
              #       #   column(
              #       #     width = 4 ,
              #       #     fileInput("in_eeloadcovs", "Params CSV File", accept = ".csv"),
              #       #
              #       #     div(style = "margin-top: -5px"),
              #       #
              #       #     (width = "100%", label = 'Load sample parameters', 'in_eeloadcovssample'),
              #       #     div(style = "margin-top: 10px"),
              #       #
              #       #     (width = "100%", "in_eetablecovssave", "Save edited params file"),
              #       #   ),
              #       #
              #       #   column(width = 5,
              #       #          selectizeInput(
              #       #            label =  'Covariates stack',
              #       #            inputId = 'in_eecovstack',
              #       #            multiple = FALSE,
              #       #            choices = c('1', '2', '3')),
              #       #
              #       #          selectizeInput(
              #       #            label =  'Covariates', inputId = 'in_eecovlist', multiple = TRUE,
              #       #            choices = c('BioClim','LandCover','ForestCover'),
              #       #            selected = c('BioClim', 'LandCover', 'ForestCover') ),
              #       #
              #       #          selectizeInput(
              #       #            inputId = 'in_eecovlc', multiple = TRUE,
              #       #            choices = c('True desert', 'Semi-arid',
              #       #                        'Dense short vegetation',
              #       #                        'Tree cover', 'Wetland Salt pan',
              #       #                        'Wetland Sparse vegetation',
              #       #                        'Wetland Dense short vegetation',
              #       #                        'Wetland Tree cover', 'Cropland', 'Built-up'),
              #       #            selected = c('Dense short vegetation', 'Tree cover',
              #       #                         'Wetland Sparse vegetation',
              #       #                         'Wetland Dense short vegetation',
              #       #                         'Wetland Tree cover'),
              #       #            label =  'Land cover types')
              #       #   ),
              #       #   #
              #       #   column(width = 3, offset = 0,
              #       #          tags$td(style = "width: 25%", align = "center",
              #       #
              #       #                  selectizeInput(
              #       #                    label =  'Spatial res. (m)',
              #       #                    inputId = 'in_eecovres',
              #       #                    multiple = FALSE,
              #       #                    choices = c(
              #       #                      '250', '500',
              #       #                      '1000', '10000'
              #       #                    ),
              #       #                    selected = c(
              #       #                      '500'
              #       #                    )
              #       #                  ),
              #       #
              #       #                  numericInput('in_eeabs', label = 'Absences (%):',
              #       #                               value = 0,step = 1, max = 999999 ),
              #       #
              #       #                  (width = "100%",
              #       #                               label = 'Extract covariates',
              #       #                               'in_eeruncovs')
              #       #          )
              #       #   ),
              #       #   br(),
              #       #   DT::dataTableOutput(outputId = "out_eeextcovstable")
              #       #
              #       # ), ## box
              #
              #       # EE train model ---------
              #       br(),
              #       h2('Train model'),
              #
              #       shinydashboard::box( # open box ABC
              #         width = 12, solidHeader = T, collapsible = T,
              #         title = "Train model based on extracted values", status = "info", collapsed = FALSE,
              #
              #         column( width = 6 ,
              #                 textInput(width = "100%", placeholder = 'Puma or Sulawesi',
              #                           #value = 'projects/gonzalezivan/assets/cola/name',
              #                           label = 'Species/Area ID/label:', inputId = 'in_eetra_label'),
              #                 textInput(width = "100%", value = '', placeholder = 'projects/USER/assets/FOLDER',
              #                           label = 'GEE assets folder:', inputId = 'in_eetra_path'),
              #                 textInput(width = "100%", value = '', placeholder = 'Model_ID',
              #                           label = 'Model ID/label:', inputId = 'in_eetra_modelid'),
              #                 textInput(width = "100%", value = '', placeholder = 'column name',
              #                           label = 'Points dataset training column name:', inputId = 'in_eetra_colname')
              #         ),
              #         column( width = 6 ,
              #                 selectizeInput( choices = c('Binary', 'Regression', 'Multiclass'),
              #                                 selected =  'EE', label = 'Algorithm:', inputId = 'in_eetra_modex'),
              #                 column(4, style = "padding-left:10px; padding-right:20px; padding-top:20px; padding-bottom:20px;",
              #                        shinyDirButton( id = 'foldertra',
              #                                        label = 'Select a folder', title = 'Please select a folder',
              #                                        multiple = FALSE)),
              #                 column(8, textInput(width = "100%", value = '', placeholder = 'Local path',
              #                                     label = 'Output local path:', inputId = 'in_eetra_localpath') ),
              #
              #                 column(6, style = "padding-left:5px; padding-right:5px;",
              #                        numericInput("in_eetra_impthr", label = "Importance threshold:",
              #                                     value = 0.10, min = 0, max = 1, step = 0.01 ),
              #                 ),
              #                 column(6, style = "padding-left:5px; padding-right:5px;",
              #                        numericInput("in_eetra_catthr", label = "Categorical threshold:",
              #                                     value = 20, min = 0, max = 1000, step = 1 )
              #                 ),
              #                 br(''),
              #                 h2(''),
              #                 column(7, actionButton(width = "100%", "in_eetra_go", "Train model")),
              #                 column(5,   checkboxInput("in_eetra_checkbox", label = "Only code", value = FALSE))
              #         ),
              #
              #       ), # end box
              #       # EE predict model  ---------
              #       br(),
              #       h2('Predict model'),
              #
              #       shinydashboard::box( # open box ABC
              #         width = 12, solidHeader = T, collapsible = T,
              #         title = "Predict wall-to-wall", status = "info", collapsed = FALSE,
              #
              #         column( width = 6 ,
              #                 textInput(width = "100%", placeholder = 'Puma or Sulawesi',
              #                           #value = 'projects/gonzalezivan/assets/cola/name',
              #                           label = 'Species/Area ID/label:', inputId = 'in_eepre_label'),
              #                 textInput(width = "100%", value = '',
              #                           placeholder = 'projects/USER/assets/FOLDER',
              #                           label = 'GEE assets folder:', inputId = 'in_eepre_path'),
              #                 textInput(width = "100%", placeholder = 'projects/USER/assets/REGION_ASSET', value = '',
              #                           label = 'Area of interest file EE path:', inputId = 'in_eepre_aoi'),
              #                 column( width = 6 ,
              #                         textInput(
              #                           width = "100%", value = '', placeholder = 'Model_ID',
              #                           label = 'Model ID/label:', inputId = 'in_eepre_modelid')
              #                 ),
              #                 column( width = 6 ,
              #                         selectizeInput(
              #                           choices = c( 'Full', 'Test'), selected =  'Full', label = 'Mode:',
              #                           inputId = 'in_eepre_runmode')
              #                 )
              #         ),
              #         column( width = 6 ,
              #                 column(3,
              #                        numericInput(
              #                          "in_eepre_target", label = "Target year:",
              #                          value = as.numeric(substr(Sys.Date(), 0, 4)),
              #                          min = 2000, max = as.numeric(substr(Sys.Date(), 0, 4)) )
              #                 ),
              #                 column(9, sliderInput(ticks = TRUE, sep = "",
              #                                       "in_eepre_yy", "Prediction range:",
              #                                       min = 2000, max = as.numeric(substr(Sys.Date(), 0, 4)),
              #                                       value = as.numeric(substr(Sys.Date(), 0, 4)) - c(4, 0))),
              #                 column(6, style = "padding-left:5px; padding-right:5px;",
              #                        numericInput("in_eepre_maxconc", label = "Max. concurrence:",
              #                                     value = 10, step = 1, max = 100, min = 1 )
              #                 ),
              #                 column(6, style = "padding-left:5px; padding-right:5px;",
              #                        numericInput("in_eepre_tiles", label = "Tile degrees:",
              #                                     value = 1, min = 0, max = 10 )
              #                 ),
              #                 br(),
              #                 column(6, style = "padding-left:5px; padding-right:5px;",
              #                        numericInput("in_eepre_scale", label = "Scale, pixel size (m):",
              #                                     value = 250, min = 90, max = 99999 )
              #                 ),
              #                 column(6, style = "padding-left:5px; padding-right:5px;",
              #                        textInput(width = "100%", value = 'EPSG:4326',
              #                                  placeholder = '', label = 'CRS:',
              #                                  inputId = 'in_eepre_crs')),
              #                 column(9, actionButton(width = "100%", "in_eepre_go", "Predict")),
              #                 column(3,   checkboxInput("in_eepre_checkbox", label = "Only code", value = FALSE))
              #         )
              #       ), # end box
              #
              #       # EE download layers to drive  ---------
              #       br(),
              #       h2('Download layers'),
              #
              #       shinydashboard::box( # open box ABC
              #         width = 12, solidHeader = T, collapsible = T,
              #         title = "Download GEE assets to local Google Drive",
              #         status = "info", collapsed = FALSE,
              #
              #         #projects/gonzalezivan/assets/cola/m6_prediction_2025/m6_suitability_2025_tile_p116_-06
              #         column(6,
              #                textInput(placeholder = 'projects/USER/assets/FOLDER', value = '',
              #                          label = 'GEE assets folder:', inputId = 'in_eedow_path'),
              #                textInput(width = "100%", placeholder = 'projects/USER/assets/REGION_ASSET', value = '',
              #                          label = 'Area of interest file EE path:', inputId = 'in_eedow_aoi')
              #         ),
              #         column( width = 6 ,
              #                 column(6,  style = "padding-left:5px; padding-right:5px;",
              #                        textInput(placeholder = 'exportDriveFolder', value = 'cola2',
              #                                  label = 'Google Drive folder:', inputId = 'in_eedow_drive')),
              #                 column(6,  style = "padding-left:5px; padding-right:5px;",
              #                        textInput(placeholder = 'prefix', value = 'cola2',
              #                                  label = 'Files prefix:', inputId = 'in_eedow_prefix')),
              #                 column(8, style = "padding-left:5px; padding-right:5px;",
              #                        textInput(width = "100%", placeholder = 'ModelID',
              #                                  label = 'Model ID:', inputId = 'in_eedow_modelid')),
              #                 column(4, style = "padding-left:5px; padding-right:5px;",
              #                        numericInput("in_eedow_target", label = "Target year:",
              #                                     value = as.numeric(substr(Sys.Date(), 0, 4)),
              #                                     step = 1, max = as.numeric(substr(Sys.Date(), 0, 4)))
              #                 ),
              #                 div(style = "margin-top: 40px"),
              #                 column(9, actionButton(width = "100%", "in_eedow_go", "Download to Drive")),
              #                 column(3, checkboxInput("in_eedow_checkbox", label = "Only code", value = FALSE))
              #         ),
              #       ) # box
              #     )  # close tabpanel
              #   ), # close tsp
            # SKIP EE full workflow ------------

              ## Disable modules

              # EE Mosaic tifs  ---------
              br(),
              h2('Mosaic layers'),

              shinydashboard::box( # open box ABC
                width = 12, solidHeader = T, collapsible = T,
                title = "Compile raster layers into a single file",
                status = "info", collapsed = FALSE,
                column(7,
                       column(2, style = "padding-left:10px; padding-right:20px; padding-top:20px; padding-bottom:20px;",
                              shinyDirButton(
                                id = 'foldermos',
                                label = 'Select folder:', title = 'Please select the folder with layers',
                                multiple = FALSE)),
                       column(10,
                              textInput(width = "100%", value = '', placeholder = 'Local path',
                                        label = 'Local results path:', inputId = 'in_eemos_localpath') ),
                       column(4,  style = "padding-left:5px; padding-right:5px;",
                              textInput(placeholder = 'prefix', value = 'cola2',
                                        label = 'Files prefix:', inputId = 'in_eemos_prefix')),
                       column(4,  style = "padding-left:5px; padding-right:5px;",
                              textInput(placeholder = 'Resulting file (not include the same prefix)', value = 'cola2',
                                        label = 'Final mosaic:', inputId = 'in_eemos_outfile')),
                       column(4,  style = "padding-left:5px; padding-right:5px;",
                              selectizeInput("in_eemos_crs", "Select CRS:", choices = NULL)
                       ), #
                       column(4,
                              #div(style = "margin-top: 20px"),
                              actionButton(width = "100%", "in_eemos_list", "List layers")),
                       column(4,
                              actionButton(width = "100%", "in_eemos_go", "Mosaic layers") )
                       , column(3, checkboxInput(label = 'Load to Cola?', inputId = 'in_eemos_cola') )
                ),
                column(5,
                       selectizeInput( label = 'Available layers:',
                                       inputId = 'in_eemos_layers', multiple = TRUE,
                                       choices = NULL) ),

              ) # box
            ) # Fluid page
          ), # tabItem

          # EE END  ---------

          # UI HS 2 SR ----
          shinydashboard::tabItem(
            tabName = 'tab_surface',
            fluidRow(
              column(3,
                     tags$td(style = "width: 25%", align = "top",
                             h3(' Create surface resistance',
                                style="text-align: center;vertical-align: top")
                     )),
              column(7, verbatimTextOutput("vout_h2r") , # %>%shinycssloaders::withSpinner(color="#0dc5c1")
                     tags$head(tags$style("#vout_h2r{overflow-y:scroll; max-height: 70px}"))),
              column(1,
                     actionButton("h2rsample", HTML("Load<br/>sample data"), icon = icon("upload")))
            ),

            fluidRow(
              column(1,
                     fluidRow(
                       tags$table(
                         style = "width: 100%", align = "left",
                         tags$tr(tags$td(style = "width: 25%", align = "center",
                                         htmlOutput(outputId = 'out_par_surA', fill = TRUE))
                         )),
                       br()
                       # ,
                       #                     br(), br(),
                     )
                     ,
                     # fluidRow(
                     #   column(12,
                     #          textInput("in_sur_7", "No Data:", '')
                     #   ))
              ),

              column(1,
                     textInput("in_sur_3", "Min. val:", '0')
              ),
              column(1,
                     textInput("in_sur_4", "Max. val:", '100')
              ),
              column(2,
                     textInput("in_sur_5", "Max-resistance:", '150')),
              column(2,
                     textInput("in_sur_6", "Shape:", '4')
              ),
              column(1,
                     textInput("in_sur_7", "No Data:", '')
              )

              ,
              column(2,
                     #      fluidRow(
                     # column(3,
                     # ),
                     # column(6,
                     selectInput("in_name_hs", "Source layer:", '50', choices = '', selectize = FALSE)
                     # ),
                     #)
                     # ,
                     # textInput('out_name_sur', label = 'New layer name:', value = "",
                     #           width = '100%', placeholder = 'NameOfNewLayertoCreate')
                     #tags$tr(tags$td(style = "width: 20%", align = "center",),
              ),

              column(1,

                     # tags$table(
                     #   style = "width: 100%", align = "left",
                     #   tags$tr(
                     #     tags$td(style = "width: 25%", align = "center",
                     #             #
                     #     )),
                     #   tags$tr(
                     #     tags$td(style = "width: 25%", align = "center",
                     #             br(),
                     #
                     #
                     #             ,
                     #     )),
                     #   tags$tr(
                     #     tags$td(style = "width: 25%", align = "center",
                     #             h6(""),
                     #             ## -
                     #     ))
                     # ),
                     div(style = "margin-top: 20px"),
                     actionButton("h2r", HTML("Get Resistance"), icon = icon("play"))),
              column(1,  div(style = "margin-top: 20px"),
                     downloadButton('tifDwn', 'Download') )
            ),

            # tags$tr(tags$td(style = "width: 20%", align = "center", ), ),
            #   tags$td(#style = "width: 60%",
            #    align = "center", ),
            #   tags$td(align = "left", ),
            #   tags$td(align = "left", )
            #   ) ) ),

            # fluidPage(
            #  column(2, textInput("in_sur_3", "Min-grid:", '0')),
            #  column(2, textInput("in_sur_4", "Max-grid:", '100')),
            #  column(2, textInput("in_sur_5", "Max-resistance:", '100')),
            #  column(1, textInput("in_sur_6", "Shape:", '1')),
            #  column(2, textInput("in_sur_7", "No Data:", '-9999')),
            # ),
            fluidPage(
              leaflet::leafletOutput("ll_map_h2r", height = "600px") %>%
                shinycssloaders::withSpinner(color="#0dc5c1")
            ),
            br(),
            shinydashboard::box(
              width = 12, solidHeader = T, collapsible = T,
              title = "Habitat 2 resistance parameters info", status = "info", collapsed = TRUE
              ,

              includeMarkdown(system.file(package = 'cola', 'docs/fun_s2res_py.md'))

              #fluidRow(

              # column(width = 4,
              #    h6('Min-grid *Change to Min. value-Minimum suitability value. This is automatically derived from the input file. To change it, type in a new value.
              #  Max-grid *Change to Max. value-Maximum suitability value. This is automatically derived from the input file. To change it, type in a new value.
              #  ')),
              # column(width = 4, h5('Hallo')),
              # column(width = 4, h5('Hello'))

              #)
            ) # close box
          ),
          # UI EDIT ----

          shinydashboard::tabItem(
            tabName = 'tab_edit',
            fluidRow(
              column(4, h2(' Customize surface resistance', style="text-align: center;")),
              column(8, verbatimTextOutput("vout_edi") , # %>%shinycssloaders::withSpinner(color="#0dc5c1")
                     tags$head(tags$style("#vout_edi{overflow-y:scroll; max-height: 70px}"))
              )
            ),

            # fluidPage(
            #  column(1, numericInput("in_edi_val", label = "Value to add/replace:", value = 0),
            #     numericInput("in_edi_wid", label = "Pixel width:", value = 1)),
            #  column(3,
            #     h6(paste(
            #      #"Draw only one geometry type at the time.",
            #      #"Only last type of polygon(s) will be used.",
            #      "Use a positive or negative single value other than 0.",
            #      "Please remove existing polygons before running again. ")),
            #  checkboxInput("in_edi_che", "All pix. touched", FALSE)),
            #  column(2, selectInput("in_edi_rs", "Source layer:", '50', choices = ''),
            #     textInput('name_edi', label = 'New layer name:', value = "",
            #          width = '100%', placeholder = 'NameOfNewLayertoCreate')),
            #  column(3, actionButton("edi", HTML("Add vals"), icon = icon("play")),
            #     br(),
            #     actionButton("rpl", HTML("Replace vals"), icon = icon("play"))
            #     ),
            #  column(1,
            #     htmlOutput(outputId = 'out_par_ediA', fill = TRUE),
            #     downloadButton('editifDwn', 'Download')
            #
            #  )
            # ),

            fluidPage(
              column(1,
                     tags$table(style = "width: 100%", align = "left",
                                tags$tr( tags$td(style = "width: 25%", align = "center", htmlOutput(outputId = 'out_par_ediA', fill = TRUE))))
              ),
              # column(2,
              #        h6(
              #          paste(
              #            "Use a positive or negative single value other than 0.",
              #            "Please remove existing polygons before running again. ")
              #          )),
              column(2,
                     textInput("in_edi_val", label = "Value:", value = 0)),
              column(2,
                     numericInput("in_edi_wid", label = "Pixel width:", value = 1)
              ), # to add/replace
              # column(2,
              #        h6(paste("The resulting layer will show only raster values greater than 1.",
              #                 "Please remove existing polygons before running again. "))),
              column(2,
                     selectInput("in_name_sur_edi", "Source layer:", '', choices = '', selectize = FALSE)
                     # , textInput('out_name_sur_edi', label = 'New layer name:', value = "", width = '100%', placeholder = 'NameNewResistance')
              ),
              column(1, div(style = "margin-top: 10px"),
                     checkboxInput("in_edi_che", "All pix. touched", FALSE)),
              #column(2, selectInput("in_edi_rs", "Source layer:", '50', choices = '')),
              # column(2, textInput('name_edi', label = 'New layer name:', value = "",
              #           width = '100%', placeholder = 'NameOfNewLayertoCreate')),
              column(1, style = "padding-top:20px; ",
                     actionButton("edi", HTML("Add vals"), icon = icon("plus"))),
              column(1, div(style = "margin-top: 20px"),
                     actionButton("rpl", HTML("Replace vals"), icon = icon("repeat"))),
              column(1, style = "padding-top:20px; padding-left:20px; ",
                     downloadButton('editifDwn', 'Download'))

            ),

            fluidPage(
              leaflet::leafletOutput("ll_map_edi", height = "600px") %>%
                shinycssloaders::withSpinner(color="#0dc5c1")),

            br()
            #       ,
            #       shinydashboard::box(
            #        width = 12, solidHeader = T, collapsible = T,
            #        title = "Editing resistance parameters info", status = "info", collapsed = TRUE
            #        ,
            #
            #        #fluidRow(
            #        column(width = 4,
            #           h6('Min-grid *Change to Min. value
            # -Minimum suitability value. This is automatically derived from the input file. To change it, type in a new value.
            #
            #         Max-grid *Change to Max. value
            # -Maximum suitability value. This is automatically derived from the input file. To change it, type in a new value.
            #
            #         ')),
            #        column(width = 4, h5('Hallo')),
            #        column(width = 4, h5('Hello'))
            #        #)
            #       ) # close box
          ),

          # UI POINTS ----
          shinydashboard::tabItem(
            tabName = 'tab_points',
            fluidRow(
              column(4, h2(' Create points', style="text-align: center;")),
              column(8, verbatimTextOutput("vout_points") , # %>%shinycssloaders::withSpinner(color="#0dc5c1")
                     tags$head(tags$style("#vout_points{overflow-y:scroll; max-height: 70px}"))
              )
            ),

            fluidPage(
              column(1, htmlOutput(outputId = 'out_par_ptsA', fill = TRUE)),
              column(2, textInput("in_points_3", "Min. val:", '2')),
              column(2, textInput("in_points_4", "Max. val:", '95')),
              column(2, textInput("in_points_5", "# of points:", '100')),
              column(2, selectInput("in_points_ly", "Source layer:", '', choices = '')),
              # column(2, textInput('out_name_pts', label = 'New layer name:', value = "",
              #                     width = '100%', placeholder = 'Name new layer')),
              # column(2, textInput('name_edi', label = 'New layer name:', value = "",
              #           width = '100%', placeholder = 'NameOfNewLayertoCreate')),
              column(1, div(style = "margin-top: 20px"), actionButton("points_py", "Create points", icon = icon("play"))),
              column(1, style = "padding-top:20px; padding-left:20px; ", downloadButton('ptsDwn', 'Download'))
            ),
            leaflet::leafletOutput("ll_map_points", height = "600px") %>%shinycssloaders::withSpinner(color="#0dc5c1"),

            br(),
            shinydashboard::box(
              width = 12, solidHeader = T, collapsible = T,
              title = "Create points parameters info", status = "info", collapsed = TRUE
              ,

              #fluidRow(

              #)
              includeMarkdown(system.file(package = 'cola', 'docs/fun_points_py.md'))

            ) # close box
          ),

          ##> vout_points; ll_map_points; points_py; in_points_3 -- 5


          # UI DISTANCE ----
          shinydashboard::tabItem(
            tabName = 'tab_distance',
            fluidRow(
              column(4, h2(' Create Distance Matrix', style="text-align: center;")),
              column(8, verbatimTextOutput("vout_dist") , # %>%shinycssloaders::withSpinner(color="#0dc5c1")
                     tags$head(tags$style("#vout_dist{overflow-y:scroll; max-height: 70px}"))
              )
            ),

            fluidRow(
              column(12,
                     fluidRow(
                       column(2,
                              tags$table(
                                style = "width: 100%", align = "left",
                                tags$tr(
                                  tags$td(style = "width: 25%", align = "center",
                                          htmlOutput(outputId = 'out_par_distA', fill = TRUE)
                                  ),
                                  tags$td(style = "width: 25%", align = "center",
                                          htmlOutput(outputId = 'out_par_distB', fill = TRUE))
                                ))),
                       column(3, textInput("in_dist_3", "Distance threshold (cost units):", '2000000')),
                       column(2, selectInput("in_name_sur_dis", "Source layer:", '', choices = '')),

                       # column(2, textInput('out_name_dst', label = 'New CSV name:', value = "",
                       #                     width = '100%', placeholder = 'Name new CSV')),
                       column(1,
                              tags$table( style = "width: 100%", align = "center",
                                          tags$tr(
                                            tags$td(style = "width: 25%", align = "center",
                                                    htmlOutput(outputId = 'out_par_distC', fill = TRUE))
                                          ))
                       ),
                       column(1, div(style = "margin-top: 20px"), actionButton("dist_py", "Get matrix", icon = icon("play"))),
                       column(1, div(style = "margin-top: 20px"), downloadButton('csvDwn', 'Download'))
                     )
              )
              # , column(3,
              #    fluidRow(
              #     #column(9,
              #     #shinydashboard::valueBoxOutput("dist_box1") %>%shinycssloaders::withSpinner(color="#0dc5c1")
              #     #)
              #    ))
            ),
            leaflet::leafletOutput("ll_map_dist", height = "600px") %>%shinycssloaders::withSpinner(color="#0dc5c1"),
            br(),
            shinydashboard::box(
              width = 12, solidHeader = T, collapsible = T,
              title = "Distance matrix 2 resistance parameters info", status = "info", collapsed = TRUE
              ,
              includeMarkdown(system.file(package = 'cola', 'docs/fun_cdmat_py.md'))

            ) # close box
          ),
          ##> vout_dist; ll_map_dist; dist_py; in_distance_3, in_distance_shp in_dist_tif

          # UI CDPOP ----

          shinydashboard::tabItem(
            'tab_cdpop',
            fluidPage(
              #includeMarkdown("md_intro.md")
              fluidRow(
                column(3,
                       tags$td(style = "width: 25%", align = "top",
                               h3(' Population dynamics',
                                  style="text-align: center;vertical-align: top")
                       ) # , h4(' Run CDPOP module. ')
                ),
                column(9, verbatimTextOutput("vout_cdp") , # %>%shinycssloaders::withSpinner(color="#0dc5c1")
                       tags$head(tags$style("#vout_cdp{overflow-y:scroll; max-height: 70px}")))
              ),

              fluidRow(
                column(width = 2,
                       tags$table(
                         style = "width: 100%", align = "left",
                         tags$tr(
                           tags$td(style = "width: 25%", align = "center",
                                   htmlOutput(outputId = 'out_par_cdpoA', fill = TRUE)),
                           tags$td(style = "width: 25%", align = "center",
                                   htmlOutput(outputId = 'out_par_cdpoB', fill = TRUE))
                         ))),
                column(2, selectInput("in_name_dis_cdp", "Source matrix:", '', choices = '')),
                column(width = 2,
                       numericInput("in_cdp_pr", label = "Percentage of empty coords:", value = 0)
                ),
                column(width = 2,
                       checkboxInput('cdpop_mort', 'Mortality from resistance?', value = TRUE, width = NULL)),

                column(2, selectInput("in_name_sur_cdp", "Source mortality layer:", '', choices = '')),

                column(width = 2,
                       div(style = "margin-top: 20px"),
                       actionButton("run_cdpop", 'Run CDPOP'),
                       downloadButton('cdpDwn', 'Download'))

              ),

              fluidRow(
                # tableOutput("cdpop_files"),
                # shinydashboard::valueBoxOutput("cdpop_box2"),
                # actionButton("cdpop_check2", "Check files"),
                # uiOut put("out_cdpop_files"),
                DT::dataTableOutput(outputId = "out_cdpop_filestable"),
                column(width = 6,
                       leaflet::leafletOutput("ll_map_cdp", height = "600px") %>% shinycssloaders::withSpinner(color="#0dc5c1")
                ),
                column(width = 6,
                       fluidRow(
                         column(width = 6,
                                selectizeInput(inputId = 'cdpop_ans_yy', 'Generation to plot:', choices = c(''), )),
                         column(width = 6,
                                actionButton("mapcdpop", "Load generation map"))
                       ),

                       tabsetPanel(
                         type = "pills",
                         tabPanel( "Population", highcharter::highchartOutput("hccdpop1")
                                   %>%shinycssloaders::withSpinner(color="#0dc5c1")),
                         tabPanel( "Alleles", highcharter::highchartOutput("hccdpop2") #, height = "800px")
                                   %>%shinycssloaders::withSpinner(color="#0dc5c1")),
                         tabPanel( "Heterozygosity", highcharter::highchartOutput("hccdpop3") #, height = "800px")
                                   %>%shinycssloaders::withSpinner(color="#0dc5c1"))
                       )
                )
              ),

              br(),

              fillRow(
                #column(width = 12,
                shinydashboard::box(

                  width = 12, solidHeader = T, collapsible = T,
                  title = "Advanced parameters", status = "info", collapsed = TRUE
                  ,

                  fluidRow(
                    column(width = 4,
                           #h1('Hola'),
                           fileInput("in_cdpop_xy", "XY CSV File", accept = ".csv")),
                    column(width = 4,
                           #h1('Hallo'),
                           fileInput("in_cdpop_age", "Ages CSV File", accept = ".csv")),
                    column(width = 4,
                           #h1('Hey'),
                           fileInput("in_cdpop_cd", "CDmatrix CSV File", accept = ".csv"))
                  ),

                  fluidRow(
                    column(
                      width = 3,
                      actionButton("in_cdpop_pardef", "Load sample invars parameters file"),
                    ),
                    column(
                      width = 3,
                      actionButton("in_cdpop_save", "Save edited params file"),
                    ),
                    column(
                      width = 4,
                      fileInput("in_cdpop_par", "invars CSV File", accept = ".csv"),
                      # textInput("textbox", label="Input the value to replace:"),
                      # actionButton("replacevalues", label = 'Replace values'),
                      # uiOut put("selectUI"),
                      # actionButton("deleteRows", "Delete Rows"),
                      # actionButton("addcolumn", "Add Column"),
                      # actionButton("removecolumn", "Remove last column"),
                      # actionButton("Splitcolumn", "SplitColumn"),
                      # actionButton("Undo", 'Undo')
                    ),
                    column( width = 2,
                            checkboxInput("header", "Header", TRUE),
                            # actionButton("cdpop_check1", "Check files"),
                            # shinydashboard::valueBoxOutput("cdpop_box1")
                    ),
                  ),
                  fluidRow(
                    column(width = 12,
                           DT::dataTableOutput(outputId = "table1"),
                           plotOutput("cdpop_params"))
                  )
                )
              )
            )
          ),

          # UI CRK ----
          shinydashboard::tabItem(
            tabName = 'tab_kernels',
            fluidRow(
              column(4, h2(' Create kernels', style="text-align: center;")),
              column(8, verbatimTextOutput("vout_crk") , # %>%shinycssloaders::withSpinner(color="#0dc5c1")
                     tags$head(tags$style("#vout_crk{overflow-y:scroll; max-height: 70px}"))
              )
            ),
            fluidPage(
              column(1, div(style = "margin-top: 0px"), htmlOutput(outputId = 'out_par_crkB', fill = TRUE)),
              column(1, div(style = "margin-top: 10px"), htmlOutput(outputId = 'out_par_crkA', fill = TRUE)),
              column(2, textInput("in_crk_4", "Max. dispersal distance:", '1000000')),
              column(1, selectInput(inputId = "in_crk_5", label = "Shape:",
                                    choices = c( 'linear', 'gaussian', 'exponential'), # 'RH',
                                    selected = 'linear')),
              column(1, textInput("in_crk_h", "Half distance:", '', placeholder = 'default')),
              column(1, selectInput(inputId = "in_crk_t", label = "Transform?:",
                                    choices = c( 'yes', 'no'), selected = 'no')),
              # (input$in_crk_t)
              column(1, textInput("in_crk_6", "Kernel volume:", '1')),
              column(2, selectInput("in_name_sur_crk", "Source layer:", '', choices = '')
                     # ,
                     # textInput('out_name_crk', label = 'New layer name:', value = "",
                     #           width = '100%', placeholder = 'Name new layer')
              ),
              column(1, actionButton("crk", "Get kernels", icon = icon("play")),
                     actionButton("crk2", "Get kernels (heavy)", icon = icon("play"))),
              column(1, downloadButton('crkDwn', 'Download')),
            ),

            leaflet::leafletOutput("ll_map_crk", height = "600px") %>%shinycssloaders::withSpinner(color="#0dc5c1"),
            # ll_map_crk crk vout_crk in_crk_3 4

            br(),
            shinydashboard::box(
              width = 12, solidHeader = T, collapsible = T,
              title = "Kernels parameters info", status = "info", collapsed = TRUE
              ,

              includeMarkdown(system.file(package = 'cola', 'docs/fun_crk_py.md'))

            )
          ),


          # UI LCC ----
          shinydashboard::tabItem(
            tabName = 'tab_corridors',
            fluidRow(
              column(4, h2(' Create corridors', style="text-align: center;")),
              column(8, verbatimTextOutput("vout_lcc") , # %>%shinycssloaders::withSpinner(color="#0dc5c1")
                     tags$head(tags$style("#vout_lcc{overflow-y:scroll; max-height: 70px}"))
              )
            ),
            fluidPage(
              column(1, htmlOutput(outputId = 'out_par_lccB', fill = TRUE)),
              column(1, htmlOutput(outputId = 'out_par_lccA', fill = TRUE)),

              column(2, textInput("in_lcc_4", "Max. dispersal distance:", '10000000')),
              column(2, textInput("in_lcc_5", "Smoothing factor:", '0')),
              column(2, textInput("in_lcc_6", "Tolerance:", '5')),
              column(2, selectInput("in_name_sur_lcc", "Source layer:", '50', choices = '')
                     # ,
                     # textInput('out_name_lcc', label = 'New layer name:', value = "",
                     #           width = '100%', placeholder = 'Name new layer')
              ),
              column(1, actionButton("lcc", "Get corridors", icon = icon("play")),
                     actionButton("lcc2", "Run (heavy)", icon = icon("play"))),
              column(1, downloadButton('lccDwn', 'Download'))

            ),
            leaflet::leafletOutput("ll_map_lcc", height = "600px") %>% shinycssloaders::withSpinner(color="#0dc5c1"),
            # ll_map_corr lcc vout_corr in_lcc_3 4 5
            br(),
            shinydashboard::box(
              width = 12, solidHeader = T, collapsible = T,
              title = "Corridors parameters info", status = "info", collapsed = TRUE
              ,
              #fluidRow(
              # column(width = 4, h5('Hola')),
              includeMarkdown(system.file(package = 'cola', 'docs/fun_lcc_py.md'))
              #)
            )
          ),


          #shinydashboard::tabItem('tab_plotting',
          #     h2(' Create plots'),
          #     leaflet::leafletOutput("ll_map_plot", height = "600px") %>%shinycssloaders::withSpinner(color="#0dc5c1")
          # ),
          #
          #shinydashboard::tabItem('tab_mapping',
          #     h2(' Create maps'),
          #     leaflet::leafletOutput("ll_map_map", height = "600px") %>%shinycssloaders::withSpinner(color="#0dc5c1")
          # ),

          # UI PRIOR ----
          shinydashboard::tabItem(
            tabName = 'tab_priori',
            fluidRow(
              column(4, h2(' Prioritization', style="text-align: center;")),
              column(8, verbatimTextOutput("vout_pri") , # %>%shinycssloaders::withSpinner(color="#0dc5c1")
                     tags$head(tags$style("#vout_pri{overflow-y:scroll; max-height: 70px}"))
              )
            ),
            #h6(paste("Only run this tool if you have more than two isolated patches on the kernels layers.")),

            fluidPage(
              column(1, htmlOutput(outputId = 'out_par_prioA', fill = TRUE)),
              column(1, htmlOutput(outputId = 'out_par_prioC', fill = TRUE)),
              column(1, htmlOutput(outputId = 'out_par_prioB', fill = TRUE)),
              column(1, style = "width: 12.5%;",   # 1.5 / 12 * 100
                     textInput("in_pri_5", "Quantile:", '0.5')),
              column(1, style = "width: 12.5%;",   # 1.5 / 12 * 100
                     numericInput("in_pri_6", "Tolerance:", 0)),
              column(1, style = "width: 12.5%;",   # 1.5 / 12 * 100
                     selectInput("in_name_sur_pri", "Source resistance:", '50', choices = '')),
              column(1, style = "width: 12.5%;",   # 1.5 / 12 * 100
                     selectInput("in_name_crk_pri", "Source kernel:", '50', choices = '')),
              column(1, style = "width: 12.5%;",   # 1.5 / 12 * 100
                     selectInput("in_name_lcc_pri", "Source corridor:", '50', choices = '')),
              # column(2, textInput('out_name_pri', label = 'New layer name:', value = "",
              #                     width = '100%', placeholder = 'Name new layer')),
              # column(4, textInput("in_pri_6", "Corridor tolerance:", '1000')),
              column(1, actionButton("pri", "Prioritize", icon = icon("play")),
                     downloadButton('priDwn', 'Download')),
            ),

            fluidPage(
              column(4,
                     sliderInput(inputId = 'pri_slider',label = 'Percentile:', 0.01, 0.99, 0.5, step = 0.01, width = '100%'),
                     tags$head(tags$style("#vout_pri{overflow-y:scroll; max-height: 70px}")),

                     leaflet::leafletOutput("ll_map_pri_prev", height = "500px") %>%shinycssloaders::withSpinner(color="#0dc5c1") ),
              column(8,
                     leaflet::leafletOutput("ll_map_pri", height = "600px") %>%shinycssloaders::withSpinner(color="#0dc5c1"),
              )
            ),
            br(),
            shinydashboard::box(
              width = 12, solidHeader = T, collapsible = T,
              title = "Priorization parameters info", status = "info", collapsed = TRUE
              ,

              includeMarkdown(system.file(package = 'cola', 'docs/fun_pri_py.md'))

            ) # close box
          ),


          # UI COMPARE ------
          shinydashboard::tabItem(
            tabName = 'tab_compare',

            # Top banner
            fluidRow(
              column(2, h2(' Compare results', style="text-align: up;")),
              column(5, verbatimTextOutput("vout_com1") #%>%shinycssloaders::withSpinner(color="#0dc5c1")
                     ,tags$head(tags$style("#vout_com1{overflow-y:scroll; max-height: 70px}"))
              ),
              column(2,
                     selectInput("in_com_ly", label = "Layers:", selected = '',
                                 choices = c('', #'Surface resistance',
                                             'Dispersal kernels', 'Corridors'))
              ),
              column(2, div(style = "margin-top: 20px"),
                     actionButton("com_py", "Compare", icon = icon("play")),
                     downloadButton('comDwn', 'Download'))
            ),

            # ,
            # column(8, verbatimTextOutput("vout_com") , # %>%shinycssloaders::withSpinner(color="#0dc5c1")
            #    tags$head(tags$style("#vout_crk{overflow-y:scroll; max-height: 70px}"))
            #)

            # fluidRow(
            #  column(2, br()),
            # ),
            # fluidPage(
            #  column(3, textInput("in_crk_4", "Distance threshold (meters x cost):", '25000')),
            #  column(3, selectInput(inputId = "in_crk_5", label = "Kernel shape:",
            #             choices = c( 'linear', 'gaussian'), # 'RH',
            #             selected = 'linear')),
            #  column(3, textInput("in_crk_6", "Kernel volume (meters x cost):", '1')),
            #  column(3, actionButton("crk", "Get kernels", icon = icon("play")),
            #     downloadButton('crkDwn', 'Download')),
            # ),
            #
            #  fluidRow(
            #   column(6,
            #      tabsetPanel(
            #       type = "pills",
            #       tabPanel(title = 'Map',
            #            #h2(' Comparing results', style="text-align: center;"),
            #            leaflet::leafletOutput("ll_map_com", height = "600px") %>%shinycssloaders::withSpinner(color="#0dc5c1")
            #
            #            #leaflet::leafletOutput("ll_map_cprA", height = "600px") %>%shinycssloaders::withSpinner(color="#0dc5c1"),
            #            #leaflet::leafletOutput("ll_map_cprB", height = "600px") %>%shinycssloaders::withSpinner(color="#0dc5c1"),
            #       ),
            #       tabPanel(title = 'Slider',
            #            h2(' Comparing results', style="text-align: center;")
            #            #leaflet::leafletOutput("ll_map_cprA", height = "600px") %>%shinycssloaders::withSpinner(color="#0dc5c1"),
            #            #leaflet::leafletOutput("ll_map_cprB", height = "600px") %>%shinycssloaders::withSpinner(color="#0dc5c1"),
            #       ),
            #
            #       tabPanel(title = 'Synced',
            #            fluidPage(
            #             h2(' Comparing results', style="text-align: center;")
            #             #column(6, leaflet::leafletOutput("ll_map_cpr1", height = "600px") %>% shinycssloaders::withSpinner(color="#0dc5c1")),
            #             #column(6, leaflet::leafletOutput("ll_map_cpr2", height = "600px") %>% shinycssloaders::withSpinner(color="#0dc5c1"))
            #            )
            #       ))
            #   ),
            #   column(6,
            #      tabsetPanel(
            #       type = "pills",
            #       tabPanel(title = 'PNG',
            #            imageOutput("png1"),
            #            imageOutput("png2")),
            #       tabPanel(title = 'Chart',
            #            highcharter::highchartOutput("hccomp1"#, height = "800px"
            #            ) %>%shinycssloaders::withSpinner(color="#0dc5c1"),
            #            highcharter::highchartOutput("hccomp2"
            #                          #, height = "800px"
            #            ) %>%shinycssloaders::withSpinner(color="#0dc5c1")
            #
            #            )
            #      )
            #   )
            #  )
            # ),

            fluidRow(
              column(6, leaflet::leafletOutput("ll_map_com", height = "600px") %>%
                       shinycssloaders::withSpinner(color="#0dc5c1")),
              column(6,
                     fluidRow(
                       column(12, verbatimTextOutput("vout_com") ),
                     ),
                     #conditionalPanel('input.in_com_ly =! ""',
                     # )
                     fluidRow(
                       column(6, selectInput("in_com_s0", label = 'Reference:',
                                             choices = c(''), selected = '',
                                             multiple = FALSE) ),
                       column(6,   checkboxGroupInput(inputId = "in_com_sX", label = 'Scenarios:',
                                                      choices = c(''), selected = '') )
                     ),

                     tabsetPanel(
                       type = "pills",
                       tabPanel( "Absolute", highcharter::highchartOutput("hccomp1") #, height = "800px")
                                 %>% shinycssloaders::withSpinner(color="#0dc5c1")),
                       tabPanel( "Relative", highcharter::highchartOutput("hccomp2") %>%
                                   shinycssloaders::withSpinner(color="#0dc5c1")),
                       tabPanel( "Abs. PNG", imageOutput("png1")),
                       tabPanel( "Rel. PNG", imageOutput("png2"))
                     )
              )
            ),

            # , br(),
            #  fluidRow(
            #   column(3, imageOutput("png1")),
            #   column(3, imageOutput("png2")),
            #   column(3, highcharter::highchartOutput("hccomp1"#, height = "800px"
            #   ) %>%shinycssloaders::withSpinner(color="#0dc5c1")),
            #   column(3, highcharter::highchartOutput("hccomp2"
            #                      #, height = "800px"
            #   ) %>%shinycssloaders::withSpinner(color="#0dc5c1"))
            #  )
            # )
            br(),
            shinydashboard::box(
              width = 12, solidHeader = T, collapsible = T,
              title = "Priorization parameters info", status = "info", collapsed = TRUE
              ,
              includeMarkdown(system.file(package = 'cola', 'docs/fun_lcc_compare_py.md'))

            ) # close box
          ), # close tabitem


          # UI PDF ----
          shinydashboard::tabItem(
            tabName = 'tab_pdf',
            mainPanel(
              tags$div(
                class = "container",
                # rowx(
                #  colx(3, textInput("pdfurl", "PDF URL"))
                # ),
                rowx(
                  #col(6, htmlOutput('pdfviewer')),
                  colx(6, tags$iframe(style="height:600px; width:100%",
                                      #src="http://localhost/ressources/pdf/R-Intro.pdf"
                                      #src="/home/shiny/connecting-landscapes/R/pdf_logoA.pdf"
                                      src="pdf.pdf"
                  )
                  )
                )
              )
            )
          ), # close tabitem

          # UI GENETICS ----

          shinydashboard::tabItem(
            tabName = 'tab_genetics',
            h2(' Landscape genetics'),
            h6('  Comming soon ... stay tuned')
          ),

          # UI LOCAL --------
          shinydashboard::tabItem(
            tabName = 'tab_local',

            h2(' Running this DSS locally'),
            tags$a(href="https://docs.google.com/presentation/d/1d2TgZGqDut8_HRP-xZnRnmA3W0OzP3-U/edit#slide=id.g3246e69e3fe_0_4",
                   "Check the latests installation slides!"),
            #h6('  Comming soon ... stay tuned'),

            includeMarkdown(
              system.file(package = 'cola', 'docs/md_cola_install.md')
            ),
            h2(' '),
            fluidRow(
              column(width = 10,
                     selectizeInput(width = "100%",
                                    "sel_error", "Select log file:",
                                    choices = list.files(path = path_error,
                                                         pattern = 'cola|connec'
                                    )),
              ),
              column(width = 2,
                     br(),
                     actionButton("read_error", HTML("Read file")))
            ),
            verbatimTextOutput("outerror"),

            shinydashboard::box(
              width = 12, solidHeader = T, collapsible = T,
              title = "", status = "info", collapsed = TRUE,
              column(4, textInput("sessInput", "", '')),
              column(4, actionButton("sessPath", "Run")),
              column(4, verbatimTextOutput("sessLog"))
            )
          ), # tab close


          # UI COORDS ----
          shinydashboard::tabItem(
            tabName = 'tab_coords',
            h2(' Assigning projection to your points or raster'),
            fluidPage(
              #              fluidRow(
              column(6,
                     column(7,
                            shiny::fileInput(
                              'in_uncrs_tif', 'Load ASCII or RSG file',
                              buttonLabel = 'Search', placeholder = 'No file',
                              accept=c('.asc', '.rsg', '.tif', '.img'), multiple=FALSE)
                     )
                     , column(3, div(style = "margin-bottom: 20px"),
                              actionButton("coo_tif", HTML("Assign raster projection"),
                                           icon = icon("play"))
                     ),

                     column(7 #div(style = "margin-top: -20px; margin-left: -20px; margin-right: -20px"),
                            , div(style = "margin-bottom: -20px")
                            , selectizeInput("sel_crs", "Select CRS:"
                                             ,  options = list(
                                               create = FALSE,        # Prevent creating new values
                                               highlight = TRUE,      # Highlight matches
                                               openOnFocus = TRUE,    # Show list when focused
                                               closeAfterSelect = TRUE
                                               # , searchField = "text"
                                               #,  # Search only in text field
                                               #                                          score = I("function(search) {
                                               #   return function(item) {
                                               #     return item.text.toLowerCase() === search.toLowerCase() ? 1 : 0;
                                               #   };
                                               # }")                   # Only exact matches score > 0
                                             )
                                             , choices = NULL)
                     )
                     , column(3
                              , div(style = "margin-top: 8px")
                              , downloadButton('newtifDwn', 'Download')
                     )
                     # , column(6, # div(style = "margin-top: 20px"),
              )
              , column(6, div(style = "margin-left: -20px; margin-right: -20px"),
                       column(7, shiny::fileInput(
                         'in_uncrs_pts', 'Load CSV or XY file',
                         buttonLabel = 'Search', placeholder = 'No file',
                         accept=c('.xy', '.csv'), multiple=FALSE)
                       )
                       , column(3, div(style = "margin-bottom: 20px"),
                                actionButton("coo_pts",
                                             HTML("Assign vector proyection"), icon = icon("play")))
                       , column(7
                                , div(style = "margin-bottom: -20px")
                                , selectizeInput("sel_crsvect", "Select", choices = NULL) #
                       )
                       , column(3, #div(style = "margin-top: 20px"),
                                downloadButton('newshpDwn', 'Download'))
              )
            ),

            # https://shiny.posit.co/r/articles/build/selectize/
            leaflet::leafletOutput("ll_coord", height = "600px") %>%shinycssloaders::withSpinner(color="#0dc5c1")
            ,
            br(),
            shinydashboard::box(
              width = 12, solidHeader = T, collapsible = T,
              title = "Coordinates parameters info", status = "info", collapsed = TRUE
              ,

              #fluidRow(
              column(width = 4,
                     h6('Load your ASCII or RSG raster or XY or CSV points formats. Then select the best CRS for your file, and hit the button "assign coords"'))
              # ,
              # column(width = 4, h5('Hallo')),
              # column(width = 4, h5('Hello'))
              #)
            ) # close box
          ), # close tabitem

          shinydashboard::tabItem('tab_example',
                                  fluidPage(plotOutput('plot0'),
                                            plotOutput('plot1'))
          ) # close tabitem
          # tab_home tab_surface tab_points tab_distance tab_cdpop
          # tab_corridors tab_kernels tab_plotting tab_Mapping tab_priori tab_genetics tablocal
        ) # Close TabItems
      ) # Close dashboardBody
  ) # close dashboardPage

} # UI + css

## Run the APP
shinyApp(ui, server)
