#' @import sf 
#' @import raster
#' @import dplyr
#' @importFrom grDevices adjustcolor dev.off pdf png grey
#' @importFrom graphics axis abline par
#' @importFrom nimbleSCR scaleCoordsToHabitatGrid
#' @importFrom abind abind
#' @importFrom utils data
#' @importFrom xtable xtable
#' 
#' @rdname processRovquantOutput
#' @export
processRovquantOutput_wolverine_SCR <- function(
  working.dir = NULL,
  nburnin = 0,
  niter = 100,
  thin = 1,
  thin2 = 1,
  extraction.res = 5000,
  years = NULL,
  overwrite = FALSE
){
  
  ## ------ 0. BASIC SET-UP ------
  
  if(is.null(working.dir)){working.dir <- getwd()}
  
  ##-- Extract date from the last cleaned data file
  DATE <- getMostRecent( 
    path = file.path(working.dir, "data"),
    pattern = "CleanData_wolverine")
  
  ##-- Initialize output list
  out <- list( SPECIES = "Wolverine",
               engSpecies = "wolverine",
               DATE = DATE)
  
  ##-- States alive
  alive.states <- 1
  
  
  
  ## ------ 1. LOAD NECESSARY INPUTS -----
  
  ##-- Females
  load(list.files(file.path(working.dir, "nimbleInFiles/SCR/female"), full.names = T)[1])
  nimDataF <- nimData
  nimInitsF <- nimInits
  
  ##-- Males
  load(list.files(file.path(working.dir, "nimbleInFiles/SCR/male"), full.names = T)[1])
  nimDataM <- nimData
  nimInitsM <- nimInits
  
  ##-- Remove unnecessary objects from memory
  rm(list = c("nimInits", "nimData"))
  gc(verbose = FALSE)
  
  ##-- Habitat
  load(file.path( working.dir, "data",
                  paste0("Habitat_wolverine_", DATE, ".RData")))
  
  ##-- Detectors
  load(file.path( working.dir, "data",
                  paste0("Detectors_wolverine_", DATE, ".RData")))
  
  ##-- Load filtered data
  load(file.path( working.dir, "data",
                  paste0("FilteredData_wolverine_", DATE, ".RData")))
  
  ##-- Habitat Rasters
  if(extraction.res <= 1000) {
    data(habitatRasterResolution, envir = environment()) 
    extraction.raster <- habitatRasterResolution$'1km'
    extraction.res <- 1000
  } else {
    if(extraction.res <= 2000){
      data(habitatRasterResolution, envir = environment()) 
      extraction.raster <- habitatRasterResolution$'2km'
      extraction.res <- 2000
    } else {
      if(extraction.res <= 5000){
        data(habitatRasterResolution, envir = environment()) 
        extraction.raster <- habitatRasterResolution$'5km'
        extraction.res <- 5000
      } else {
        if(extraction.res <= 10000){
          data(habitatRasterResolution, envir = environment()) 
          extraction.raster <- habitatRasterResolution$'10km'
          extraction.res <- 10000
        } else {
          data(habitatRasters, envir = environment()) 
          extraction.raster <- habitatRasters
          extraction.res <- 20000
        }}}}

  ##-- Extract year
  if(is.null(years)){
    years <- max(data.alive$data.sp$Year, na.rm = TRUE)
  }
  seasons <- paste(years, "/", substr(years+1, 3, 4), sep = "")
  
  ##-- Prepare raster of countries
  countryRaster <- habitatRasterResolution$`5km`[["Countries"]]
  
  
  
  ## ------ 2. PROCESS MCMC SAMPLES -----
  
  message("## Processing model MCMC outputs...")
  
  ##-- Check that a file with that name does not already exist to avoid overwriting
  mcmcTest <- TRUE
  if(!overwrite){
    fileName <- paste0("MCMC_wolverine_SCR_", DATE, ".RData")
    if (file.exists(file.path(working.dir, "data", fileName))) {
      message(paste0("A processed MCMC output file named '", fileName, "' already exists in: \n",
                     file.path(working.dir, "data")))
      message("Do you want to proceed and overwrite the existing processed MCMC output file? (y/n) ")
      question1 <- readLines(n = 1)
      if (regexpr(question1, 'y', ignore.case = TRUE) != 1) {
        message("Not overwriting existing files...")
        message(paste0("Loading '", fileName, "' instead..."))
        load(file.path(working.dir, "data", fileName))
        mcmcTest <- FALSE
      } else {
        message(paste0("Now overwriting '", fileName,"'.\n"))
      }
    }
  } 
  
  if(mcmcTest){
    ## ------   2.1. FEMALES -----
    
    ##-- Compile MCMC bites
    gc(verbose = FALSE)
    nimOutput_F <- collectMCMCbites( 
      path = file.path(working.dir, "nimbleOutFiles/SCR/female"),
      burnin = nburnin,
      thin = thin, 
      thin2 = thin2)
    
    ##-- Traceplots
    gc(verbose = FALSE)
    grDevices::pdf(file.path(working.dir, "figures/traceplots_SCR_F.pdf"))
    plot(nimOutput_F$samples[ ,!is.na(nimOutput_F$samples[[1]][1, ])])
    grDevices::dev.off()
    
    ##-- Process MCMC output
    gc(verbose = FALSE)
    results_F <- processCodaOutput( nimOutput_F$samples,
                                    params.omit = c("sxy","z"))
    
    gc(verbose = FALSE)
    resultsSXYZ_F <- processCodaOutput(nimOutput_F$samples2)
    
    ##-- Remove unnecessary objects from memory
    rm(list = c("nimOutput_F"))
    gc(verbose = FALSE)
    
    ##-- Rescale sxy to the original coordinate system
    dimnames(resultsSXYZ_F$sims.list$sxy)[[3]] <- c("x","y")
    resultsSXYZ_F$sims.list$sxy <- nimbleSCR::scaleCoordsToHabitatGrid(
      coordsData = resultsSXYZ_F$sims.list$sxy,
      coordsHabitatGridCenter = habitat$habitat.xy,
      scaleToGrid = FALSE)$coordsDataScaled
    
    ##-- Rescale sigma & dmean to the original coordinate system
    results_F$sims.list$sigma <- results_F$sims.list$sigma * raster::res(habitat$habitat.r)[1]
    results_F$sims.list$dmean <- results_F$sims.list$dmean * raster::res(habitat$habitat.r)[1]
    
    
    
    ## ------   2.2. MALES -----
    
    ##-- Compile MCMC bites
    gc(verbose = FALSE)
    nimOutput_M <- collectMCMCbites( 
      path = file.path(working.dir, "nimbleOutFiles/SCR/male"),
      burnin = nburnin,
      thin = thin, 
      thin2 = thin2)
    
    ##-- Traceplots
    gc(verbose = FALSE)
    grDevices::pdf(file.path(working.dir, "figures/traceplots_SCR_M.pdf"))
    plot(nimOutput_M$samples[ ,!is.na(nimOutput_M$samples[[1]][1, ])])
    dev.off()
    
    ##-- Process MCMC output
    gc(verbose = FALSE)
    results_M <- processCodaOutput( nimOutput_M$samples,
                                    params.omit = c("sxy","z"))
    gc(verbose = FALSE)
    resultsSXYZ_M <- processCodaOutput(nimOutput_M$samples2)
    
    ##-- Remove unnecessary objects from memory
    rm(list = c("nimOutput_M"))
    gc(verbose = FALSE)
    
    ##-- Rescale sxy to the original coordinate system
    dimnames(resultsSXYZ_M$sims.list$sxy)[[3]] <- c("x","y")
    resultsSXYZ_M$sims.list$sxy <- nimbleSCR::scaleCoordsToHabitatGrid(
      coordsData = resultsSXYZ_M$sims.list$sxy,
      coordsHabitatGridCenter = habitat$habitat.df,
      scaleToGrid = FALSE)$coordsDataScaled
    
    ##-- Rescale sigma & dmean to the original coordinate system
    results_M$sims.list$sigma <- results_M$sims.list$sigma * raster::res(habitat$habitat.r)[1]
    results_M$sims.list$dmean <- results_M$sims.list$dmean * raster::res(habitat$habitat.r)[1]
    
    
    
    ## ------   2.3. COMBINE MALES & FEMALES -----
    
    resultsSXYZ_MF <- resultsSXYZ_M
    
    ##-- Get minimum number of iterations between model F and M
    minIter <- min(dim(resultsSXYZ_F$sims.list$sxy)[1],
                   dim(resultsSXYZ_M$sims.list$sxy)[1])
    
    ##-- sxy
    resultsSXYZ_MF$sims.list$sxy <- abind::abind( resultsSXYZ_M$sims.list$sxy[1:minIter, , ],
                                                  resultsSXYZ_F$sims.list$sxy[1:minIter, , ],
                                                 along = 2)
    dimnames(resultsSXYZ_MF$sims.list$sxy)[[3]] <- c("x","y")
    
    ##-- z
    resultsSXYZ_MF$sims.list$z <- abind::abind(resultsSXYZ_M$sims.list$z[1:minIter, ],
                                               resultsSXYZ_F$sims.list$z[1:minIter, ],
                                               along = 2)
    
    ##-- sigma
    minIterSigma <- min( length(results_F$sims.list$sigma),
                         length(results_M$sims.list$sigma))
    iterSigma <- seq(1, minIterSigma, by = minIterSigma/minIter)
    resultsSXYZ_MF$sims.list$sigma <- cbind(results_M$sims.list$sigma[iterSigma],
                                            results_F$sims.list$sigma[iterSigma])
    dimnames(resultsSXYZ_MF$sims.list$sigma)[[2]] <- c("M","F")
    
    ##-- sex
    resultsSXYZ_MF$sims.list$sex <- rep(c("M","F"),
                                        c(dim(resultsSXYZ_M$sims.list$sxy)[2],
                                          dim(resultsSXYZ_F$sims.list$sxy)[2]))
    
    ##-- SAVE & LOAD DATA
    save( results_F, results_M, resultsSXYZ_MF,
          file = file.path( working.dir, "data",
                            paste0("MCMC_wolverine_SCR_", DATE, ".RData")))
  }
  
  ##-- Number of activity center posterior samples
  n.mcmc <- dim(resultsSXYZ_MF$sims.list$z)[1]
  gc(verbose = FALSE)
  
  
  
  ## ------ 3. EXTRACT DENSITY -----
  
  message("## Processing density outputs...")
  
  ##-- Reduce the size of the output to 'niter' MCMC samples
  if(n.mcmc >= niter) {
    iter <- round(seq(1, n.mcmc, length.out = niter))
  } else {
    message(paste0( "The number of MCMC samples available (", n.mcmc,
                    ") is less than niter = ", niter,
                    ".\nusing niter = ", n.mcmc, " instead."))
    iter <- 1:n.mcmc
  }
  
  ##-- Remove buffer from the habitat
  habitat.rWthBuffer <- habitat$habitat.rWthBuffer
  habitat.rWthBuffer[habitat.rWthBuffer[] %in% 0] <- NA
  searchedPolygon <- sf::st_as_sf(stars::st_as_stars(habitat.rWthBuffer), 
                                  as_points = FALSE, merge = TRUE)
  searchedPolygon <- searchedPolygon[searchedPolygon$Habitat > 0, ]
  
  ##-- Habitat raster with extent used in the model
  habitatPolygon5km <- raster::crop(extraction.raster$Habitat,
                                    habitat$habitat.r)
  
  ##-- Create raster of countries for extraction
  rrCountries <- extraction.raster$Countries
  rrCountries[extraction.raster$Countries[] %in% c(1,3)] <- NA
  areaCountriesTotal <- table(raster::factorValues(rrCountries, rrCountries[]))*raster::res(rrCountries)[1]*1e-6
  rrCountries <- raster::mask(rrCountries, searchedPolygon)
  rrCountries <- raster::crop(rrCountries, habitat$habitat.r)
  ##-- Calculate studied area of each country
  areaCountries <- table(raster::factorValues(rrCountries, rrCountries[]))*raster::res(rrCountries)[1]*1e-6 
  percCountries <- round(areaCountries/areaCountriesTotal, 2)
  percTotal <- round(sum(areaCountries)/sum(areaCountriesTotal),2)
  
  ##-- Create raster of counties for extraction
  levels(extraction.raster$Counties)[[1]][c(4,5,6,10,12,13,14,15,17,18,19,20),2] <- c(
    "Södermanland", "Östergötland","Jönköping", "Skåne", "Västra Götaland",
    "Värmland","Örebro","Västmanland","Gävleborg",
    "Västernorrland","Jämtland","Västerbotten")
  rrCounties <- extraction.raster$Counties
  rrCounties[extraction.raster$Countries[] %in% c(1,3)] <- NA
  areaCountiesTotal <- table(raster::factorValues(rrCounties, rrCounties[]))*res(rrCounties)[1]*1e-6
  rrCounties <- raster::mask(rrCounties, searchedPolygon)
  rrCounties <- raster::crop(rrCounties, habitat$habitat.r)
  ##-- Calculate studied area of each county
  areaCounties <- table(raster::factorValues(rrCounties, rrCounties[]))*res(rrCounties)[1]*1e-6
  areaCountiesTotal <- areaCountiesTotal[names(areaCountiesTotal) %in% names(areaCounties)]
  percCounties <- round(areaCounties/areaCountiesTotal, 2)
  
  ##-- Create raster of carnivore regions for extraction
  rrRegions <- extraction.raster$Regions
  rrRegions[extraction.raster$Countries %in% c(1,3)] <- NA
  rrRegions[rrRegions[ ] %in% c(18,19,20,21)] <- 1
  rrRegions[rrRegions[ ] %in% c(13,17,16,14,15,12,22,3)] <- 2
  rrRegions[rrRegions[ ] %in% c(4,5,10,6,7,9,11,8)] <- 3
  rrRegions <- ratify(rrRegions)
  levels(rrRegions)[[1]] <- data.frame(
    "ID" = c(1,2,3,23:30),
    "Regions"= c( "Norra","Mellersta","Södra",
                  "Region 3","Region 1","Region 2","Region 4",
                  "Region 7","Region 6","Region 8","Region 5"))
  areaRegionsTotal <- table(factorValues(rrRegions, rrRegions[]))*res(rrRegions)[1]*1e-6
  rrRegions <- mask(rrRegions, searchedPolygon)
  rrRegions <- crop(rrRegions, habitat$habitat.r)
  ##-- Calculate studied area of each region
  areaRegions <- table(factorValues(rrRegions,rrRegions[]))*res(rrRegions)[1]*1e-6
  areaRegionsTotal <- areaRegionsTotal[names(areaRegionsTotal) %in% names(areaRegions)]
  percRegions <- round(areaRegions/areaRegionsTotal, 2)
  
  ##-- Merge the percentages
  percAllRegions <- c(percTotal, percCountries, percRegions, percCounties)
  names(percAllRegions)[1] <- "Total"
  
  ##-- Calculate density only if necessary
  ##-- Check that a file with that name does not already exist to avoid overwriting
  densTest <- TRUE
  if(!overwrite){
    fileName <- paste0("Density_wolverine_SCR_", DATE, ".RData")
    if (file.exists(file.path(working.dir, "data", fileName))) {
      message(paste0("A density output file named '", fileName, "' already exists in: \n",
                     file.path(working.dir, "data")))
      message("Do you want to proceed and overwrite the existing density output file? (y/n) ")
      question1 <- readLines(n = 1)
      if (regexpr(question1, 'y', ignore.case = TRUE) != 1) {
        message("Not overwriting existing files...")
        message(paste0("Loading '", fileName, "' instead..."))
        load(file.path(working.dir, "data", fileName))
        densTest <- FALSE
      } else {
        message(paste0("Now overwriting '", fileName,"'.\n"))
      }
    }
  } 
  
  
  if(densTest){
    
    message("## Extracting population density... \n## This might take a while...")
    
    ## ------   1. PREPARE DENSITY EXTRACTION ------
    
    ##-- Get the objects to run the density function
    ##-- COUNTRY
    densityInputCountries <- suppressWarnings(getDensityInput(
      regions = rrCountries, 
      habitat = habitatPolygon5km,
      s = resultsSXYZ_MF$sims.list$sxy,
      plot.check = FALSE))
    # rownames(densityInputCountries$regions.rgmx)
    
    ##-- COUNTIES
    densityInputCounties <- suppressWarnings(getDensityInput( 
      regions = rrCounties, 
      habitat = habitatPolygon5km,
      s = resultsSXYZ_MF$sims.list$sxy,
      plot.check = FALSE))
    # rownames(densityInputCounties$regions.rgmx)
    
    ##-- REGIONS
    densityInputRegions <- suppressWarnings(getDensityInput( 
      regions = rrRegions, 
      habitat = habitatPolygon5km,
      s = resultsSXYZ_MF$sims.list$sxy,
      plot.check = FALSE))
    # rownames(densityInputRegions$regions.rgmx)
    
    ##-- Merge country, county & region matrices to allow simultaneous estimation
    regionID <- rbind( densityInputCountries$regions.rgmx,
                       densityInputRegions$regions.rgmx,
                       densityInputCounties$regions.rgmx)
    row.names(regionID) <- c(row.names(densityInputCountries$regions.rgmx),
                             row.names(densityInputRegions$regions.rgmx),
                             row.names(densityInputCounties$regions.rgmx))
    
    ##-- Free up space
    rm(list = c("densityInputCounties","densityInputCountries"))
    sx_extract <- densityInputRegions$sx
    sy_extract <- densityInputRegions$sy
    z_extract <- resultsSXYZ_MF$sims.list$z
    habitat.id_extract <- densityInputRegions$habitat.id
    habitat.xy_extract <- densityInputRegions$habitat.xy
    inputRaster <- densityInputRegions$regions.r
    rm(list = c("densityInputRegions"))
    
    
    
    ## ------   2. AC-BASED DENSITY ------
    
    ## ------     2.1. MALE & FEMALES ------
    
    ##-- EXTRACT DENSITY 
    ACdensity <- GetDensity(
      sx = sx_extract,
      sy = sy_extract,
      z = z_extract,
      IDmx = habitat.id_extract,
      aliveStates = alive.states,
      regionID = regionID,
      returnPosteriorCells = F)
    
    
    
    ## ------     2.2. MALE -----
    
    IDMales <- which(resultsSXYZ_MF$sims.list$sex == "M")
    
    ACdensityM <- GetDensity(
      sx = sx_extract[ ,IDMales],
      sy = sy_extract[ ,IDMales],
      z = z_extract[ ,IDMales],
      IDmx = habitat.id_extract,
      aliveStates = alive.states,
      regionID = regionID,
      returnPosteriorCells = F)
    
    
    
    ## ------     2.3. FEMALE -----
    
    IDFemales <- which(resultsSXYZ_MF$sims.list$sex == "F")
    
    ACdensityF <- GetDensity(
      sx = sx_extract[ ,IDFemales],
      sy = sy_extract[ ,IDFemales],
      z = z_extract[ ,IDFemales],
      IDmx = habitat.id_extract,
      aliveStates = alive.states,
      regionID = regionID,
      returnPosteriorCells = F)
    
    
    
    ## ------   3. UD-BASED DENSITY ------
    
    ##-- Combine male and female sigma
    sigma <- array(NA, c( dim(sx_extract)[1],
                          length(resultsSXYZ_MF$sims.list$sex)))
    for(i in 1:length(resultsSXYZ_MF$sims.list$sex)){
      if(resultsSXYZ_MF$sims.list$sex[i] == "M"){
        sigma[ ,i] <- resultsSXYZ_MF$sims.list$sigma[ ,"M"]
      } else {
        sigma[ ,i] <- resultsSXYZ_MF$sims.list$sigma[ ,"F"]
      }
    }#i
    
    ##-- Rescale sigma to the raster resolution
    sigma <- sigma/raster::res(rrRegions)[1]
    
    UDdensity <- rovquantR::GetSpaceUse(
      sx = sx_extract[iter, ],
      sy = sy_extract[iter, ],
      z = z_extract[iter, ],
      sigma = sigma[iter, ],
      habitatxy = habitat.xy_extract,
      aliveStates = alive.states,
      regionID = regionID[c("Norway","Sweden"), ], 
      display_progress = TRUE,
      returnPosteriorCells = FALSE)
    
    ##-- Free up space
    UDdensity$MedianCell <- NULL
    UDdensity$CVCell <- NULL
    UDdensity$CILCell <- NULL
    UDdensity$CIHCell <- NULL
    
    
    
    ## ------   4. SAVE DENSITY OBJECTS ------
    
    save( inputRaster,
          ACdensity,
          ACdensityF,
          ACdensityM,
          UDdensity,
          file = file.path( working.dir, "data",
                            paste0("Density_wolverine_SCR_", DATE, ".RData")))
  } 
  
  

  ## ------ 4. FIGURES -----
  
  ##-- Plot parameters
  diffSex <- 0.2
  colCountries <- c("firebrick2", "deepskyblue2", "black")
  names(colCountries) <- c("Norway","Sweden", "Total")
  colCause  <- adjustcolor( c("#E69F00","#009E73"), 0.5)
  
  
  
  ## ------   4.1. DENSITY MAPS -----
  
  message("## Plotting population density maps...") 
  
  ##-- Create 5km raster for plotting
  rrNorway <- extraction.raster[["Countries"]]
  rrNorway[!rrNorway[] %in% c(2,4)] <- NA
  rrNorway[rrNorway[] %in% c(2,4)] <- 1
  rrNorway <- raster::crop(rrNorway, habitat$habitat.r)
  rrCombined <- rrRegions + rrNorway
  
  ##-- AC-density maps
  plotDensityMaps(
    input = inputRaster,
    estimates = list(ACdensity),
    unit = 100,
    mask = rrCombined,
    background = COUNTRIES,
    type = c("last.year"),
    path = working.dir,
    name = "AC_Density_SCR")
  
  ##-- UD-density maps
  plotDensityMaps( 
    input = inputRaster,
    estimates = list(UDdensity),
    unit = 100,
    mask = rrCombined,
    background = COUNTRIES,
    type = c("last.year"),#,"summary","summary_NOR"),
    species = "wolverine",
    labels = list("nor" = ACdensity$summary["Norway",c("95%CILow","95%CIHigh")],
                  "swe" = ACdensity$summary["Sweden",c("95%CILow","95%CIHigh")],
                  "both" = ACdensity$summary["Total",c("95%CILow","95%CIHigh")]),
    x.labels = c(0.3,0.75,0.7),
    y.labels = c(0.8,0.7,0.05),
    path = working.dir,
    name = "UD_Density_SCR")

  
  
  
  ## ------ 5. TABLES -----
  
  gc(verbose = FALSE)
  
  ## ------   5.1. ABUNDANCE ------
  
  ##-- Set-up names for tables
  regionNames_NOR <- sort(row.names(ACdensity$summary)[grep("Region",row.names(ACdensity$summary))])
  countyNames_NOR <- sort(unique(factorValues(rrCounties, rrCounties[rrRegions[] > 3], layer = 1)[,1]))
  countyNames_North <- sort(unique(factorValues(rrCounties, rrCounties[rrRegions[] %in% 1], layer=1)[,1]))
  countyNames_Middle <- sort(unique(factorValues(rrCounties, rrCounties[rrRegions[] %in% 2], layer=1)[,1]))
  countyNames_South <- sort(unique(factorValues(rrCounties, rrCounties[rrRegions[] %in% 3], layer=1)[,1]))
  
  rownames_Table <- c( "Total",
                       "Norway", regionNames_NOR,
                       "Sweden",
                       "Norra", countyNames_North,
                       "Mellersta", countyNames_Middle,
                       "Södra", countyNames_South)
  
  rownames_Table_NOR <- c( "Total",
                           "Norway", countyNames_NOR,
                           "Sweden", countyNames_North, countyNames_Middle, countyNames_South)
  
  ##-- Fix names for .tex table and add grey color for Norrbotten
  countyNames_North_tex <- countyNames_North
  countyNames_North_tex[countyNames_North_tex %in% "Norrbotten"] <- "\\textcolor[gray]{.5}{Norrbotten}"
  
  rownames_Table_tex1 <- c("TOTAL",
                           "\\hspace{0.25cm}NORWAY",
                           paste0("\\hspace{0.5cm}", regionNames_NOR),
                           "\\hspace{0.25cm}SWEDEN",
                           "\\hspace{0.5cm}Norra",
                           paste0("\\hspace{0.75cm}", countyNames_North),
                           "\\hspace{0.5cm}Mellersta",
                           paste0("\\hspace{0.75cm}", countyNames_Middle),
                           "\\hspace{0.5cm}Södra",
                           paste0("\\hspace{0.75cm}", countyNames_South))
  
  rownames_Table_tex2 <- c("TOTAL",
                           "\\hspace{0.25cm}NORWAY",
                           paste0("\\hspace{0.5cm}", regionNames_NOR),
                           "\\hspace{0.25cm}SWEDEN",
                           "\\hspace{0.5cm}Norra",
                           paste0("\\hspace{0.75cm}", countyNames_North_tex),
                           "\\hspace{0.5cm}Mellersta",
                           paste0("\\hspace{0.75cm}", countyNames_Middle),
                           "\\hspace{0.5cm}Södra",
                           paste0("\\hspace{0.75cm}", countyNames_South))
  
  rownames_Table_tex_NOR <- c("TOTAL",
                              "\\hspace{0.25cm}NORWAY",
                              paste0("\\hspace{0.5cm}", countyNames_NOR),
                              "\\hspace{0.25cm}SWEDEN",
                              paste0("\\hspace{0.5cm}", countyNames_North_tex),
                              paste0("\\hspace{0.5cm}", countyNames_Middle),
                              paste0("\\hspace{0.5cm}", countyNames_South))
  
  
  
  ## ------     5.1.1. LAST YEAR, N PER SEX PER REGION ------
  
  NCountyEstimatesLastRegions <- matrix("", ncol = 3, nrow = length(rownames_Table))
  row.names(NCountyEstimatesLastRegions) <- rownames_Table
  colnames(NCountyEstimatesLastRegions) <- c("Females","Males","Total")
  
  ##-- Fill in table 
  ##-- FEMALES
  NCountyEstimatesLastRegions[ ,"Females"] <- paste0(
    round(ACdensityF$summary[rownames_Table,"mean"], digits = 1)," (",
    round(ACdensityF$summary[rownames_Table,"95%CILow"], digits = 0),"-",
    round(ACdensityF$summary[rownames_Table,"95%CIHigh"], digits = 0),")")
  
  ##-- MALES 
  NCountyEstimatesLastRegions[ ,"Males"] <- paste0(
    round(ACdensityM$summary[rownames_Table,"mean"], digits = 1)," (",
    round(ACdensityM$summary[rownames_Table,"95%CILow"], digits = 0),"-",
    round(ACdensityM$summary[rownames_Table,"95%CIHigh"], digits = 0),")")
  
  ##-- TOTAL 
  NCountyEstimatesLastRegions[ ,"Total"] <- paste0(
    round(ACdensity$summary[rownames_Table,"mean"], digits = 1)," (",
    round(ACdensity$summary[rownames_Table,"95%CILow"], digits = 0),"-",
    round(ACdensity$summary[rownames_Table,"95%CIHigh"], digits = 0),")")
  
  
  ##-- Export .csv
  write.csv( NCountyEstimatesLastRegions,
             file = file.path(working.dir, "tables/N_LastYearPerSex_region_SCR.csv"))
  #,fileEncoding = "latin1")
  
  ##-- Fix row names
  row.names(NCountyEstimatesLastRegions) <- rownames_Table_tex1
  
  ##-- Export .tex 
  print(xtable( NCountyEstimatesLastRegions,
                type = "latex",
                align = paste(c("l",rep("c",ncol(NCountyEstimatesLastRegions))), collapse = "")),
        sanitize.text.function = function(x){x},
        # scalebox=.8,
        floating = FALSE,
        add.to.row = list(list(seq(1,nrow(NCountyEstimatesLastRegions), by = 2)),
                          "\\rowcolor[gray]{.95} "),
        file = file.path(working.dir, "tables/N_LastYearPerSex_region_SCR.tex"))
  
  
  
  ## ------     5.1.2. LAST YEAR, N PER SEX PER REGION WITH PROPORTION OF AREA COVERED ------
  
  NCountyEstimatesLastRegions <- matrix("", ncol = 4, nrow = length(rownames_Table))
  row.names(NCountyEstimatesLastRegions) <- rownames_Table
  colnames(NCountyEstimatesLastRegions) <- c("Females","Males","Total","\\% Area")
  
  ##-- Fill in table 
  ##-- FEMALES
  NCountyEstimatesLastRegions[ ,"Females"] <- paste0(
    round(ACdensityF$summary[rownames_Table,"mean"], digits = 1)," (",
    round(ACdensityF$summary[rownames_Table,"95%CILow"], digits = 0),"-",
    round(ACdensityF$summary[rownames_Table,"95%CIHigh"], digits = 0),")")
  
  ##-- MALES 
  NCountyEstimatesLastRegions[ ,"Males"] <- paste0(
    round(ACdensityM$summary[rownames_Table,"mean"], digits = 1)," (",
    round(ACdensityM$summary[rownames_Table,"95%CILow"], digits = 0),"-",
    round(ACdensityM$summary[rownames_Table,"95%CIHigh"], digits = 0),")")
  
  ##-- TOTAL 
  NCountyEstimatesLastRegions[ ,"Total"] <- paste0(
    round(ACdensity$summary[rownames_Table,"mean"], digits = 1)," (",
    round(ACdensity$summary[rownames_Table,"95%CILow"], digits = 0),"-",
    round(ACdensity$summary[rownames_Table,"95%CIHigh"], digits = 0),")")
  
  ##-- AREA
  NCountyEstimatesLastRegions[ ,"\\% Area"] <- round(percAllRegions[rownames_Table]*100, digits = 0)
  ##-- Round up
  NCountyEstimatesLastRegions[NCountyEstimatesLastRegions[,4] %in% c("98","99"),4] <- 100
  
  ##--  Export .csv
  write.csv( NCountyEstimatesLastRegions,
             file = file.path(working.dir, "tables/NLastYearPerSexArea_SCR.csv"))
  #,fileEncoding = "latin1")
  
  ##--  Export .tex
  row.names(NCountyEstimatesLastRegions) <- rownames_Table_tex1
  
  print(xtable(NCountyEstimatesLastRegions,
               type = "latex",
               align = paste(c("l",rep("c",ncol(NCountyEstimatesLastRegions)-1),"||c"),collapse = "")),
        sanitize.text.function=function(x){x},
        # scalebox=.8,
        floating = FALSE,
        add.to.row = list( list(seq(1,nrow(NCountyEstimatesLastRegions), by = 2)),
                           "\\rowcolor[gray]{.95} "),
        file = file.path(working.dir, "tables/NLastYearPerSexArea_SCR.tex"))
  
  
  
  ## ------     5.1.3. LAST YEAR, N PER SEX PER COUNTY ------
  
  NCountyEstimatesLast <- matrix("", ncol = 3, nrow = length(rownames_Table_NOR))
  row.names(NCountyEstimatesLast) <- rownames_Table_NOR
  colnames(NCountyEstimatesLast) <- c("Females","Males","Total")
  
  ##-- Fill in table 
  ##-- FEMALES
  NCountyEstimatesLast[ ,"Females"] <- paste0(
    round(ACdensityF$summary[rownames_Table_NOR,"mean"], digits = 1)," (",
    round(ACdensityF$summary[rownames_Table_NOR,"95%CILow"], digits = 0),"-",
    round(ACdensityF$summary[rownames_Table_NOR,"95%CIHigh"], digits = 0),")")
  
  ##-- MALES 
  NCountyEstimatesLast[ ,"Males"] <- paste0(
    round(ACdensityM$summary[rownames_Table_NOR,"mean"], digits = 1)," (",
    round(ACdensityM$summary[rownames_Table_NOR,"95%CILow"], digits = 0),"-",
    round(ACdensityM$summary[rownames_Table_NOR,"95%CIHigh"], digits = 0),")")
  
  ##-- TOTAL 
  NCountyEstimatesLast[ ,"Total"] <- paste0(
    round(ACdensity$summary[rownames_Table_NOR,"mean"], digits = 1)," (",
    round(ACdensity$summary[rownames_Table_NOR,"95%CILow"], digits = 0),"-",
    round(ACdensity$summary[rownames_Table_NOR,"95%CIHigh"], digits = 0),")")
  
  
  ##-- Export .csv
  write.csv( NCountyEstimatesLast,
             file = file.path(working.dir, "tables/N_LastYearPerSex_county_SCR.csv"))
  #,fileEncoding = "latin1")
  
  ##-- Fix row names
  row.names(NCountyEstimatesLast) <- rownames_Table_tex_NOR
  
  ##-- Export .tex 
  print(xtable( NCountyEstimatesLast,
                type = "latex",
                align = paste(c("l",rep("c",ncol(NCountyEstimatesLastRegions))), collapse = "")),
        sanitize.text.function = function(x){x},
        # scalebox = .8,
        floating = FALSE,
        add.to.row = list(list(seq(1,nrow(NCountyEstimatesLastRegions), by = 2)),
                          "\\rowcolor[gray]{.95} "),
        file = file.path(working.dir, "tables/N_LastYearPerSex_county_SCR.tex"))
  
  
  
  ## ------   5.2. DATA SUMMARY ------
  
  ##-- SOME TALLIES TO CHECK THINGS
  ##-- NGS
  NGS <- data.alive$data.sp[data.alive$data.sp$Year == years, ]
  dead <- data.dead[data.dead$Year == years, ]
  
  ##-- FOR REPORT SUMMARY
  dataSummary <- cbind.data.frame(
    "female" = c(length(NGS$Id[NGS$Sex == "female"]),
                 length(unique(dead$Id[dead$Sex == "female"])),
                 length(unique(c(NGS$Id[NGS$Sex == "female"],
                                 dead$Id[dead$Sex == "female"])))),
    "male" = c(length(NGS$Id[NGS$Sex == "male"]),
               length(unique(dead$Id[dead$Sex == "male"])),
               length(unique(c(NGS$Id[NGS$Sex == "male"],
                               dead$Id[dead$Sex == "male"])))),
    "Total" = c(length(NGS$Id),
                length(dead$Id),
                length(unique(c(NGS$Id,dead$Id)))))
  row.names(dataSummary) <- c("N_NGS", "N_DR", "N_IDs")
  
  ##-- print .csv
  write.csv(dataSummary, file = file.path(working.dir, "tables/dataSummary_SCR.csv"))
  
  
  
  ## ------     5.2.1. NGS SAMPLES PER COUNTRY ------
  
  NGSCountrySEX <- matrix(NA, ncol = 2, nrow = 3)
  row.names(NGSCountrySEX) <- c("Norway","Sweden","Total")
  colnames(NGSCountrySEX) <- c("female","male")
  for(s in 1:2){
    temp <- NGS[NGS$Sex == colnames(NGSCountrySEX)[s], ]
    
    NGSCountrySEX["Norway",s] <- nrow(temp[temp$Country_sample %in% "(N)", ])
    NGSCountrySEX["Sweden",s] <- nrow(temp[temp$Country_sample %in% "(S)", ])
    NGSCountrySEX["Total",s] <- nrow(temp[temp$Country_sample %in% c("(S)","(N)"), ])
  }#s
 
  ##-- print .csv
  write.csv( NGSCountrySEX, file = file.path(working.dir, "tables/NGS_SEX_SCR.csv"))
  
  # ##-- print .tex
  # addtorow <- list()
  # addtorow$pos <- list(c(0),0)
  # addtorow$command <- c(paste0(paste0('& \\multicolumn{2}{c}{', sort(unique(colnames(NGS_SEX))),
  #                                     '}', collapse = ''), '\\\\'), rep("\\rowcolor[gray]{.95}",1))
  # colnames(NGS_SEX) <- rep("", ncol(NGS_SEX))
  # print(xtable::xtable( NGS_SEX,
  #                       type = "latex",
  #                       align = paste(c("l",rep("c", ncol(NGS_SEX))), collapse = "")),
  #       floating = FALSE, include.colnames = FALSE,
  #       add.to.row = addtorow,
  #       file = file.path(working.dir, "tables/NGS_SEX_SCR.tex"))
  
  
  
  ## ------     5.2.2. NUMBER OF IDs PER COUNTRY ------
  
  IDCountrySEX <- matrix(NA, ncol = 3, nrow = 3)
  row.names(IDCountrySEX) <- c("Norway","Sweden","Total")
  colnames(IDCountrySEX) <- c("female","male","Total")
  for(s in 1:2){
    temp <- NGS[NGS$Sex == colnames(IDCountrySEX)[s], ]
    
    IDCountrySEX["Norway",s] <- length(unique(temp$Id[temp$Country_sample %in% "(N)"]))
    IDCountrySEX["Sweden",s] <- length(unique(temp$Id[temp$Country_sample %in% "(S)"]))
    IDCountrySEX["Total",s] <- length(unique(temp$Id[temp$Country_sample %in% c("(S)","(N)")]))
  }#s
  ##-- Total
  IDCountrySEX[ ,"Total"] <- IDCountrySEX[ ,"female"] + IDCountrySEX[ ,"male"] 
  
  ##-- print .csv
  write.csv( IDCountrySEX, file = file.path(working.dir, "tables/ID_SEX_SCR.csv"))
  

  
  ## ------     5.2.3. NGS SAMPLES PER OBSERVATION PROCESS ------
  
  NGSStructured <- NGS[NGS$structured, ]
  NGSOther <- NGS[!NGS$structured, ]
  
  NGSCountrySEXoBS <- matrix(NA, ncol = 3, nrow = 6)
  row.names(NGSCountrySEXoBS) <- rep(c("Norway","Sweden","Total"), each = 2)
  colnames(NGSCountrySEXoBS) <- c("","F","M")
  NGSCountrySEXoBS[ ,1] <- rep(c("Structured","Unstructured"),3)
  sex <- c("female","male")
  for(s in 1:2){
    ##-- Structured
    tempStruc <- NGSStructured[NGSStructured$Sex == sex[s], ]
    NGSCountrySEXoBS[which(row.names(NGSCountrySEXoBS) %in% "Norway")[1],s+1] <- nrow(tempStruc[tempStruc$Country_sample %in% "(N)", ])
    NGSCountrySEXoBS[which(row.names(NGSCountrySEXoBS) %in% "Sweden")[1],s+1] <- nrow(tempStruc[tempStruc$Country_sample %in% "(S)", ])
    NGSCountrySEXoBS[which(row.names(NGSCountrySEXoBS) %in% "Total")[1],s+1] <- nrow(tempStruc[tempStruc$Country_sample %in% c("(S)","(N)"), ])
    
    ##-- Other
    tempOther <- NGSOther[NGSOther$Sex == sex[s], ]
    NGSCountrySEXoBS[which(row.names(NGSCountrySEXoBS) %in% "Norway")[2],s+1] <- nrow(tempOther[tempOther$Country_sample %in% "(N)", ])
    NGSCountrySEXoBS[which(row.names(NGSCountrySEXoBS) %in% "Sweden")[2],s+1] <- nrow(tempOther[tempOther$Country_sample %in% "(S)", ])
    NGSCountrySEXoBS[which(row.names(NGSCountrySEXoBS) %in% "Total")[2],s+1] <- nrow(tempOther[tempOther$Country_sample %in% c("(S)","(N)"), ])
  }#s
  
  ##-- print .csv
  write.csv( NGSCountrySEXoBS, file = file.path(working.dir, "tables/NGS_SEX_OBS_SCR.csv"))
  
  
  
  ## ------     5.2.4. PROPORTION OF INDIVIDUALS DETECTED OVERALL ------
  
  propDetected <- matrix(NA, ncol = 3, nrow = 3)
  row.names(propDetected) <- c("Norway","Sweden","Total")
  colnames(propDetected) <- c("female","male","Total")
  
  ##-- Sweden
  propDetected["Sweden","female"] <- getCleanEstimates(
    IDCountrySEX["Sweden","female"]/ACdensityF$PosteriorRegions["Sweden", ])
  propDetected["Sweden","male"] <- getCleanEstimates(
    IDCountrySEX["Sweden","male"]/ACdensityM$PosteriorRegions["Sweden", ])
  propDetected["Sweden","Total"] <- getCleanEstimates(
    IDCountrySEX["Sweden","Total"]/ACdensity$PosteriorRegions["Sweden", ])
  
  ##-- Norway
  propDetected["Norway","female"] <- getCleanEstimates(
    IDCountrySEX["Norway","female"]/ACdensityF$PosteriorRegions["Norway", ])
  propDetected["Norway","male"] <- getCleanEstimates(
    IDCountrySEX["Norway","male"]/ACdensityM$PosteriorRegions["Norway", ])
  propDetected["Norway","Total"] <- getCleanEstimates(
    IDCountrySEX["Norway","Total"]/ACdensity$PosteriorRegions["Norway", ])
  
  ##-- Total
  propDetected["Total","female"] <- getCleanEstimates(
    IDCountrySEX["Total","female"]/colSums(ACdensityF$PosteriorAllRegions))
  propDetected["Total","male"] <- getCleanEstimates(
    IDCountrySEX["Total","male"]/colSums(ACdensityM$PosteriorAllRegions))
  propDetected["Total","Total"] <- getCleanEstimates(
    IDCountrySEX["Total","Total"]/colSums(ACdensity$PosteriorAllRegions))
  
  ##-- Remove unnecessary objects from memory
  rm(list = c( "n.detected_F", "n.detected_M"))
  gc(verbose = FALSE)    
  
  ##-- print .csv
  write.csv(propDetected,
            file = file.path(working.dir, "tables/PropDetectedIds_SCR.csv"))
  
  ##-- print .tex
  print(xtable( propDetected,
                type = "latex", 
                align = paste(c("l",rep("c",ncol(propDetected))), collapse = "")),
        floating = FALSE, sanitize.text.function=function(x){x},
        add.to.row = list(list(seq(1, nrow(propDetected), by = 2)),"\\rowcolor[gray]{.96} "),
        file = file.path(working.dir, "tables/PropDetectedIds_SCR.tex"))
  
  
  
  ## ------     5.2.5. PROPORTION OF THE POPULATION DETECTED ------
  
  ##-- Extract number of individuals detected
  isDetected <- c(nimDataM$detNums + nimDataM$detNumsOth,
                  nimDataF$detNums + nimDataF$detNumsOth) > 0
  
  ##-- Identify individual sex
  isFemale <- resultsSXYZ_MF$sims.list$sex == "F"
  isMale <- resultsSXYZ_MF$sims.list$sex == "M"
  
  ##-- Identify individual status
  isAlive <- resultsSXYZ_MF$sims.list$z == 1
  
  ##-- Calculate % of the wolverine population detected 
  prop <- matrix(NA, ncol = 3, nrow = 3)
  row.names(prop) <- c("Norway","Sweden","Total")
  colnames(prop) <- c("female","male","Total")
  
  prop_F <- prop_M <- prop_tot <- rep(NA,n.mcmc)
  prop_F_SWE <- prop_M_SWE <- prop_tot_SWE <- rep(NA,n.mcmc)
  prop_F_NOR <- prop_M_NOR <- prop_tot_NOR <- rep(NA,n.mcmc)
  
  for(iter in 1:n.mcmc){
    
    country <- countryRaster[raster::cellFromXY(countryRaster, resultsSXYZ_MF$sims.list$sxy[iter, ,1:2])]
    isNor <- country %in% c(2)
    isSwe <- country %in% c(4)
    
    ##-- % Detected female Norway
    N_F_NOR <- sum(isAlive[iter, ] & isNor & isFemale)
    N_det_F_NOR <- sum(isDetected & isAlive[iter, ] & isNor & isFemale)
    prop_F_NOR[iter] <- N_det_F_NOR / N_F_NOR 
    ##-- % Detected female Sweden
    N_F_SWE <- sum(isAlive[iter, ] & isSwe & isFemale)
    N_det_F_SWE  <- sum(isDetected & isAlive[iter, ] & isSwe & isFemale)
    prop_F_SWE[iter] <- N_det_F_SWE  / N_F_SWE 
    ##-- % Detected female Total
    prop_F[iter] <- (N_det_F_NOR + N_det_F_SWE) / (N_F_NOR + N_F_SWE)
    
    ##-- % Detected male Norway
    N_M_NOR <- sum(isAlive[iter, ] & isNor & isMale)
    N_det_M_NOR <- sum(isDetected & isAlive[iter, ] & isNor & isMale)
    prop_M_NOR[iter] <- N_det_M_NOR / N_M_NOR 
    ##-- % Detected female Sweden
    N_M_SWE <- sum(isAlive[iter, ] & isSwe & isMale)
    N_det_M_SWE  <- sum(isDetected & isAlive[iter, ] & isSwe & isMale)
    prop_M_SWE[iter] <- N_det_M_SWE  / N_M_SWE 
    ##-- % Detected female Total
    prop_M[iter] <- (N_det_M_NOR + N_det_M_SWE) / (N_M_NOR + N_M_SWE)
    
    ##-- Detected total
    prop_tot_NOR[iter] <- (N_det_F_NOR + N_det_M_NOR) / (N_F_NOR + N_M_NOR) 
    prop_tot_SWE[iter] <- (N_det_F_SWE + N_det_M_SWE) / (N_F_SWE + N_M_SWE) 
    prop_tot[iter] <- (N_det_F_NOR + N_det_M_NOR +
                         N_det_F_SWE + N_det_M_SWE) / (N_F_NOR + N_M_NOR + 
                                                         N_F_SWE + N_M_SWE) 
  }#iter
  
  prop["Norway","female"] <- getCleanEstimates(prop_F_NOR)
  prop["Sweden","female"] <- getCleanEstimates(prop_F_SWE)
  prop["Total","female"] <- getCleanEstimates(prop_F)
  
  prop["Norway","male"] <- getCleanEstimates(prop_M_NOR)
  prop["Sweden","male"] <- getCleanEstimates(prop_M_SWE)
  prop["Total","male"] <- getCleanEstimates(prop_M) 
  
  prop["Norway","Total"] <- getCleanEstimates(prop_tot_NOR)
  prop["Sweden","Total"] <- getCleanEstimates(prop_tot_SWE)
  prop["Total","Total"] <- getCleanEstimates(prop_tot)
  
  ##-- Remove unnecessary objects from memory
  rm(list = c( "N_det_F_NOR", "N_det_M_NOR", "N_det_F_SWE", "N_det_M_SWE",
               "N_F_NOR", "N_M_NOR", "N_F_SWE", "N_M_SWE",
               "prop_F", "prop_M", "prop_tot", 
               "prop_F_SWE", "prop_M_SWE", "prop_tot_SWE" , 
               "prop_F_NOR", "prop_M_NOR", "prop_tot_NOR"))
  gc(verbose = FALSE)  
  
  
  ##-- print .csv
  write.csv(prop,
            file = file.path(working.dir, "tables/PropDetected_SCR.csv"))
  
    
    
  ## ------ 6. OUTPUT -----
    
  out$YEARS <- years
  out$SEASONS <- seasons
    
  return(out)
}