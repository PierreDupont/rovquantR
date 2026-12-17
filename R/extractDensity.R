#' @title AC- and UD-based density extraction 
#'
#' @description
#' \code{extractDensity} is a wrapper function to facilitate the density extraction for arbitrary regions
#'
#' @param data A \code{sf} object containing the detection data
#' @param detectors A \code{list} of sf objects containing the detector locations
#' @param subDetectors Optional; a \code{list} of sf objects containing the subdetectors locations (for PAB models only)
#' @param radius a \code{numeric} value denoting the maximum radius to consider for detector assignment. 
#' Any detection further than \code{radius}m from any detector will not be assigned to any detector. Instead it will get a 'NA'.
#'
#' @return A \code{sf} object with the x and y locations of the
#'  different detections with associated detector's Id 
#'  
#' @importFrom RANN nn2 
#' @importFrom sf st_geometry 
#'
#' @rdname assignDetectors
#' @export
extractDensity <- function(
    niter = 100,
    alive.states = NULL,
    posterior.sxy, 
    posterior.z,
    posterior.sex,
    posterior.sigma,
    habitat.raster,
    extraction.regions,
    file = NULL
){
  
  ## ------   1. PREPARE DENSITY EXTRACTION ------
  
  ##-- Extract number of MCMC samples
  n.mcmc <- dim(posterior.sxy)[1]
  
  ##-- Select niter iterations randomly
  if(n.mcmc >= niter){
    iter <- round(seq(1, n.mcmc, length.out = niter))
  } else {
    message(paste0( "The number of MCMC samples available (", n.mcmc,
                    ") is less than niter = ", niter,
                    ".\nusing niter = ", n.mcmc, " instead."))
    iter <- 1:n.mcmc
  }
  
  ##-- Identify if multiple years (OPSCR) or just one (SCR)
  if(length(dim(posterior.z)) >= 3){
    n.years <- dim(posterior.z)[3]
    years <- dimnames(posterior.z)[[3]]
  } else { 
    n.years <- NULL 
  }
  
  ##-- Get the region objects to run the density function
  densityInput <- suppressWarnings(getDensityInput(
    regions = extraction.regions,
    habitat = habitat.raster,
    s = posterior.sxy,
    sigma = posterior.sigma,
    plot.check = F))
  
  inputRaster <- densityInput$regions.r
  
  ##-- Identify individuals by sex
  IDMales <- which(posterior.sex == "M")
  IDFemales <- which(posterior.sex == "F")
  
  
  
  ## ------   2. EXTRACT DENSITY ------
  
  if(!is.null(n.years)){
    
    ## ------     2.1. AC-density SCR -----
    
    ##-- MALE & FEMALES 
    ACdensity <- list()
    for(t in 1:n.years){
      ACdensity[[t]] <- GetDensity(
        sx = densityInput$sx[ , ,t],
        sy = densityInput$sy[ , ,t],
        z = posterior.z[ , ,t],
        IDmx = densityInput$habitat.id,
        aliveStates = alive.states,
        display_progress = TRUE,
        regionID = densityInput$regions.rgmx,
        returnPosteriorCells = FALSE)
    }#t
    names(ACdensity) <- years
    
    ##-- MALE
    ACdensityM <- list()
    for(t in 1:n.years){
      ACdensityM[[t]] <- GetDensity(
        sx = densityInput$sx[ ,IDMales,t],
        sy = densityInput$sy[ ,IDMales,t],
        z = posterior.z[ ,IDMales,t],
        IDmx = densityInput$habitat.id,
        aliveStates = alive.states,
        display_progress = TRUE,
        regionID = densityInput$regions.rgmx,
        returnPosteriorCells = FALSE)
    }#t
    names(ACdensityM) <- years
    
    ##-- FEMALE 
    ACdensityF <- list()
    for(t in 1:n.years){
      ACdensityF[[t]] <- GetDensity(
        sx = densityInput$sx[ ,IDFemales,t],
        sy = densityInput$sy[ ,IDFemales,t],
        z = posterior.z[ ,IDFemales,t],
        IDmx = densityInput$habitat.id,
        aliveStates = alive.states,
        display_progress = TRUE,
        regionID = densityInput$regions.rgmx,
        returnPosteriorCells = FALSE)
    }#t
    names(ACdensityF) <- years
    
    
    
    ## ------     2.2. UD-density SCR ------
    
    ##-- MALE & FEMALES
    UDdensity <- list()
    for(t in 1:n.years){
      UDdensity[[t]] <- GetSpaceUse(
        sx = densityInput$sx[iter, ,t],
        sy = densityInput$sy[iter, ,t],
        z = posterior.z[iter, ,t],
        sigma = densityInput$sigma[iter, ,t],
        habitatxy = densityInput$habitat.xy,
        aliveStates = alive.states,
        display_progress = TRUE,
        regionID = densityInput$regions.rgmx,
        returnPosteriorCells = FALSE)
    }#t
    names(UDdensity) <- years
    
    ##-- MALE
    UDdensityM <- list()
    for(t in 1:n.years){
      UDdensityM[[t]] <- GetSpaceUse(
        sx = densityInput$sx[iter,IDMales,t],
        sy = densityInput$sy[iter,IDMales,t],
        z = posterior.z[iter,IDMales,t],
        sigma = densityInput$sigma[iter,IDMales,t],
        habitatxy = densityInput$habitat.xy,
        aliveStates = alive.states,
        display_progress = TRUE,
        regionID = densityInput$regions.rgmx,
        returnPosteriorCells = FALSE)
    }#t
    names(UDdensityM) <- years
    
    ##-- FEMALE
    UDdensityF <- list()
    for(t in 1:n.years){
      UDdensityF[[t]] <- GetSpaceUse(
        sx = densityInput$sx[iter,IDFemales,t],
        sy = densityInput$sy[iter,IDFemales,t],
        z = posterior.z[iter,IDFemales,t],
        sigma = densityInput$sigma[iter,IDFemales,t],
        habitatxy = densityInput$habitat.xy,
        aliveStates = alive.states,
        display_progress = TRUE,
        regionID = densityInput$regions.rgmx,
        returnPosteriorCells = FALSE)
    }#t
    names(UDdensityF) <- years
    
  } else {
    
    ## ------     2.3. AC-density SCR -----
    
    ##-- MALE & FEMALES 
    ACdensity <- GetDensity(
      sx = densityInput$sx[iter, ],
      sy = densityInput$sy[iter, ],
      z = posterior.z[iter, ],
      IDmx = densityInput$habitat.id,
      aliveStates = alive.states,
      display_progress = TRUE,
      regionID = densityInput$regions.rgmx,
      returnPosteriorCells = FALSE)
    
    ##-- MALE
    ACdensityM <- GetDensity(
      sx = densityInput$sx[iter,IDMales],
      sy = densityInput$sy[iter,IDMales],
      z = posterior.z[iter,IDMales],
      IDmx = densityInput$habitat.id,
      aliveStates = alive.states,
      display_progress = TRUE,
      regionID = densityInput$regions.rgmx,
      returnPosteriorCells = FALSE)
    
    ##-- FEMALE 
    ACdensityF <- GetDensity(
      sx = densityInput$sx[iter,IDFemales],
      sy = densityInput$sy[iter,IDFemales],
      z = posterior.z[iter,IDFemales],
      IDmx = densityInput$habitat.id,
      aliveStates = alive.states,
      display_progress = TRUE,
      regionID = densityInput$regions.rgmx,
      returnPosteriorCells = FALSE)
    
    
    
    ## ------     2.4. UD-density SCR ------
    
    ##-- MALE & FEMALES
    UDdensity <- GetSpaceUse(
      sx = densityInput$sx[iter, ],
      sy = densityInput$sy[iter, ],
      z = posterior.z[iter, ],
      sigma = densityInput$sigma[iter, ],
      habitatxy = densityInput$habitat.xy,
      aliveStates = alive.states,
      display_progress = TRUE,
      regionID = densityInput$regions.rgmx,
      returnPosteriorCells = FALSE)
    
    ##-- MALE
    UDdensityM <- GetSpaceUse(
      sx = densityInput$sx[iter,IDMales],
      sy = densityInput$sy[iter,IDMales],
      z = posterior.z[iter,IDMales],
      sigma = densityInput$sigma[iter,IDMales],
      habitatxy = densityInput$habitat.xy,
      aliveStates = alive.states,
      display_progress = TRUE,
      regionID = densityInput$regions.rgmx,
      returnPosteriorCells = FALSE)
    
    ##-- FEMALE
    UDdensityF <- GetSpaceUse(
      sx = densityInput$sx[iter,IDFemales],
      sy = densityInput$sy[iter,IDFemales],
      z = posterior.z[iter,IDFemales],
      sigma = densityInput$sigma[iter,IDFemales],
      habitatxy = densityInput$habitat.xy,
      aliveStates = alive.states,
      display_progress = TRUE,
      regionID = densityInput$regions.rgmx,
      returnPosteriorCells = FALSE)
  }
  
  
  
  ## ------   3. SAVE DENSITY OBJECTS ------

  if(!is.null(file)){
    save( inputRaster,
          ACdensity,
          ACdensityF,
          ACdensityM,
          UDdensity,
          UDdensityF,
          UDdensityM,
          file = file)
  }
  
  
  
  ## ------   4. RETURN OUTPUT ------
  
  return(list( inputRaster,
               ACdensity,
               ACdensityF,
               ACdensityM,
               UDdensity,
               UDdensityF,
               UDdensityM))
}