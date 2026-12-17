#' Density objects preparation
#'
#' R utility function to prepare input objects for the \code{getDensity} function.
#'
#' The \code{getDensityInput} function is used in advance of density extraction with function \code{getDensity}.
#'
#' @param regions Raster of the region(s) for which density will be calculated, 
#' at the desired resolution.
#' @param habitat Raster of the habitat (as used in the SCR model). 
#' @param s Array of MCMC samples for individual activity center x- and y-coordinates 
#' (NB: make sure these are in the same projection than the \code{habitat} and \code{regions}
#'  objects).
#' @param plot.check A visualization option (if TRUE); 
#' displays the raster of the different regions that will be used to extract density,
#' as well as potential mismatches between the \code{habitat} and \code{regions} rasters.
#'
#' @return This function returns a list of objects:
#' \itemize{
#' \item regions.r : raster of the regions for which density will be calculated, with the desired resolution.
#' \item habitat.id: matrix of habitat grid cell IDs (NA for non-habitat; 0 for habitat not in the \code{regions} considered). 
#' \item regions.rgmx: matrix of dimensions number of regions * number of habitat cells containing
#'  binary indicators denoting to which region each habitat cell belongs.
#' \item sx: matrix of rescaled MCMC samples of x-coordinates of individual activity centers for use in the Rcpp \code{getDensity} function.  
#' \item sy: matrix of rescaled MCMC samples of y-coordinates of individual activity centers for use in the Rcpp \code{getDensity} function.
#' }
#'
#' @author Pierre Dupont
#'
#' @importFrom graphics plot points 
#' @importFrom grDevices adjustcolor
#' @importFrom stats na.omit
#' @importFrom raster disaggregate aggregate crop factorValues
#' @importFrom nimbleSCR scaleCoordsToHabitatGrid
#'
#' @rdname getDensityInput
#' @export
getDensityInput <- function( 
    regions, 
    habitat,
    s = NULL,
    sigma = NULL,
    plot.check = FALSE
){
  
  ##-- 0. Check the list of extraction rasters
  
  if(!inherits(regions,"list")){ regions <- list(regions) }
  if(length(regions) > 1){
    checkRegions <- all(unlist(lapply(2:length(regions),
                                  function(r){
                                    compareRaster( regions[[1]], regions[[r]],
                                                   extent = TRUE,
                                                   rowcol = TRUE,
                                                   crs = TRUE,
                                                   stopiffalse = FALSE)
                                  })))
    if(!checkRegions){
      stop("All rasters in the 'regions' list must have matching extent and resolution")
    }
  }
  resolution <- raster::res(regions[[1]])
  
  
  
  ##-- 1. Change the resolution of the habitat raster to the desired output resolution.
  
  if(sum(res(habitat) > resolution)){
    habitat <- raster::disaggregate(habitat, fact = res(habitat)/resolution)
  } else {
    habitat <- raster::aggregate(habitat, fact = res(habitat)/resolution)
  }
  
  
  
  ##-- 2. Crop the habitat raster to the extent of the region of interest
  
  habitat <- raster::crop(habitat, extent(regions[[1]]))
  
  
  ##-- 3. Check if all the cells in the 'regions' raster are 
  ##-- considered as suitable habitat in the 'habitat' raster
  
  habitat[habitat[] == 0] <- NA
  if(any(!is.na(regions[[1]][]) & is.na(habitat[]))){
    warning("Some cells from the 'regions' raster are not considered as suitable habitat")
  }
  
  if(plot.check){
    for(r in 1:length(regions)){
      probCells <- habitat
      probCells[] <- NA
      probCells[!is.na(regions[[r]][]) & is.na(habitat[])] <- 1
      plot(habitat, col = "gray60", legend = F) 
      plot(regions[[r]], add = T, legend = F)
      plot(probCells, add = T, col = adjustcolor("red", alpha.f = 0.7), legend = F)
    }#r
  }
  
  
  
  ##-- 4. Create matrix of binary indicators per region
  
  regions.rgmx <- newRaster <- list()
  for(r in 1:length(regions)){
    
    ##-- 4.1. Combine 'habitat' and 'regions' rasters   
    ##-- in the current version, all regions cells not in the habitat are discarded.
    ##-- this means no density will be calculated for these cells later on.
    regions[[r]][is.na(regions[[r]][])] <- 0
    newRaster[[r]] <- habitat + regions[[r]] - 1
    
    ##-- 4.2. Create a matrix of regions binary indicators
    ## (rows == number of distinct regions ; columns == habitat raster cells)
    regionsNames <- sort(unique(stats::na.omit(newRaster[[r]][])))
    regionsNames <- regionsNames[regionsNames > 0]
    regions.rgmx[[r]] <- do.call(rbind, lapply(regionsNames, function(x)newRaster[[r]][] %in% x))
    regions.rgmx[[r]][is.na(regions.rgmx[[r]])] <- 0
    if(is.factor(regions[[r]])){
      row.names(regions.rgmx[[r]]) <- raster::factorValues(regions[[r]], regionsNames)[ ,1]
    } else {
      row.names(regions.rgmx[[r]]) <- regionsNames
    }
    
    ##-- Identify which cells are habitat
    isHabitat <- which(!is.na(newRaster[[r]][]))
    
    ##-- Keep only habitat cells  
    regions.rgmx[[r]] <- regions.rgmx[[r]][ ,isHabitat]
    
    ##-- Force region.rgmx to be a matrix. 
    if(is.null(dim(regions.rgmx[[r]]))){
      regions.rgmx[[r]] <- matrix(regions.rgmx[[r]], nrow = 1)
      rownames(regions.rgmx[[r]]) <- regionsNames
    }
  }#r
  
  ##-- Combine multiple matrices into one
  regions.rgmx <- do.call(rbind, regions.rgmx)
  
  ##-- Combine rasters in a stack if necessary
  if(length(newRaster) == 1){
    newRaster <- newRaster[[1]]
  } else {
    newRaster <- raster::stack(newRaster)
  }
   
  
  
  ##-- 5. Create a matrix of habitat cell IDs
  
  cellIDs <- rep(NA, ncell(habitat))
  cellIDs[isHabitat] <- 1:length(isHabitat)
  habitat.id <- matrix( data = cellIDs,
                        nrow = dim(regions[[1]])[1],
                        ncol = dim(regions[[1]])[2],
                        byrow = TRUE)
  
  
  
  ##-- 6. Rescale activity center x- and y- coordinates
  
  if(!is.null(s)){
    rescaled_s <- nimbleSCR::scaleCoordsToHabitatGrid( 
      coordsData = s,
      coordsHabitatGridCenter = coordinates(regions[[1]]),
      scaleToGrid = T)
    
    ##-- Split into x- and y-coordinate objects
    whereXY <- which(unlist(lapply(dimnames(rescaled_s$coordsDataScaled), function(x)any(x %in% c("x","y")))))
    split_s <- asplit(rescaled_s$coordsDataScaled, MARGIN = whereXY)
    
    ##-- output list
    output <- list( "regions.r" = newRaster,
                    "regions.rgmx" = regions.rgmx,
                    "habitat.id" = habitat.id,
                    "habitat.xy" = rescaled_s$coordsHabitatGridCenterScaled[isHabitat, ],
                    "sx" = split_s$x,
                    "sy" = split_s$y)
    
  } else {
    rescaled_hab <- nimbleSCR::scaleCoordsToHabitatGrid( 
      coordsData = coordinates(regions),
      coordsHabitatGridCenter = coordinates(regions),
      scaleToGrid = T)$coordsHabitatGridCenterScaled
    
    habitat.xy  <- rescaled_hab[isHabitat,]
    
    output <- list( "regions.r" = newRaster,
                    "regions.rgmx" = regions.rgmx,
                    "habitat.id" = habitat.id,
                    "habitat.xy" = habitat.xy)
  }
  
  
  
  ##-- 7. Rescale sigma to the raster resolution
  
  if(!is.null(sigma)){
    output <- append(output, list("sigma" = sigma/resolution))
  }
  
  
  ##-- 8. Output list
  
  return(output)
}
