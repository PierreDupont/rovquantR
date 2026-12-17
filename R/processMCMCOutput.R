#' @title RovQuant model MCMC output processing
#'
#' @description
#' \code{processMCMCOutput} calls a custom Rmarkdown template that combines 
#' and processes MCMC outputs from NIMBLE models and produces figures,
#' tables and rasters of interest (e.g. population density maps)
#' 
#' @param working.dir \code{Path} to the directory containing the \code{nimbleOutFiles} folder where MCMC outputs are stored. 
#' @param nburnin Number of initial, pre-thinning, MCMC bites to discard. Default value is 0.
#' @param thin Thinning interval for collecting MCMC samples, corresponding to monitors. Thinning occurs after the initial nburnin samples are discarded. Default value is 1.
#' @param thin2 Thinning interval for collecting MCMC samples, corresponding to the second, optional set of monitors2. Thinning occurs after the initial nburnin samples are discarded. Default value is 1.
#' @param habitat (optional) \code{Path} to the location of the final .html report. Default is to print in the 'reports' folder of the working directory.
#' @param overwrite \code{logical} Whether to silently overwrite (TRUE) or ask before overwriting potentially existing .html reports (FALSE).
#'
#' @return This function returns:
#' \enumerate{
#' \item Multiple \code{.RData} files with the processed MCMC outputs and density outputs.
#' \item A \code{.html} report summarizing the data cleaning process. 
#' \item Additional \code{.png} images and \code{.csv} files that can be reused somewhere else.
#' }
#'
#' @author Pierre Dupont
#' 
#' @importFrom grDevices pdf
#' @importFrom nimbleSCR scaleCoordsToHabitatGrid
#' @importFrom abind abind
#' 
#' @rdname processMCMCOutput
#' @export
processMCMCOutput <- function(
    working.dir,
    nburnin = 0,
    thin = 1,
    thin2 = 1,
    habitat.xy = NULL,
    resolution = NULL,
    IDs = NULL,
    years = NULL,
    file = NULL,
    traceplot = FALSE,
    fig.dir = NULL
){  
  
  if(traceplot && is.null(fig.dir)){fig.dir <- working.dir}
  
  ## ------   1. FEMALES -----
  
  ##-- Compile MCMC bites
  nimOutput_F <- collectMCMCbites( 
    path = file.path(working.dir, "female"),
    burnin = nburnin,
    thin = thin, 
    thin2 = thin2)
  
  ##-- Traceplots
  gc(verbose = FALSE)
  if(traceplot){
    grDevices::pdf(file.path(fig.dir, "traceplots_F.pdf"))
    plot(nimOutput_F$samples[ ,!is.na(nimOutput_F$samples[[1]][1, ])])
    grDevices::dev.off()
  }
  
  ##-- Process MCMC output
  gc(verbose = FALSE)
  female <- processCodaOutput( nimOutput_F$samples,
                               params.omit = c("sxy","z"))
  
  gc(verbose = FALSE)
  resultsSXYZ_F <- processCodaOutput(nimOutput_F$samples2)
  
  ##-- Remove unnecessary objects from memory
  rm(list = c("nimOutput_F"))
  gc(verbose = FALSE)
  
  ##-- Rescale sxy to the original coordinate system
  dimnames(resultsSXYZ_F$sims.list$sxy)[[3]] <- c("x","y")
  if(!is.null(habitat.xy)){
    resultsSXYZ_F$sims.list$sxy <- nimbleSCR::scaleCoordsToHabitatGrid(
      coordsData = resultsSXYZ_F$sims.list$sxy,
      coordsHabitatGridCenter = habitat.xy,
      scaleToGrid = FALSE)$coordsDataScaled
  }
  
  ##-- Rescale spatial parameters to the original coordinate system
  if(!is.null(resolution)){
    female$sims.list$sigma <- female$sims.list$sigma * resolution
    if(any(names(female$sims.list) == "tau")){
      female$sims.list$tau <- female$sims.list$tau * resolution
    }
    if(any(names(female$sims.list) == "dmean")){
      female$sims.list$dmean <- female$sims.list$dmean * resolution
    }
  }
  
  
  
  ## ------   2. MALES -----
  
  ##-- Compile MCMC bites
  gc(verbose = FALSE)
  nimOutput_M <- collectMCMCbites( 
    path = file.path(working.dir, "male"),
    burnin = nburnin,
    thin = thin, 
    thin2 = thin2)
  
  ##-- Traceplots
  gc(verbose = FALSE)
  if(traceplot){
    grDevices::pdf(file.path(fig.dir, "traceplots_M.pdf"))
    plot(nimOutput_M$samples[ ,!is.na(nimOutput_M$samples[[1]][1, ])])
    dev.off()
  }
  
  ##-- Process MCMC output
  gc(verbose = FALSE)
  male <- processCodaOutput( nimOutput_M$samples,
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
    coordsHabitatGridCenter = habitat.xy,
    scaleToGrid = FALSE)$coordsDataScaled
  
  ##-- Rescale sigma & tau to the original coordinate system
  male$sims.list$sigma <- male$sims.list$sigma * resolution
  if(any(names(male$sims.list) == "tau")){
    male$sims.list$tau <- male$sims.list$tau * resolution
  }
  if(any(names(male$sims.list) == "dmean")){
    male$sims.list$dmean <- male$sims.list$dmean * resolution
  }
  
  
  
  ## ------   3. COMBINE MALES & FEMALES -----
  
  ##-- Get dimnames
  ##-- Number of individuals
  n.individuals <- dim(resultsSXYZ_F$sims.list$z)[2] + dim(resultsSXYZ_M$sims.list$z)[2]
  if(is.null(IDs)) { IDs <- 1:n.individuals }
  
  ##-- Number of years
  if(length(dim(resultsSXYZ_F$sims.list$z)) >= 3) {
    n.years <- dim(resultsSXYZ_F$sims.list$z)[3] 
    if(is.null(years)){ years <- 1:n.years }
  }
  
  ##-- Number of iterations
  ##-- Get minimum number of iterations between model F and M
  minIter <- min(dim(resultsSXYZ_F$sims.list$sxy)[1],
                 dim(resultsSXYZ_M$sims.list$sxy)[1])
  
  ##-- Store in new objects
  sxyz <- resultsSXYZ_M
  
  ##-- sxy
  if(length(dim(sxyz$sims.list$sxy)) == 3){
    resultsSXYZ_M$sims.list$sxy <- resultsSXYZ_M$sims.list$sxy[1:minIter, , ]
    resultsSXYZ_F$sims.list$sxy <- resultsSXYZ_F$sims.list$sxy[1:minIter, , ]
    
    sxyz$sims.list$sxy <- abind::abind(
      resultsSXYZ_M$sims.list$sxy,
      resultsSXYZ_F$sims.list$sxy,
      along = 2)
    
    dimnames(sxyz$sims.list$sxy) <- list(
      "iterations" = 1:dim(sxyz$sims.list$sxy)[1],
      "individuals" = IDs,
      "coords" = c("x","y"))
  }
  if(length(dim(sxyz$sims.list$sxy)) == 4){
    resultsSXYZ_M$sims.list$sxy <- resultsSXYZ_M$sims.list$sxy[1:minIter, , , ]
    resultsSXYZ_F$sims.list$sxy <- resultsSXYZ_F$sims.list$sxy[1:minIter, , , ]
    
    sxyz$sims.list$sxy <- abind::abind(
      resultsSXYZ_M$sims.list$sxy,
      resultsSXYZ_F$sims.list$sxy,
      along = 2)
    
    dimnames(sxyz$sims.list$sxy) <- list(
      "iterations" = 1:dim(sxyz$sims.list$sxy)[1],
      "individuals" = IDs,
      "coords" = c("x","y"),
      "years" = years)
  }
  
  
  ##-- z
  if(length(dim(sxyz$sims.list$z)) == 2){
    resultsSXYZ_M$sims.list$z <- resultsSXYZ_M$sims.list$z[1:minIter, ]
    resultsSXYZ_F$sims.list$z <- resultsSXYZ_F$sims.list$z[1:minIter, ]
    
    sxyz$sims.list$z <- abind::abind(
      resultsSXYZ_M$sims.list$z,
      resultsSXYZ_F$sims.list$z,
      along = 2)
    
    dimnames(sxyz$sims.list$z) <- list(
      "iterations" = 1:dim(sxyz$sims.list$z)[1],
      "individuals" = IDs)
  }
  if(length(dim(sxyz$sims.list$z)) == 3){
    resultsSXYZ_M$sims.list$z <- resultsSXYZ_M$sims.list$z[1:minIter, , ]
    resultsSXYZ_F$sims.list$z <- resultsSXYZ_F$sims.list$z[1:minIter, , ]
    
    sxyz$sims.list$z <- abind::abind(
      resultsSXYZ_M$sims.list$z,
      resultsSXYZ_F$sims.list$z,
      along = 2)
    
    dimnames(sxyz$sims.list$z) <- list(
      "iterations" = 1:dim(sxyz$sims.list$z)[1],
      "individuals" = IDs,
      "years" = years)
  }
  
  
  ##-- sigma
  ##-- 4 possible options:
  ##-- 1. z[iter,i]   + sigma[iter]         ==> sigma[iter,i]  
  ##-- 2. z[iter,i,t] + sigma[iter]         ==> sigma[iter,i,t]  
  ##-- 3. z[iter,i,t] + sigma[iter,t]       ==> sigma[iter,i,t] 
  ##-- 4. z[iter,i,t] + sigma[iter,t,state] ==> sigma[iter,i,t]
  ##-- Match the MCMC iterations to the sxy and z iterations
  if(is.null(dim(female$sims.list$sigma))) {
    minIterSigma <- min( length(female$sims.list$sigma),
                         length(male$sims.list$sigma))
  } else {
    minIterSigma <- min( dim(female$sims.list$sigma)[1], 
                         dim(male$sims.list$sigma)[1])
  }
  iterSigma <- seq(1, minIterSigma, by = minIterSigma/minIter)
  
  ##-- Re-format sigma to match the number of iterations in z 
  sigma_MM <- subsetArray( x = male$sims.list$sigma,
                           index = iterSigma,
                           along = 1) 
  
  sigma_FF <- subsetArray( x = female$sims.list$sigma,
                           index = iterSigma,
                           along = 1)
  
  ##-- Re-format sigma to match the dimensions of z 
  if(length(dim(sigma_MM)) == 3){
    
    ## Females
    sigma_F <- array(NA, dim(resultsSXYZ_F$sims.list$z))
    for (ite in 1:dim(sigma_F)[1]) {
      for (i in 1:dim(sigma_F)[2]) {
        for (t in 1:dim(sigma_F)[3]) {
          if (resultsSXYZ_F$sims.list$z[ite,i,t] == 3) {
            sigma_F[ite,i,t] <- sigma_FF[ite,2,t]
          } else {
            sigma_F[ite,i,t] <- sigma_FF[ite,1,t]
          }
        }#t
      }#i
    }#ite
    
    ## Males
    sigma_M <- array(NA, dim(resultsSXYZ_M$sims.list$z))
    for (ite in 1:dim(sigma_M)[1]) {
      for (i in 1:dim(sigma_M)[2]) {
        for (t in 1:dim(sigma_M)[3]) {
          if (resultsSXYZ_M$sims.list$z[ite,i,t] == 3) {
            sigma_M[ite,i,t] <- sigma_MM[ite,2,t]
          } else {
            sigma_M[ite,i,t] <- sigma_MM[ite,1,t]
          }
        }#t
      }#i
    }#ite
    
  } else {
    if(length(dim(sigma_MM)) == 2){
      ## Females
      sigma_M <- expandArray( x = sigma_MM,
                              y = resultsSXYZ_M$sims.list$z,
                              dims = c(1,3))
      
      ## Males
      sigma_F <- expandArray( x = sigma_FF,
                              y = resultsSXYZ_F$sims.list$z,
                              c(1,3))
    } else { 
      ## Females
      sigma_M <- expandArray( x = sigma_MM,
                              y = resultsSXYZ_M$sims.list$z,
                              dims = 1)
      
      ## Males
      sigma_F <- expandArray( x = sigma_FF,
                              y = resultsSXYZ_F$sims.list$z,
                              dims = 1)
    }
  }
  
  ##-- Combine both sexes
  sxyz$sims.list$sigma <- abind::abind(sigma_M, sigma_F, along = 2) 
  dimnames(sxyz$sims.list$sigma) <- dimnames(sxyz$sims.list$z) 
  
  
  ##-- sex
  sxyz$sims.list$sex <- rep(c("M","F"),
                            c(dim(resultsSXYZ_M$sims.list$sxy)[2],
                              dim(resultsSXYZ_F$sims.list$sxy)[2]))
  
  
  
  ## ------   4. SAVE RESULTS & OUTPUT -----
  
  results <- list( "male" = male,
                   "female" = female,
                   "sxyz" = sxyz)
  
  if(!is.null(file)){ save( results, file = file) }
  
  return(results)
}
