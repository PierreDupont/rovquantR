plotAbundance <- function(
    estimates,
    estimates.2 = NULL,
    estimates.3 = NULL,
    species = "individuals",
    filename = "./figures/Abundance_TimeSeries.pdf",
    n.detected = NULL,
    col = c("black", "firebrick2", "deepskyblue2"),
    labels = NULL,
    print.legend = TRUE,
    y.max = NULL,
    increment = 100,
    x.labs = NULL,
    x.diff = 0.2,
    x.legend = 0.6,
    y.legend = 0.1,
    print = "pdf" 
    ){
  
  ##-- Checks
  if(!inherits(estimates,"list")) { estimates <- list(estimates) }
  if(is.null(names(estimates))) { names(estimates) <- 1:length(estimates) }
  if(is.null(x.labs)) { 
    x.labs <- names(estimates)
    n.years <- length(x.labs)
  } else {
    n.years <- length(x.labs)
    if(n.years != length(estimates)){
      warning("The length of 'estimates' does not match the length of 'x.labs'.")
    }
  }
  if(is.null(y.max)){
    if(is.null(n.detected)) {
      y.max <- increment * (trunc(max(c(unlist(estimates)))/increment)+1)
    } else {
      y.max <- increment * (trunc(max(c(unlist(estimates), n.detected))/increment)+1)
    }
  }
  if(!is.null(estimates.2)) { if(!inherits(estimates.2,"list")) { estimates.2 <- list(estimates.2) }}
  if(!is.null(estimates.3)) { if(!inherits(estimates.3,"list")) { estimates.3 <- list(estimates.3) }}
  if(length(col) < 3) { col <- rep(col, 3)}
  
  
  ##-- Chose output type
  if("pdf" %in% print) {
    grDevices::pdf( file = filename,
                    width = n.years+2, height = 8.5,
                    pointsize = 12, bg = "transparent") 
  } 
  if("png" %in% print) {
    grDevices::png( filename = filename,
                    width = n.years+2, height = 8.5,
                    units = "in", pointsize = 12,
                    res = 300, bg = NA)
  }
  
  ##-- Plot parameters
  graphics::par( mar = c(5,8,3,1),
                 las = 1,
                 cex.lab = 2,
                 cex.axis = 1.3,
                 mgp = c(6,2,0),
                 xaxs = "i",
                 yaxs = "i")
  
  ##-- Plot set-up
  plot(-1000,
       xlim = c(0.5, n.years + 0.5), ylim = c(0, y.max),
       xlab = "", ylab = paste0("Estimated number of ", species),
       xaxt = "n", axes = F, cex.lab = 1.6) 
  graphics::axis(1, at = c(1:n.years), labels = x.labs, cex.axis = 1.6)
  graphics::axis(2, at = seq(0,y.max,2*increment), labels = seq(0,y.max,2*increment), cex.axis = 1.6)
  graphics::abline(v = (0:n.years)+0.5, lty = 2)
  graphics::abline(h = seq(0, y.max, by = increment), lty = 2, col = "gray90")
  
  ##-- Plot abundance time series 
  for(t in 1:n.years){
    
    ##-- START WITH THE NUMBER OF INDIVIDUALS DETECTED (so that it is in the background)
    if(!is.null(n.detected)){
     y.Width <- y.max/300
      xx <- c(t-0.25,t+0.25,t+0.25,t-0.25)
      yy <- c(n.detected[t]-y.Width,n.detected[t]-y.Width,n.detected[t]+y.Width,n.detected[t]+y.Width)
      polygon(xx, yy, border = NA, col = "goldenrod1")
    }
    
    if(!is.null(estimates.2)){
      plotQuantiles( x = estimates.2[[t]],
                     at = t - x.diff,
                     width = 0.18,
                     col = col[2])
    }
    
    if(!is.null(estimates.3)){
      plotQuantiles( x = estimates.3[[t]],
                     at = t + x.diff,
                     width = 0.18,
                     col = col[3])
    }
    
    plotQuantiles( x = estimates[[t]],
                   at = t,
                   width = 0.4,
                   col = col[1])
  }#t
  box()
  
  
  ##-- Print legend
  if(print.legend){
  ##-- Legend
  par(xpd = TRUE)

  ##-- Get the size of the legend polygon
  if(!is.null(n.detected)){
    xx <- (x.legend + seq(0, 0.08*(length(labels)+1), length.out = length(labels)+1) ) * n.years
    yy <- rep(y.legend * y.max, length(labels)+1)
  } else {
    xx <- (x.legend + seq(0, 0.10*length(labels), length.out =  length(labels))) * n.years
    yy <- rep(y.legend * y.max, length(labels))
  }
  polygon(x = c( min(xx) - 0.2,
                 max(xx) + 1.2,
                 max(xx) + 1.2,
                 min(xx) - 0.2),
          y = c( y.legend * y.max - (y.max/30),
                 y.legend * y.max - (y.max/30),
                 y.legend * y.max + (y.max/30),
                 y.legend * y.max + (y.max/30)),
          col = adjustcolor("white", alpha.f = 0.9),
          border = "gray60")
  
  ##-- Plot points and labels
  points( x = xx[1:length(labels)],
          y = yy[1:length(labels)],
          pch = 15,
          cex = 3.5,
          col = adjustcolor(col,0.3))
  points( x = xx[1:length(labels)],
          y = yy[1:length(labels)], 
          pch = 15,
          cex = 1.5,
          col = adjustcolor(col,0.7))
    
  ##-- Add number of detected individuals if needed
  if(!is.null(n.detected)){
    polygon(x = c( xx[length(xx)] - 0.3,
                   xx[length(xx)] + 0.1,
                   xx[length(xx)] + 0.1,
                   xx[length(xx)] - 0.3),
            y = c( yy[length(xx)] - increment/10,
                   yy[length(xx)] - increment/10,
                   yy[length(xx)] + increment/10,
                   yy[length(xx)] + increment/10),
            col = "goldenrod1",
            border = F)
    
    labels <- c(labels, "Detected") 
  }
  
  ##-- Add text labels
  text(x = xx + 0.1, y = yy-1, labels = labels, cex = 1.2, pos = 4)
  }
  
 if(any(c("pdf","png") %in% print)){ dev.off() }
}
