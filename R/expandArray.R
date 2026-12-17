#' Arrays manipulation
#' 
#' Subset or resizes an array \code{x} 
#' 
#' @name expandArray
#' 
#' @param x a \code{vector} or \code{array} to expand.
#' @param y an \code{array} to use as size reference.
#' @param dims a \code{vector} of length = \code{length(dim(x))} indicating the dimensions of \code{y} matching the dimensions of \code{x}.
#' @param index a \code{vector} indicating the index of the array to be kept along the dimension \code{along}.
#' @param along an \code{integer} indicating the dimension of \code{x} to subset.
#' @param drop (optional) a \code{logical} indicating whether or not to drop redundant dimensions.
#' 
#' @return An array with new dimensions.
#
#' @author Pierre Dupont
#' 
#' @examples
#' ##-- Example 1
#' x <- rnorm(10)
#' y <- matrix(rnorm(30), nrow = 10)
#' expandArray(x, y, dims = 1)
#' 
#' ##-- Example 2
#' x <- rnorm(10)
#' y <- array(rnorm(60), c(10,3,2))
#' expandArray(x, y, dims = 1)
#' 
#' ##-- Example 3
#' x <- matrix(rnorm(20), nrow = 10)
#' y <- array(rnorm(60), c(10,3,2))
#' expandArray(x, y, dims = c(1,3))
#'
NULL

#' @rdname expandArray
#' @export
expandArray <- function(x, y, dims = 1) {
  
  ##-- Get dimensions of x and y
  dy <- dim(y)
  
  ##-- Treat a vector as a 1-dimensional array
  if (is.null(dim(x))) { x <- array(x, dim = length(x)) }
  dx <- dim(x)
  
  ##-- Checks
  if (is.null(dy)) {  stop("`y` must be a matrix or array.") }
  if (length(dx) != length(dims)) { stop("`dims` must have one entry per dimension of `x`.") }
  if (any(dims < 1 | dims > length(dy)) || anyDuplicated(dims)) { stop("`dims` must contain distinct, valid dimensions of `y`.") }
  if (!all(dx == dy[dims])) { stop("Dimensions of `x` must match the corresponding dimensions of `y`.") }
  
  ##-- Reorder x's dimensions to follow the order of y's dimensions
  ord <- order(dims)
  if(length(dx) > 1) {x <- aperm(x, ord)}
  
  ##-- Insert singleton dimensions for dimensions present in y but absent in x
  expanded_dim <- rep(1L, length(dy))
  expanded_dim[sort(dims)] <- dx[ord]
  dim(x) <- expanded_dim
  
  ##-- Repeat singleton dimensions to y's dimensions
  indices <- lapply(seq_along(dy), function(i) {
    if (i %in% dims) {
      seq_len(dy[i])
    } else {
      rep.int(1L, dy[i])
    }
  })
  
  ##-- Return new array
  out <- do.call(`[`, c(list(x), indices, list(drop = FALSE)))
  return(out)
}


NULL
#' @rdname expandArray
#' @export
subsetArray <- function( x, index, along = 1, drop = FALSE) {
  
  ##-- Get the dimensions of the array to subset
  arr_dims <- dim(x)
  
  ##-- If x is a vector (dim is NULL)
  if (is.null(arr_dims)) {
    if (along != 1) { stop("Cannot subset dimension ", along, " on a vector with no dimensions.")}
    return(x[index])
  }
  
  ##-- Handle N-dimensional arrays
  ndims <- length(arr_dims)
  
  ##-- Check that the requested dimension exists
  if (along < 1 || along > ndims) {
    stop("along (", along, ") out of bounds for array 'x' with ", ndims, " dimensions.")
  }
  
  ##-- Create a list of empty/missing arguments matching the dimensions of 'x'
  args <- rep(list(bquote()), ndims)
  
  ##-- Inject the target 'index' into the specific dimension position requested
  args[[along]] <- index
  
  ##-- Add the 'drop' parameter to control dimension reduction
  args$drop <- drop
  
  ##-- Return the subsetted array
  out <- do.call("[", c(list(x), args))
  return(out)
}
