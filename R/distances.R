# distances.R
# Riemannian distance utilities for riemannianStats


#' Calculate the Euclidean Norm
#'
#' Calculates the Euclidean norm of a vector or the Euclidean distance between
#' two vectors.
#'
#' @param x Numeric vector.
#' @param y Optional numeric vector. If supplied, the norm of `x - y` is
#'   computed.
#'
#' @return A single numeric value.
#'
#' @examples
#' riem.norm(c(3, 4))
#' riem.norm(c(1, 2), c(4, 6))
#'
#' @export
riem.norm <- function(x, y = NULL) {
  x <- as.numeric(x)
  
  if (is.null(y)) {
    return(sqrt(sum(x^2)))
  }
  
  y <- as.numeric(y)
  
  if (length(x) != length(y)) {
    stop("x and y must have the same length.", call. = FALSE)
  }
  
  sqrt(sum((x - y)^2))
}


#' Calculate the UMAP-Based Distance Matrix
#'
#' Calculates a pairwise distance matrix from a tensor of Riemannian vector
#' differences.
#'
#' @param riemannian.diff A three-dimensional array where entry `[i, j, ]`
#'   contains the weighted vector difference between observations `i` and `j`.
#'
#' @return A square numeric distance matrix.
#'
#' @examples
#' data <- iris[1:5, 1:4]
#' rho <- matrix(1, nrow = 5, ncol = 5)
#' diffs <- riem.diff(data, rho)
#' riem.dist(diffs)
#'
#' @export
riem.dist <- function(riemannian.diff) {
  if (is.null(riemannian.diff) || length(dim(riemannian.diff)) != 3) {
    stop("riemannian.diff must be a three-dimensional array.", call. = FALSE)
  }
  
  n.rows <- dim(riemannian.diff)[1]
  umap.distance.matrix <- matrix(0, nrow = n.rows, ncol = n.rows)
  
  for (i in seq_len(n.rows)) {
    for (j in seq_len(n.rows)) {
      umap.distance.matrix[i, j] <- riem.norm(riemannian.diff[i, j, ])
    }
  }
  
  rownames(umap.distance.matrix) <- dimnames(riemannian.diff)[[1]]
  colnames(umap.distance.matrix) <- dimnames(riemannian.diff)[[2]]
  
  umap.distance.matrix
}