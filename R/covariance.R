# covariance.R
# Covariance functions for riemannianStats


#' Calculate a Riemannian Covariance Matrix
#'
#' Calculates a covariance matrix using Riemannian-centered differences with
#' respect to the Riemannian mean observation.
#'
#' @param data A numeric data frame or matrix.
#' @param rho A square numeric Rho matrix.
#' @param umap.distance.matrix A square numeric UMAP-based distance matrix.
#' @param unbiased Logical. If `TRUE`, divides by `n - 1`; otherwise divides by
#'   `n`. Defaults to `FALSE`.
#'
#' @return A numeric Riemannian covariance matrix.
#'
#' @examples
#' data <- iris[1:10, 1:4]
#' similarities <- diag(nrow(data))
#' rho <- riem.rho(similarities)
#' diffs <- riem.diff(data, rho)
#' dist.matrix <- riem.dist(diffs)
#' riem.cov(data, rho, dist.matrix)
#'
#' @export
riem.cov <- function(
    data,
    rho,
    umap.distance.matrix,
    unbiased = FALSE
) {
  data <- validate.numeric.data(data)
  
  centered.data <- riem.center.data(
    data = data,
    rho = rho,
    umap.distance.matrix = umap.distance.matrix
  )
  
  denominator <- if (isTRUE(unbiased)) {
    nrow(centered.data) - 1
  } else {
    nrow(centered.data)
  }
  
  if (denominator <= 0) {
    stop("The covariance denominator must be positive.", call. = FALSE)
  }
  
  cov.matrix <- crossprod(centered.data) / denominator
  
  if (!is.null(colnames(data))) {
    rownames(cov.matrix) <- colnames(data)
    colnames(cov.matrix) <- colnames(data)
  }
  
  cov.matrix
}