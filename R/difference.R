# difference.R
# Riemannian vector differences for riemannianStats


#' Calculate Riemannian Vector Differences
#'
#' Calculates weighted pairwise vector differences between all rows of a numeric
#' dataset using the Rho matrix.
#'
#' @param data A numeric data frame or matrix where rows are observations and
#'   columns are variables.
#' @param rho A square numeric matrix with the same number of rows as `data`.
#'
#' @return A three-dimensional numeric array. Entry `[i, j, ]` contains
#'   `rho[i, j] * (data[i, ] - data[j, ])`.
#'
#' @examples
#' data <- iris[1:5, 1:4]
#' rho <- matrix(1, nrow = 5, ncol = 5)
#' diffs <- riem.diff(data, rho)
#' dim(diffs)
#'
#' @export
riem.diff <- function(data, rho) {
  data <- validate.numeric.data(data)
  data.matrix <- as.matrix(data)
  rho <- as.matrix(rho)
  
  if (!is.numeric(rho)) {
    stop("rho must be numeric.", call. = FALSE)
  }
  
  n.rows <- nrow(data.matrix)
  n.features <- ncol(data.matrix)
  
  if (nrow(rho) != n.rows || ncol(rho) != n.rows) {
    stop(
      "rho must be a square matrix with the same number of rows as data.",
      call. = FALSE
    )
  }
  
  riemannian.diff <- array(0, dim = c(n.rows, n.rows, n.features))
  
  for (i in seq_len(n.rows)) {
    for (j in seq_len(n.rows)) {
      riemannian.diff[i, j, ] <- rho[i, j] *
        (data.matrix[i, ] - data.matrix[j, ])
    }
  }
  
  dimnames(riemannian.diff) <- list(
    rownames(data.matrix),
    rownames(data.matrix),
    colnames(data.matrix)
  )
  
  riemannian.diff
}


#' Find the Riemannian Mean Observation Index
#'
#' Returns the index of the observation with the smallest total distance to all
#' other observations.
#'
#' @param umap.distance.matrix A square numeric distance matrix.
#'
#' @return An integer index. In R, indexing starts at 1.
#'
#' @examples
#' d <- as.matrix(dist(iris[1:5, 1:4]))
#' riem.mean.index(d)
#'
#' @export
riem.mean.index <- function(umap.distance.matrix) {
  umap.distance.matrix <- validate.square.matrix(
    umap.distance.matrix,
    name = "umap.distance.matrix"
  )
  
  which.min(rowSums(umap.distance.matrix))
}

#' Center Data Around the Riemannian Mean Observation
#'
#' Centers a dataset with respect to the Riemannian mean observation, defined as
#' the row with the smallest total UMAP-based distance to all other rows.
#'
#' @param data A numeric data frame or matrix.
#' @param rho A square numeric Rho matrix.
#' @param umap.distance.matrix A square numeric UMAP-based distance matrix.
#'
#' @return A numeric matrix of Riemannian-centered data.
#'
#' @examples
#' data <- iris[1:5, 1:4]
#' rho <- matrix(1, nrow = 5, ncol = 5)
#' dist.matrix <- as.matrix(dist(data))
#' centered <- riem.center.data(data, rho, dist.matrix)
#' head(centered)
#'
#' @export
riem.center.data <- function(data, rho, umap.distance.matrix) {
  data <- validate.numeric.data(data)
  data.matrix <- as.matrix(data)
  rho <- as.matrix(rho)
  umap.distance.matrix <- as.matrix(umap.distance.matrix)
  
  if (nrow(rho) != nrow(data.matrix) || ncol(rho) != nrow(data.matrix)) {
    stop("rho dimensions must match the number of rows in data.", call. = FALSE)
  }
  
  if (nrow(umap.distance.matrix) != nrow(data.matrix) ||
      ncol(umap.distance.matrix) != nrow(data.matrix)) {
    stop(
      "umap.distance.matrix dimensions must match the number of rows in data.",
      call. = FALSE
    )
  }
  
  mean.index <- riem.mean.index(umap.distance.matrix)
  
  centered.data <- matrix(
    0,
    nrow = nrow(data.matrix),
    ncol = ncol(data.matrix)
  )
  
  for (i in seq_len(nrow(data.matrix))) {
    centered.data[i, ] <- rho[i, mean.index] *
      (data.matrix[i, ] - data.matrix[mean.index, ])
  }
  
  rownames(centered.data) <- rownames(data.matrix)
  colnames(centered.data) <- colnames(data.matrix)
  
  centered.data
}