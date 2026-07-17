# correlation.R
# Correlation functions for riemannianStats


#' Calculate the Riemannian Correlation Matrix
#'
#' Calculates the Riemannian correlation matrix from a numeric data frame or
#' matrix, a Rho matrix, and a UMAP-based distance matrix.
#'
#' @param data A numeric data frame or matrix where rows are observations and
#'   columns are variables.
#' @param rho A numeric Rho matrix.
#' @param umap.distance.matrix A numeric UMAP-based distance matrix.
#'
#' @return A numeric Riemannian correlation matrix.
#'
#' @examples
#' data <- iris[, 1:4]
#' similarities <- riem.similarities.umap(data, n.neighbors = 5)
#' rho <- riem.rho(similarities)
#' riemannian.diff <- riem.diff(data = data, rho = rho)
#' distance.matrix <- riem.dist(riemannian.diff)
#'
#' correlation.matrix <- riem.cor(
#'   data = data,
#'   rho = rho,
#'   umap.distance.matrix = distance.matrix
#' )
#'
#' @export
riem.cor <- function(
    data,
    rho,
    umap.distance.matrix
) {
  inputs <- .validate.riemannian.inputs(
    data = data,
    rho = rho,
    umap.distance.matrix = umap.distance.matrix
  )
  
  cov.matrix <- riem.cov(
    data = inputs$data,
    rho = inputs$rho,
    umap.distance.matrix = inputs$umap.distance.matrix
  )
  
  stats::cov2cor(cov.matrix)
}

#' Calculate Riemannian Correlations Between Variables and Components
#'
#' Calculates Riemannian correlations between the original variables and the
#' first two principal components.
#'
#' @param data A numeric data frame or matrix where rows are observations and
#'   columns are variables.
#' @param components A numeric matrix or data frame with at least two columns.
#' @param rho A numeric Rho matrix.
#' @param umap.distance.matrix A numeric UMAP-based distance matrix.
#'
#' @return A data frame with columns `Component.1` and `Component.2`.
#'
#' @examples
#' data <- iris[, 1:4]
#' similarities <- riem.similarities.umap(data, n.neighbors = 5)
#' rho <- riem.rho(similarities)
#' riemannian.diff <- riem.diff(data, rho = rho)
#' distance.matrix <- riem.dist(riemannian.diff)
#'
#' correlation.matrix <- riem.cor(
#'   data = data,
#'   rho = rho,
#'   umap.distance.matrix = distance.matrix
#' )
#'
#' components <- riem.ind.coord(
#'   data = data,
#'   correlation.matrix = correlation.matrix,
#'   rho = rho,
#'   umap.distance.matrix = distance.matrix
#' )
#'
#' correlations <- riem.var.coord(
#'   data = data,
#'   components = components,
#'   rho = rho,
#'   umap.distance.matrix = distance.matrix
#' )
#'
#' @export
riem.var.coord <- function(
    data,
    components,
    rho,
    umap.distance.matrix
) {
  inputs <- .validate.riemannian.inputs(
    data = data,
    rho = rho,
    umap.distance.matrix = umap.distance.matrix
  )
  
  data <- inputs$data
  rho <- inputs$rho
  umap.distance.matrix <- inputs$umap.distance.matrix
  
  data.matrix <- as.matrix(data)
  components <- as.matrix(components)
  
  if (!is.numeric(components)) {
    stop("components must be numeric.", call. = FALSE)
  }
  
  if (ncol(components) < 2) {
    stop("components must have at least two columns.", call. = FALSE)
  }
  
  if (nrow(components) != nrow(data.matrix)) {
    stop("components must have the same number of rows as data.", call. = FALSE)
  }
  
  combined.data <- as.data.frame(
    cbind(data.matrix, components[, 1:2, drop = FALSE])
  )
  
  colnames(combined.data) <- c(
    colnames(data.matrix),
    "Component.1",
    "Component.2"
  )
  
  riemannian.cov.matrix <- riem.cov(
    data = combined.data,
    rho = rho,
    umap.distance.matrix = umap.distance.matrix
  )
  
  n.features <- ncol(data.matrix)
  
  correlations <- data.frame(
    Component.1 = numeric(n.features),
    Component.2 = numeric(n.features),
    row.names = colnames(data.matrix)
  )
  
  for (i in seq_len(n.features)) {
    correlations[i, "Component.1"] <-
      riemannian.cov.matrix[i, n.features + 1] /
      sqrt(
        riemannian.cov.matrix[i, i] *
          riemannian.cov.matrix[n.features + 1, n.features + 1]
      )
    
    correlations[i, "Component.2"] <-
      riemannian.cov.matrix[i, n.features + 2] /
      sqrt(
        riemannian.cov.matrix[i, i] *
          riemannian.cov.matrix[n.features + 2, n.features + 2]
      )
  }
  
  correlations
}