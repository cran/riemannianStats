# pca.R
# Principal component utilities for riemannianStats

#' Calculate Riemannian Principal Components
#'
#' Performs Riemannian principal component analysis from a numeric data frame or
#' matrix, a Riemannian correlation matrix, a Rho matrix, and a UMAP-based
#' distance matrix.
#'
#' The sign of principal components is arbitrary. This function uses a sign
#' convention to make component orientations reproducible.
#'
#' @param data A numeric data frame or matrix where rows are observations and
#'   columns are variables.
#' @param correlation.matrix A square numeric correlation matrix.
#' @param rho A numeric Rho matrix.
#' @param umap.distance.matrix A numeric UMAP-based distance matrix.
#' @param sign.convention Character string indicating how to orient the signs of
#'   the eigenvectors. Options are `"largest.negative"`, `"largest.positive"`,
#'   and `"none"`. Defaults to `"largest.negative"`.
#'
#' @return A numeric matrix of Riemannian principal components.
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
#' head(components)
#'
#' @export
riem.ind.coord <- function(
    data,
    correlation.matrix,
    rho,
    umap.distance.matrix,
    sign.convention = c("largest.negative", "largest.positive", "none")
) {
  sign.convention <- match.arg(sign.convention)
  
  inputs <- .validate.riemannian.inputs(
    data = data,
    rho = rho,
    umap.distance.matrix = umap.distance.matrix
  )
  
  data <- inputs$data
  rho <- inputs$rho
  umap.distance.matrix <- inputs$umap.distance.matrix
  
  correlation.matrix <- .validate.correlation.matrix.for.data(
    correlation.matrix = correlation.matrix,
    data = data
  )
  
  centered.data <- riem.center.data(
    data = data,
    rho = rho,
    umap.distance.matrix = umap.distance.matrix
  )
  
  riemannian.std.population <- sqrt(
    colSums(centered.data^2) / nrow(centered.data)
  )
  
  if (any(riemannian.std.population == 0)) {
    stop(
      "At least one variable has zero Riemannian standard deviation.",
      call. = FALSE
    )
  }
  
  standardized.data <- sweep(
    centered.data,
    MARGIN = 2,
    STATS = riemannian.std.population,
    FUN = "/"
  )
  
  is.symmetric <- isTRUE(
    all.equal(correlation.matrix, t(correlation.matrix))
  )
  
  eigen.decomposition <- eigen(
    correlation.matrix,
    symmetric = is.symmetric
  )
  
  sorted.indices <- order(
    Re(eigen.decomposition$values),
    decreasing = TRUE
  )
  
  eigenvectors <- Re(
    eigen.decomposition$vectors[, sorted.indices, drop = FALSE]
  )
  
  if (sign.convention != "none") {
    for (j in seq_len(ncol(eigenvectors))) {
      max.index <- which.max(abs(eigenvectors[, j]))
      
      if (
        sign.convention == "largest.negative" &&
        eigenvectors[max.index, j] > 0
      ) {
        eigenvectors[, j] <- -eigenvectors[, j]
      }
      
      if (
        sign.convention == "largest.positive" &&
        eigenvectors[max.index, j] < 0
      ) {
        eigenvectors[, j] <- -eigenvectors[, j]
      }
    }
  }
  
  principal.components <- standardized.data %*% eigenvectors
  
  colnames(principal.components) <- paste0(
    "Component.",
    seq_len(ncol(principal.components))
  )
  
  rownames(principal.components) <- rownames(data)
  
  principal.components
}


#' Calculate PCA Inertia for Two Components
#'
#' Calculates the proportion of total inertia, or explained variance, associated
#' with two selected principal components from a correlation matrix.
#'
#' In R, component indices start at 1. Therefore, the first principal component
#' is `component1 = 1`, not `component1 = 0`.
#'
#' @param correlation.matrix A square numeric correlation matrix.
#' @param component1 Integer index of the first selected component.
#' @param component2 Integer index of the second selected component.
#'
#' @return A numeric value between 0 and 1.
#'
#' @examples
#' 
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
#' riem.inertia(correlation.matrix, component1 = 1, component2 = 2)
#' 
#' @export
riem.inertia <- function(
    correlation.matrix,
    component1,
    component2
) {
  correlation.matrix <- validate.square.matrix(
    correlation.matrix,
    name = "correlation.matrix"
  )
  
  n.components <- ncol(correlation.matrix)
  
  validate.component.indices(
    component1 = component1,
    component2 = component2,
    n.components = n.components
  )
  
  is.symmetric <- isTRUE(all.equal(correlation.matrix, t(correlation.matrix)))
  
  eigenvalues <- eigen(
    correlation.matrix,
    symmetric = is.symmetric,
    only.values = TRUE
  )$values
  
  sorted.eigenvalues <- sort(Re(eigenvalues), decreasing = TRUE)
  
  total.inertia <- sum(sorted.eigenvalues)
  
  if (isTRUE(all.equal(total.inertia, 0))) {
    stop(
      "Total inertia is zero; explained inertia cannot be computed.",
      call. = FALSE
    )
  }
  
  selected.inertia <- sorted.eigenvalues[component1] +
    sorted.eigenvalues[component2]
  
  selected.inertia / total.inertia
}