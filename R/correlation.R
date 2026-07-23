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
