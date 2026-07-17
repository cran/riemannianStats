# validation.R
# Validation helpers for riemannianStats

#' Validate Numeric Data
#'
#' Validates that an object can be used as a numeric data table.
#'
#' The input is converted to a data frame. All columns must be numeric and the
#' data must not contain missing values.
#'
#' @param data A data frame, matrix, or object coercible to a data frame.
#'
#' @return A numeric data frame.
#'
#' @noRd
# Ejemplo:
# validate.numeric.data(iris[, 1:4])
validate.numeric.data <- function(data) {
  data <- as.data.frame(data)
  
  if (nrow(data) < 2) {
    stop("data must contain at least two rows.", call. = FALSE)
  }
  
  if (ncol(data) < 1) {
    stop("data must contain at least one column.", call. = FALSE)
  }
  
  non.numeric <- !vapply(data, is.numeric, logical(1))
  
  if (any(non.numeric)) {
    stop(
      "All columns in data must be numeric. Non-numeric columns found: ",
      paste(names(data)[non.numeric], collapse = ", "),
      call. = FALSE
    )
  }
  
  if (anyNA(data)) {
    stop("data must not contain missing values.", call. = FALSE)
  }
  
  data
}


#' Validate a Square Numeric Matrix
#'
#' Validates that an object is a square numeric matrix.
#'
#' @param matrix A matrix-like object.
#' @param name Character string used in error messages. Defaults to `"matrix"`.
#'
#' @return A numeric matrix.
#'
#' @noRd
# Ejemplo:
# validate.square.matrix(cor(iris[, 1:4]))
validate.square.matrix <- function(matrix, name = "matrix") {
  matrix <- as.matrix(matrix)
  
  if (!is.numeric(matrix)) {
    stop(name, " must be numeric.", call. = FALSE)
  }
  
  if (nrow(matrix) != ncol(matrix)) {
    stop(name, " must be square.", call. = FALSE)
  }
  
  matrix
}


#' Validate Principal Component Indices
#'
#' Validates component indices used in principal component analysis.
#'
#' In R, indices start at 1. Therefore, the first two components are usually
#' `component1 = 1` and `component2 = 2`.
#'
#' @param component1 Integer index of the first component.
#' @param component2 Integer index of the second component.
#' @param n.components Integer number of available components.
#'
#' @return Invisibly returns `TRUE`.
#'
#' @noRd
# Ejemplo:
# validate.component.indices(1, 2, n.components = 4)
validate.component.indices <- function(component1, component2, n.components) {
  .validate.one.component.index(component1, n.components, "component1")
  .validate.one.component.index(component2, n.components, "component2")
  
  invisible(TRUE)
}


#' Validate One Principal Component Index
#'
#' Internal helper used by `validate.component.indices()`.
#'
#' @param component Integer index of the selected component.
#' @param n.components Integer number of available components.
#' @param name Character string used in error messages.
#'
#' @return Invisibly returns `TRUE`.
#'
#' @noRd
.validate.one.component.index <- function(component, n.components, name) {
  if (!is.numeric(component) || length(component) != 1 || is.na(component)) {
    stop(name, " must be a single numeric value.", call. = FALSE)
  }
  
  if (component != as.integer(component)) {
    stop(name, " must be an integer.", call. = FALSE)
  }
  
  if (component < 1 || component > n.components) {
    stop(
      name,
      " is out of bounds. In R, component indices start at 1.",
      call. = FALSE
    )
  }
  
  invisible(TRUE)
}


#' Validate Cluster Labels
#'
#' Validates that cluster labels are aligned with the rows of a dataset.
#'
#' @param clusters A vector of cluster labels.
#' @param n Integer number of observations expected.
#'
#' @return A factor with cluster labels.
#'
#' @noRd
# Ejemplo:
# validate.clusters(iris$Species, n = nrow(iris))
validate.clusters <- function(clusters, n) {
  if (is.null(clusters)) {
    stop("clusters must not be NULL.", call. = FALSE)
  }
  
  if (length(clusters) != n) {
    stop(
      "clusters must have the same length as the number of observations.",
      call. = FALSE
    )
  }
  
  as.factor(clusters)
}


#' Validate UMAP Parameters
#'
#' Internal helper used to validate UMAP-related arguments.
#'
#' @param data A numeric data frame or matrix.
#' @param n.neighbors Integer number of neighbors.
#' @param min.dist Numeric minimum distance parameter.
#' @param metric Character distance metric.
#'
#' @return Invisibly returns `TRUE`.
#'
#' @noRd
.validate.umap.parameters <- function(data, n.neighbors, min.dist, metric) {
  if (!is.numeric(n.neighbors) || length(n.neighbors) != 1 || is.na(n.neighbors)) {
    stop("n.neighbors must be a single numeric value.", call. = FALSE)
  }
  
  if (n.neighbors != as.integer(n.neighbors)) {
    stop("n.neighbors must be an integer.", call. = FALSE)
  }
  
  if (n.neighbors < 2) {
    stop("n.neighbors must be greater than or equal to 2.", call. = FALSE)
  }
  
  if (n.neighbors >= nrow(data)) {
    stop(
      "n.neighbors must be smaller than the number of rows in data.",
      call. = FALSE
    )
  }
  
  if (!is.numeric(min.dist) || length(min.dist) != 1 || is.na(min.dist)) {
    stop("min.dist must be a single numeric value.", call. = FALSE)
  }
  
  if (min.dist < 0) {
    stop("min.dist must be greater than or equal to 0.", call. = FALSE)
  }
  
  if (!is.character(metric) || length(metric) != 1 || is.na(metric)) {
    stop("metric must be a single character value.", call. = FALSE)
  }
  
  invisible(TRUE)
}


#' Validate Riemannian Analysis Object
#'
#' Internal helper used to validate objects of class `riem.analysis`.
#'
#' @param x Object to validate.
#'
#' @return Invisibly returns `TRUE`.
#'
#' @noRd
.validate.riem.analysis <- function(x) {
  if (!inherits(x, "riem.analysis")) {
    stop("x must be an object of class 'riem.analysis'.", call. = FALSE)
  }
  
  invisible(TRUE)
}

#' Validate Correlation Matrix for Data
#'
#' Internal helper used to validate that a correlation matrix is compatible with
#' a numeric dataset.
#'
#' @param correlation.matrix A square numeric correlation matrix.
#' @param data A numeric data frame or matrix.
#'
#' @return A numeric correlation matrix.
#'
#' @noRd
.validate.correlation.matrix.for.data <- function(correlation.matrix, data) {
  correlation.matrix <- validate.square.matrix(
    correlation.matrix,
    "correlation.matrix"
  )
  
  if (ncol(data) != nrow(correlation.matrix)) {
    stop(
      "The number of columns in data must match the size of correlation.matrix.",
      call. = FALSE
    )
  }
  
  correlation.matrix
}


.validate.riemannian.inputs <- function(
    data,
    rho,
    umap.distance.matrix
) {
  data <- validate.numeric.data(data)
  data.matrix <- as.matrix(data)
  
  if (missing(rho) || is.null(rho)) {
    stop("rho must be supplied.", call. = FALSE)
  }
  
  if (missing(umap.distance.matrix) || is.null(umap.distance.matrix)) {
    stop("umap.distance.matrix must be supplied.", call. = FALSE)
  }
  
  rho <- as.matrix(rho)
  umap.distance.matrix <- as.matrix(umap.distance.matrix)
  
  if (!is.numeric(rho)) {
    stop("rho must be numeric.", call. = FALSE)
  }
  
  if (!is.numeric(umap.distance.matrix)) {
    stop("umap.distance.matrix must be numeric.", call. = FALSE)
  }
  
  n.observations <- nrow(data.matrix)
  
  if (nrow(rho) != n.observations || ncol(rho) != n.observations) {
    stop(
      "rho must be a square matrix with the same number of rows as data.",
      call. = FALSE
    )
  }
  
  if (
    nrow(umap.distance.matrix) != n.observations ||
    ncol(umap.distance.matrix) != n.observations
  ) {
    stop(
      paste(
        "umap.distance.matrix must be a square matrix with the same",
        "number of rows as data."
      ),
      call. = FALSE
    )
  }
  
  list(
    data = data.matrix,
    rho = rho,
    umap.distance.matrix = umap.distance.matrix
  )
}