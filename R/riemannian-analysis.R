#Esta clase S3 SE OCULTARA POR MEDIO DE "." YA QUE SOLO SE
#DEJARA PARA VER SI EN FUTURAS VERSIONES SE ADPTA AL PAQUETE

# riemannian-analysis.R
# S3 constructor and methods for riemannianStats

#' Perform UMAP-Based Riemannian Analysis
#'
#' Creates a `riem.analysis` object by computing the UMAP similarity graph,
#' the Rho matrix, the Riemannian pairwise difference tensor, and the UMAP-based
#' Riemannian distance matrix.
#'
#' @param data A numeric data frame or matrix where rows are observations and
#'   columns are variables.
#' @param n.neighbors Integer. Number of neighbors used to construct the UMAP
#'   local connectivity graph. Defaults to `3`.
#' @param min.dist Numeric. Minimum distance parameter kept for compatibility
#'   with UMAP workflows. Defaults to `0.1`.
#' @param metric Character string. Distance metric used by UMAP. Defaults to
#'   `"euclidean"`.
#'
#' @return An object of class `riem.analysis`, represented as a list with
#'   the original data, UMAP parameters, UMAP similarities, Rho matrix,
#'   Riemannian differences, and UMAP distance matrix.
#'
#' @examples
#' fit <- riem.analysis(iris[, 1:4], n.neighbors = 5)
#' fit
#'
#' @noRd
.riem.analysis <- function(
    data,
    n.neighbors = 3,
    min.dist = 0.1,
    metric = "euclidean"
) {
  data <- validate.numeric.data(data)
  
  umap.similarities <- riem.similarities.umap(
    data = data,
    n.neighbors = n.neighbors,
    min.dist = min.dist,
    metric = metric
  )
  
  rho <- riem.rho(umap.similarities)
  
  riemannian.diff <- riem.diff(
    data = data,
    rho = rho
  )
  
  umap.distance.matrix <- riem.dist(
    riemannian.diff = riemannian.diff
  )
  
  result <- list(
    data = data,
    n.neighbors = as.integer(n.neighbors),
    min.dist = min.dist,
    metric = metric,
    similarities = umap.similarities,
    rho = rho,
    diff = riemannian.diff,
    distance = umap.distance.matrix
  )
  
  class(result) <- "riem.analysis"
  
  result
}


#' Print a Riemannian Analysis Object
#'
#' Prints a compact summary of a `riem.analysis` object.
#'
#' @param x An object of class `riem.analysis`.
#' @param ... Additional arguments passed to methods. Currently unused.
#'
#' @return Invisibly returns `x`.
#'
#' @examples
#' fit <- riem.analysis(iris[, 1:4], n.neighbors = 5)
#' print(fit)
#'
#' @method print riem.analysis
#' @noRd
.print.riem.analysis <- function(x, ...) {
  .validate.riem.analysis(x)
  
  cat("Riemannian Analysis\n")
  cat("--------------------\n")
  cat("Observations:", nrow(x$data), "\n")
  cat("Variables:", ncol(x$data), "\n")
  cat("Neighbors:", x$n.neighbors, "\n")
  cat("Minimum distance:", x$min.dist, "\n")
  cat("Metric:", x$metric, "\n")
  
  invisible(x)
}

#' Summarize a Riemannian Analysis Object
#'
#' Produces a structured summary of a `riem.analysis` object.
#'
#' @param object An object of class `riem.analysis`.
#' @param ... Additional arguments passed to methods. Currently unused.
#'
#' @return A list with summary information.
#'
#' @examples
#' fit <- riem.analysis(iris[, 1:4], n.neighbors = 5)
#' summary(fit)
#'
#' @method summary riem.analysis
#' @noRd
.summary.riem.analysis <- function(object, ...) {
  .validate.riem.analysis(object)
  
  similarities <- riem.similarities.umap(
    data = object$data,
    n.neighbors = object$n.neighbors,
    min.dist = object$min.dist,
    metric = object$metric
  )
  
  rho <- riem.rho(similarities)
  
  differences <- riem.diff(
    data = object$data,
    rho = rho
  )
  
  distance.matrix <- riem.dist(differences)
  
  mean.index <- riem.mean.index(distance.matrix)
  
  result <- list(
    n.observations = nrow(object$data),
    n.variables = ncol(object$data),
    n.neighbors = object$n.neighbors,
    min.dist = object$min.dist,
    metric = object$metric,
    riem.mean.index = mean.index,
    variable.names = colnames(object$data)
  )
  
  class(result) <- "summary.riem.analysis"
  
  result
}

#' Print a Summary of a Riemannian Analysis Object
#'
#' @param x An object of class `summary.riem.analysis`.
#' @param ... Additional arguments passed to methods. Currently unused.
#'
#' @return Invisibly returns `x`.
#'
#' @method print summary.riem.analysis
#' @noRd
.print.summary.riem.analysis <- function(x, ...) {
  cat("Summary of Riemannian Analysis\n")
  cat("------------------------------\n")
  cat("Observations:", x$n.observations, "\n")
  cat("Variables:", x$n.variables, "\n")
  cat("Neighbors:", x$n.neighbors, "\n")
  cat("Minimum distance:", x$min.dist, "\n")
  cat("Metric:", x$metric, "\n")
  cat("Variables:", paste(x$variable.names, collapse = ", "), "\n")
  
  invisible(x)
}

#' Plot a Riemannian Analysis Object
# ...
