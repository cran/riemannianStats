# similarities.R
# UMAP graph similarity utilities for riemannianStats


#' Calculate UMAP Graph Similarities
#'
#' Calculates a dense matrix of UMAP graph similarities from the local
#' neighborhood graph of a numeric dataset.
#'
#' This function is the R equivalent of extracting `reducer.graph_` from
#' `umap-learn` in Python and converting it to a dense matrix.
#'
#' @param data A numeric data frame or matrix where rows are observations and
#'   columns are variables.
#' @param n.neighbors Integer. Number of nearest neighbors used to construct the
#'   local graph. Defaults to `3`.
#' @param min.dist Numeric. Kept for API compatibility with UMAP workflows.
#'   The similarity graph itself is driven by local neighborhoods and the
#'   distance metric. Defaults to `0.1`.
#' @param metric Character string. Distance metric used by UMAP. Defaults to
#'   `"euclidean"`.
#' @param sparse Logical. If `TRUE`, returns the sparse graph returned by
#'   `uwot`; if `FALSE`, returns a dense matrix. Defaults to `FALSE`.
#'
#' @return A numeric matrix or sparse matrix of UMAP similarities.
#'
#' @examples
#' similarities <- riem.similarities.umap(
#'   iris[, 1:4],
#'   n.neighbors = 5
#' )
#' dim(similarities)
#'
#' @export
riem.similarities.umap <- function(
    data,
    n.neighbors = 3,
    min.dist = 0.1,
    metric = "euclidean",
    sparse = FALSE
) {
  data <- validate.numeric.data(data)
  
  .validate.umap.parameters(
    data = data,
    n.neighbors = n.neighbors,
    min.dist = min.dist,
    metric = metric
  )
  
  graph <- uwot::similarity_graph(
    X = as.matrix(data),
    n_neighbors = as.integer(n.neighbors),
    metric = metric
  )
  
  if (isTRUE(sparse)) {
    graph
  } else {
    as.matrix(graph)
  }
}