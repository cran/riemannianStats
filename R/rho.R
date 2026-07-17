# rho.R
# Rho matrix utilities for riemannianStats


#' Calculate the Rho Matrix
#'
#' Calculates the Rho matrix as one minus the UMAP similarity matrix.
#'
#' The Rho matrix is used to weight pairwise vector differences in the
#' Riemannian analysis pipeline.
#'
#' @param umap.similarities A numeric matrix of UMAP graph similarities.
#'
#' @return A numeric matrix computed as `1 - umap.similarities`.
#'
#' @examples
#' similarities <- diag(3)
#' riem.rho(similarities)
#'
#' @export
riem.rho <- function(umap.similarities) {
  if (is.null(umap.similarities)) {
    stop(
      "UMAP similarities must be calculated before obtaining the Rho matrix.",
      call. = FALSE
    )
  }
  
  umap.similarities <- as.matrix(umap.similarities)
  
  if (!is.numeric(umap.similarities)) {
    stop("umap.similarities must be numeric.", call. = FALSE)
  }
  
  1 - umap.similarities
}