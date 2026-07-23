# pca.R
# Principal component utilities for riemannianStats

# ============================================================
# Calculate PCA Inertia for Two Components
# ============================================================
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

# ============================================================
#' Riemannian Principal Component Analysis
# ============================================================
#' Riemannian Principal Component Analysis
#'
#' Performs Riemannian principal component analysis using a similarity matrix
#' induced by UMAP, Isomap or DBSCAN.
#'
#' @param data A numeric data frame or matrix where rows are observations and
#'   columns are quantitative variables.
#' @param scale.unit Logical. If `TRUE`, variables are centered and scaled to
#'   unit variance before the analysis. If `FALSE`, the original data are used
#'   without centering or scaling. Defaults to `TRUE`.
#' @param ncp Integer. Number of dimensions kept in the results. Defaults to `5`.
#' @param axes Integer vector of length 2. Axes to be used by plotting functions.
#'   Defaults to `c(1, 2)`.
#' @param n.neighbors Integer. Number of neighbors used to construct the local
#'   similarity structure. Defaults to `3`.
#' @param min.dist Numeric or `NULL`. UMAP minimum distance parameter. It is
#'   used only when `method = "umap"`. Defaults to `0.1`.
#' @param metric Character string. Distance metric passed to the selected
#'   similarity function. Defaults to `"euclidean"`.
#' @param method Character string. Similarity method used to construct the
#'   Riemannian structure. Must be one of `"umap"`, `"isomap"` or `"dbscan"`.
#'   Defaults to `"umap"`.
#' @param verbose Logical. If `TRUE`, prints progress information from the
#'   selected similarity method. Defaults to `FALSE`.
#' @param max.neighbors Integer or `NULL`. Maximum number of neighbors to try
#'   when `method = "isomap"` or `method = "dbscan"`. Defaults to `NULL`.
#' @param sigma Numeric or `NULL`. Scale parameter used when
#'   `method = "dbscan"`. If `NULL`, it is estimated internally.
#' @param eps Numeric or `NULL`. DBSCAN radius parameter used when
#'   `method = "dbscan"`. If `NULL`, it is estimated internally.
#' @param eps.quantile Numeric. Quantile used to estimate `eps` when
#'   `method = "dbscan"` and `eps = NULL`. Defaults to `0.90`.
#' @param minPts Integer or `NULL`. Minimum number of points used by DBSCAN
#'   when `method = "dbscan"`. If `NULL`, uses `n.neighbors`.
#' @param density.power Numeric. Exponent controlling the local density effect
#'   when `method = "dbscan"`. Defaults to `1`.
#' @param between.cluster.factor Numeric between `0` and `1`. Penalization
#'   factor for pairs of observations assigned to different non-noise DBSCAN
#'   clusters. Defaults to `0.05`.
#' @param noise.factor Numeric between `0` and `1`. Penalization factor for
#'   pairs where at least one observation is classified as noise by DBSCAN.
#'   Defaults to `0.10`.
#' @param use.only.eps.neighborhood Logical. If `TRUE`, DBSCAN similarities are
#'   kept only for pairs of observations that belong to the same `eps`
#'   neighborhood. Defaults to `FALSE`.
#'
#' @return An object of class `"riem.pca"`, which is a list containing:
#' \itemize{
#'   \item `eig`: eigenvalues, percentage of explained variance and cumulative
#'   percentage of explained variance.
#'   \item `var`: results for the variables.
#'   \item `var$coord`: coordinates of the variables on the retained dimensions.
#'   \item `var$cor`: Riemannian correlation matrix.
#'   \item `var$cov`: Riemannian covariance matrix.
#'   \item `ind`: results for the individuals.
#'   \item `ind$similarities`: similarity matrix.
#'   \item `ind$rho`: Riemannian dissimilarity matrix.
#'   \item `ind$differences`: Riemannian differences.
#'   \item `ind$distance.matrix`: Riemannian distance matrix.
#'   \item `ind$coord`: coordinates of the individuals on the retained
#'   dimensions.
#' }
#'
#' @examples
#' model <- riem.pca(
#'   data = iris[, 1:4],
#'   scale.unit = TRUE,
#'   ncp = 2,
#'   method = "umap",
#'   n.neighbors = 5
#' )
#'
#' model
#' round(model$eig, 4)
#' head(model$ind$coord)
#' model$var$coord
#'
#' @export
riem.pca <- function(
    data,
    scale.unit = TRUE,
    ncp = 5,
    axes = c(1, 2),
    n.neighbors = 3,
    min.dist = 0.1,
    metric = "euclidean",
    method = c("umap", "isomap", "dbscan"),
    verbose = FALSE,
    max.neighbors = NULL,
    sigma = NULL,
    eps = NULL,
    eps.quantile = 0.90,
    minPts = NULL,
    density.power = 1,
    between.cluster.factor = 0.05,
    noise.factor = 0.10,
    use.only.eps.neighborhood = FALSE
) {
  method <- match.arg(method)
  
  data <- validate.numeric.data(data)
  X <- as.matrix(data)
  
  if (nrow(X) < 2L) {
    stop("Data must contain at least two observations.", call. = FALSE)
  }
  
  if (ncol(X) < 2L) {
    stop("Data must contain at least two numeric variables.", call. = FALSE)
  }
  
  if (is.null(colnames(X))) {
    colnames(X) <- paste0("X", seq_len(ncol(X)))
  }
  
  if (is.null(rownames(X))) {
    rownames(X) <- seq_len(nrow(X))
  }
  
  if (any(!is.finite(X))) {
    stop("Data must contain only finite numeric values.", call. = FALSE)
  }
  
  .validate.logical.scalar(scale.unit, "scale.unit")
  .validate.logical.scalar(verbose, "verbose")
  
  if (
    !is.numeric(ncp) ||
    length(ncp) != 1L ||
    is.na(ncp) ||
    ncp < 1L ||
    ncp != floor(ncp)
  ) {
    stop("ncp must be a positive integer.", call. = FALSE)
  }
  
  ncp <- as.integer(ncp)
  
  ncp.max <- min(nrow(X) - 1L, ncol(X))
  
  if (ncp > ncp.max) {
    stop(
      "ncp must be less than or equal to min(nrow(data) - 1, ncol(data)).",
      call. = FALSE
    )
  }
  
  if (
    !is.numeric(axes) ||
    length(axes) != 2L ||
    any(is.na(axes)) ||
    any(axes < 1L) ||
    any(axes != floor(axes))
  ) {
    stop("axes must be an integer vector of length 2.", call. = FALSE)
  }
  
  axes <- as.integer(axes)
  
  center.values <- colMeans(X)
  
  if (isTRUE(scale.unit)) {
    scale.values <- apply(X, 2L, stats::sd)
    
    if (any(!is.finite(scale.values)) || any(scale.values <= 0)) {
      stop(
        "All variables must have positive variance when scale.unit = TRUE.",
        call. = FALSE
      )
    }
    
    X.processed <- scale(
      X,
      center = center.values,
      scale = scale.values
    )
  } else {
    scale.values <- rep(1, ncol(X))
    names(scale.values) <- colnames(X)
    
    X.processed <- X
  }
  
  X.processed <- as.matrix(X.processed)
  
  colnames(X.processed) <- colnames(X)
  rownames(X.processed) <- rownames(X)
  
  data.processed <- as.data.frame(X.processed)
  rownames(data.processed) <- rownames(X)
  
  attr(data.processed, "scaled:center") <- if (isTRUE(scale.unit)) {
    center.values
  } else {
    rep(0, ncol(X))
  }
  attr(data.processed, "scaled:scale") <- scale.values
  attr(data.processed, "scale.unit") <- scale.unit
  n <- nrow(data.processed)
  
  S <- switch(
    method,
    umap = riem.similarities.umap(
      data = data.processed,
      n.neighbors = n.neighbors,
      min.dist = min.dist,
      metric = metric,
      sparse = FALSE,
      verbose = verbose
    ),
    isomap = riem.similarities.isomap(
      data = data.processed,
      n.neighbors = n.neighbors,
      metric = metric,
      max.neighbors = max.neighbors,
      verbose = verbose
    ),
    dbscan = riem.similarities.dbscan(
      data = data.processed,
      n.neighbors = n.neighbors,
      metric = metric,
      sigma = sigma,
      max.neighbors = max.neighbors,
      verbose = verbose,
      eps = eps,
      eps.quantile = eps.quantile,
      minPts = minPts,
      density.power = density.power,
      between.cluster.factor = between.cluster.factor,
      noise.factor = noise.factor,
      use.only.eps.neighborhood = use.only.eps.neighborhood
    )
  )
  
  similarities.attributes <- attributes(S)
  S <- as.matrix(S)
  
  if (nrow(S) != n || ncol(S) != n) {
    stop(
      "The similarity matrix must have dimensions n x n, where n is the number of observations.",
      call. = FALSE
    )
  }
  
  rownames(S) <- rownames(data.processed)
  colnames(S) <- rownames(data.processed)
  
  rho <- riem.rho(S)
  rho <- as.matrix(rho)
  
  rownames(rho) <- rownames(data.processed)
  colnames(rho) <- rownames(data.processed)
  
  riemannian.diff <- riem.diff(
    data = data.processed,
    rho = rho
  )
  
  distance.matrix <- riem.dist(riemannian.diff)
  distance.matrix <- as.matrix(distance.matrix)
  
  rownames(distance.matrix) <- rownames(data.processed)
  colnames(distance.matrix) <- rownames(data.processed)
  
  covariance.matrix <- riem.cov(
    data = data.processed,
    rho = rho,
    umap.distance.matrix = distance.matrix
  )
  
  covariance.matrix <- as.matrix(covariance.matrix)
  rownames(covariance.matrix) <- colnames(data.processed)
  colnames(covariance.matrix) <- colnames(data.processed)
  
  correlation.matrix <- riem.cor(
    data = data.processed,
    rho = rho,
    umap.distance.matrix = distance.matrix
  )
  
  correlation.matrix <- as.matrix(correlation.matrix)
  rownames(correlation.matrix) <- colnames(data.processed)
  colnames(correlation.matrix) <- colnames(data.processed)
  
  correlation.sym <- (correlation.matrix + t(correlation.matrix)) / 2
  
  eig.values <- eigen(
    correlation.sym,
    symmetric = TRUE,
    only.values = TRUE
  )$values
  
  eig.values <- pmax(eig.values, 0)
  
  total.inertia <- sum(eig.values)
  
  if (total.inertia <= .Machine$double.eps) {
    percentage <- rep(NA_real_, length(eig.values))
    cumulative <- rep(NA_real_, length(eig.values))
    
    warning(
      "Explained inertia could not be computed because total inertia is approximately zero.",
      call. = FALSE
    )
  } else {
    percentage <- eig.values / total.inertia * 100
    cumulative <- cumsum(percentage)
  }
  
  eig <- cbind(
    eigenvalue = eig.values,
    `percentage of variance` = percentage,
    `cumulative percentage of variance` = cumulative
  )
  
  rownames(eig) <- paste0("comp ", seq_len(nrow(eig)))
  
  components <- riem.ind.coord(
    data = data.processed,
    correlation.matrix = correlation.matrix,
    rho = rho,
    umap.distance.matrix = distance.matrix
  )
  
  components <- as.matrix(components)
  rownames(components) <- rownames(data.processed)
  colnames(components) <- paste0("Dim.", seq_len(ncol(components)))
  
  var.coord <- riem.var.coord(
    data = data.processed,
    components = components,
    rho = rho,
    umap.distance.matrix = distance.matrix
  )
  
  var.coord <- as.matrix(var.coord)
  rownames(var.coord) <- colnames(data.processed)
  colnames(var.coord) <- paste0("Dim.", seq_len(ncol(var.coord)))
  
  available.ncp <- min(ncol(components), ncol(var.coord))
  
  if (ncp > available.ncp) {
    warning(
      "ncp is greater than the number of dimensions returned by the internal ",
      "Riemannian PCA functions. Only the available dimensions will be kept.",
      call. = FALSE
    )
    
    ncp <- available.ncp
  }
  
  if (any(axes > ncp)) {
    stop("All axes must be less than or equal to the available ncp.", call. = FALSE)
  }
  
  ind.coord <- components[, seq_len(ncp), drop = FALSE]
  var.coord <- var.coord[, seq_len(ncp), drop = FALSE]
  
  explained.inertia <- eig[axes, "percentage of variance"]
  
  result <- list(
    call = match.call(),
    eig = eig,
    var = list(
      coord = var.coord,
      cor = correlation.matrix,
      cov = covariance.matrix
    ),
    ind = list(
      similarities = S,
      rho = rho,
      differences = riemannian.diff,
      distance.matrix = distance.matrix,
      coord = ind.coord
    ),
    data = data.processed,
    original.data = data,
    center = center.values,
    scale = scale.values,
    scale.unit = scale.unit,
    ncp = ncp,
    axes = axes,
    explained.inertia = explained.inertia,
    method = method,
    similarities.method = method,
    similarities.attributes = similarities.attributes,
    n.neighbors = n.neighbors,
    min.dist = min.dist,
    metric = metric
  )
  
  class(result) <- "riem.pca"
  
  result
}
# ============================================================
# S3 methods
# ============================================================
#' Print method for Riemannian PCA
#'
#' @param x An object of class `"riem.pca"`.
#' @param ... Additional arguments.
#'
#' @return Invisibly returns `x`.
#'
#' @export
print.riem.pca <- function(x, ...) {
  cat("Riemannian Principal Component Analysis\n")
  cat("Similarity method:", x$method, "\n")
  cat("Number of observations:", nrow(x$data), "\n")
  cat("Number of variables:", ncol(x$data), "\n")
  cat("Number of retained dimensions:", x$ncp, "\n\n")
  
  cat("Eigenvalues:\n")
  print(round(x$eig, 4))
  
  invisible(x)
}