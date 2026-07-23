# similarities.R
# Similarity utilities for riemannianStats

# ============================================================
# Internal validation helpers
# ============================================================

.riem.dist.metrics <- c(
  "euclidean",
  "maximum",
  "manhattan",
  "canberra",
  "binary",
  "minkowski"
)

.riem.umap.metrics <- c(
  "euclidean",
  "cosine",
  "manhattan",
  "hamming",
  "correlation"
)


.match.similarity.metric <- function(
    metric,
    allowed.metrics,
    function.name,
    allow.partial = FALSE
) {
  if (
    !is.character(metric) ||
    length(metric) != 1L ||
    is.na(metric) ||
    !nzchar(metric)
  ) {
    stop("metric must be a single non-empty character string.", call. = FALSE)
  }
  
  metric <- tolower(metric)
  allowed.metrics <- tolower(allowed.metrics)
  
  if (isTRUE(allow.partial)) {
    metric.id <- pmatch(metric, allowed.metrics, duplicates.ok = FALSE)
    
    if (!is.na(metric.id)) {
      return(allowed.metrics[metric.id])
    }
    
    stop(
      "Invalid or ambiguous metric for ", function.name, ". ",
      "metric must be one of: ",
      paste(sprintf("'%s'", allowed.metrics), collapse = ", "),
      ". Unambiguous substrings are allowed.",
      call. = FALSE
    )
  }
  
  if (metric %in% allowed.metrics) {
    return(metric)
  }
  
  stop(
    "Invalid metric for ", function.name, ". ",
    "metric must be one of: ",
    paste(sprintf("'%s'", allowed.metrics), collapse = ", "),
    ".",
    call. = FALSE
  )
}


.validate.logical.scalar <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    stop(name, " must be TRUE or FALSE.", call. = FALSE)
  }
  
  invisible(TRUE)
}


.validate.numeric.scalar <- function(
    x,
    name,
    lower = -Inf,
    upper = Inf,
    allow.null = FALSE,
    integer = FALSE,
    lower.strict = FALSE,
    upper.strict = FALSE
) {
  if (is.null(x)) {
    if (isTRUE(allow.null)) {
      return(NULL)
    }
    
    stop(name, " must not be NULL.", call. = FALSE)
  }
  
  if (
    !is.numeric(x) ||
    length(x) != 1L ||
    is.na(x) ||
    !is.finite(x)
  ) {
    stop(name, " must be a single finite numeric value.", call. = FALSE)
  }
  
  lower.ok <- if (isTRUE(lower.strict)) x > lower else x >= lower
  upper.ok <- if (isTRUE(upper.strict)) x < upper else x <= upper
  
  if (!lower.ok || !upper.ok) {
    lower.symbol <- if (isTRUE(lower.strict)) ">" else ">="
    upper.symbol <- if (isTRUE(upper.strict)) "<" else "<="
    
    stop(
      name,
      " must satisfy ",
      lower.symbol,
      " ",
      lower,
      " and ",
      upper.symbol,
      " ",
      upper,
      ".",
      call. = FALSE
    )
  }
  
  if (isTRUE(integer)) {
    if (x != as.integer(x)) {
      stop(name, " must be an integer value.", call. = FALSE)
    }
    
    return(as.integer(x))
  }
  
  x
}


.validate.similarity.common.parameters <- function(
    data,
    n.neighbors,
    metric,
    allowed.metrics,
    function.name,
    allow.partial.metric = FALSE
) {
  n <- nrow(data)
  
  if (n < 2L) {
    stop("data must contain at least two observations.", call. = FALSE)
  }
  
  n.neighbors <- .validate.numeric.scalar(
    x = n.neighbors,
    name = "n.neighbors",
    lower = 2,
    integer = TRUE
  )
  
  if (n.neighbors >= n) {
    stop(
      "n.neighbors must be smaller than the number of observations.",
      call. = FALSE
    )
  }
  
  metric <- .match.similarity.metric(
    metric = metric,
    allowed.metrics = allowed.metrics,
    function.name = function.name,
    allow.partial = allow.partial.metric
  )
  
  list(
    n = n,
    n.neighbors = n.neighbors,
    metric = metric
  )
}


.validate.max.neighbors <- function(max.neighbors, n.neighbors, n) {
  if (is.null(max.neighbors)) {
    return(as.integer(n - 1L))
  }
  
  max.neighbors <- .validate.numeric.scalar(
    x = max.neighbors,
    name = "max.neighbors",
    lower = n.neighbors,
    integer = TRUE
  )
  
  if (max.neighbors >= n) {
    stop(
      "max.neighbors must be smaller than the number of observations.",
      call. = FALSE
    )
  }
  
  max.neighbors
}


.clean.similarity.matrix <- function(S) {
  S <- as.matrix(S)
  
  diag(S) <- 0
  
  S[!is.finite(S)] <- 0
  S[S < 0] <- 0
  S[S > 1] <- 1
  
  S
}


# ============================================================
# UMAP similarities
# ============================================================

#' Calculate UMAP Graph Similarities
#'
#' Calculates a matrix of UMAP graph similarities from the local neighborhood
#' graph of a numeric dataset.
#'
#' This function is the R equivalent of extracting `reducer.graph_` from
#' `umap-learn` in Python and converting it to a similarity matrix.
#'
#' @param data A numeric data frame or matrix where rows are observations and
#'   columns are variables.
#' @param n.neighbors Integer. Number of nearest neighbors used to construct the
#'   local graph. Defaults to `3`.
#' @param min.dist Numeric or `NULL`. Kept only for API compatibility with UMAP
#'   workflows. This parameter is not used by this function because
#'   [uwot::similarity_graph()] constructs the similarity graph directly from
#'   local neighborhoods and the distance metric. Defaults to `NULL`.
#' @param metric Character string. Distance metric used by UMAP. Supported
#'   values are `"euclidean"`, `"cosine"`, `"manhattan"`, `"hamming"` and
#'   `"correlation"`. Defaults to `"euclidean"`.
#' @param sparse Logical. If `TRUE`, returns the sparse graph returned by
#'   `uwot`; if `FALSE`, returns a dense matrix. Defaults to `FALSE`.
#' @param verbose Logical. If `TRUE`, prints information about the graph
#'   construction. Defaults to `FALSE`.
#'
#' @return A numeric matrix or sparse matrix of UMAP similarities. The returned
#'   object has attributes `"n.neighbors"`, `"min.dist"`, `"metric"` and
#'   `"type"`.
#'
#' @details
#' The function constructs a fuzzy similarity graph using
#' [uwot::similarity_graph()]. The diagonal is set to zero to follow the
#' convention used by the other similarity functions in `riemannianStats`.
#'
#' When `sparse = FALSE`, the graph is returned as a dense numeric matrix.
#' When `sparse = TRUE`, the sparse graph returned by `uwot` is preserved.
#'
#' @examples
#' similarities <- riem.similarities.umap(
#'   iris[, 1:4],
#'   n.neighbors = 5
#' )
#' dim(similarities)
#' attr(similarities, "type")
#'
#' @export
riem.similarities.umap <- function(
    data,
    n.neighbors = 3,
    min.dist = NULL,
    metric = "euclidean",
    sparse = FALSE,
    verbose = FALSE
) {
  if (!requireNamespace("uwot", quietly = TRUE)) {
    stop(
      "Package 'uwot' is required for riem.similarities.umap(). ",
      "Please install it with install.packages('uwot').",
      call. = FALSE
    )
  }
  
  data <- validate.numeric.data(data)
  X <- as.matrix(data)
  
  common <- .validate.similarity.common.parameters(
    data = X,
    n.neighbors = n.neighbors,
    metric = metric,
    allowed.metrics = .riem.umap.metrics,
    function.name = "riem.similarities.umap",
    allow.partial.metric = FALSE
  )
  
  n.neighbors <- common$n.neighbors
  metric <- common$metric
  
  min.dist <- .validate.numeric.scalar(
    x = min.dist,
    name = "min.dist",
    lower = 0,
    allow.null = TRUE
  )
  
  .validate.logical.scalar(sparse, "sparse")
  .validate.logical.scalar(verbose, "verbose")
  
  if (isTRUE(verbose)) {
    message("Building UMAP similarity graph.")
    message("n.neighbors: ", n.neighbors)
    message("metric: ", metric)
    
    if (!is.null(min.dist)) {
      message("min.dist is kept for API compatibility and is not used here.")
    }
  }
  
  graph <- uwot::similarity_graph(
    X = X,
    n_neighbors = n.neighbors,
    metric = metric,
    verbose = verbose
  )
  
  if (isTRUE(sparse)) {
    S.umap <- graph
    
    attr(S.umap, "n.neighbors") <- n.neighbors
    attr(S.umap, "min.dist") <- min.dist
    attr(S.umap, "metric") <- metric
    attr(S.umap, "type") <- "umap_fuzzy_graph_similarity"
    
    return(S.umap)
  }
  
  S.umap <- .clean.similarity.matrix(graph)
  
  attr(S.umap, "n.neighbors") <- n.neighbors
  attr(S.umap, "min.dist") <- min.dist
  attr(S.umap, "metric") <- metric
  attr(S.umap, "type") <- "umap_fuzzy_graph_similarity"
  
  S.umap
}


# ============================================================
# ISOMAP similarities
# ============================================================

#' Calculate Isomap Graph Similarities
#'
#' Calculates a dense matrix of similarities induced by Isomap geodesic
#' distances from a numeric dataset.
#'
#' This function builds an Isomap neighborhood graph using pairwise distances
#' and converts the resulting geodesic distance matrix into a normalized
#' similarity matrix.
#'
#' @param data A numeric data frame or matrix where rows are observations and
#'   columns are variables.
#' @param n.neighbors Integer. Initial number of nearest neighbors used to
#'   construct the Isomap graph. Defaults to `3`.
#' @param metric Character string. Distance metric passed to [stats::dist()].
#'   Supported values are `"euclidean"`, `"maximum"`, `"manhattan"`,
#'   `"canberra"`, `"binary"` and `"minkowski"`. Unambiguous substrings are
#'   allowed, following [stats::dist()]. Defaults to `"euclidean"`.
#' @param max.neighbors Integer or `NULL`. Maximum number of neighbors to try
#'   when searching for a connected Isomap graph. If `NULL`, uses `n - 1`,
#'   where `n` is the number of observations.
#' @param verbose Logical. If `TRUE`, prints information about the selected
#'   number of neighbors. Defaults to `FALSE`.
#'
#' @return A dense numeric matrix of Isomap-induced similarities. The returned
#'   matrix has attributes `"k.used"`, `"D.iso"`, `"d.max"`, `"metric"` and
#'   `"type"`.
#'
#' @details
#' The function first computes the original pairwise distances using
#' [stats::dist()]. Then, it attempts to construct a connected Isomap graph
#' using [vegan::isomapdist()]. If the graph is not connected with
#' `n.neighbors`, the number of neighbors is increased until a connected graph
#' is obtained or `max.neighbors` is reached.
#'
#' The Isomap geodesic distance matrix `D` is transformed into similarities as
#'
#' \deqn{S_{ij} = 1 - \frac{D_{ij}}{\max(D)}}.
#'
#' The diagonal is set to zero to follow the same convention used by
#' `riem.similarities.umap()`.
#'
#' @examples
#' similarities <- riem.similarities.isomap(
#'   iris[, 1:4],
#'   n.neighbors = 5
#' )
#' dim(similarities)
#' attr(similarities, "k.used")
#'
#' @export
riem.similarities.isomap <- function(
    data,
    n.neighbors = 3,
    metric = "euclidean",
    max.neighbors = NULL,
    verbose = FALSE
) {
  if (!requireNamespace("vegan", quietly = TRUE)) {
    stop(
      "Package 'vegan' is required for riem.similarities.isomap(). ",
      "Please install it with install.packages('vegan').",
      call. = FALSE
    )
  }
  
  data <- validate.numeric.data(data)
  X <- as.matrix(data)
  
  common <- .validate.similarity.common.parameters(
    data = X,
    n.neighbors = n.neighbors,
    metric = metric,
    allowed.metrics = .riem.dist.metrics,
    function.name = "riem.similarities.isomap",
    allow.partial.metric = TRUE
  )
  
  n <- common$n
  n.neighbors <- common$n.neighbors
  metric <- common$metric
  
  max.neighbors <- .validate.max.neighbors(
    max.neighbors = max.neighbors,
    n.neighbors = n.neighbors,
    n = n
  )
  
  .validate.logical.scalar(verbose, "verbose")
  
  D.original <- stats::dist(X, method = metric)
  
  D.iso <- NULL
  k.used <- NA_integer_
  
  for (k in seq.int(n.neighbors, max.neighbors)) {
    if (isTRUE(verbose)) {
      message("Trying k = ", k)
    }
    
    D.try <- try(
      vegan::isomapdist(
        D.original,
        k = k,
        path = "shortest",
        fragmentedOK = FALSE
      ),
      silent = TRUE
    )
    
    if (!inherits(D.try, "try-error")) {
      D.iso <- as.matrix(D.try)
      k.used <- k
      break
    }
  }
  
  if (is.null(D.iso)) {
    stop(
      "A connected Isomap graph could not be constructed even with k = ",
      max.neighbors,
      ".",
      call. = FALSE
    )
  }
  
  if (isTRUE(verbose)) {
    message("Connected Isomap graph obtained with k = ", k.used)
  }
  
  d.max <- max(D.iso, na.rm = TRUE)
  
  if (!is.finite(d.max) || d.max <= 0) {
    stop("The maximum Isomap distance is not valid.", call. = FALSE)
  }
  
  S.iso <- 1 - D.iso / d.max
  S.iso <- .clean.similarity.matrix(S.iso)
  
  attr(S.iso, "k.used") <- k.used
  attr(S.iso, "D.iso") <- D.iso
  attr(S.iso, "d.max") <- d.max
  attr(S.iso, "metric") <- metric
  attr(S.iso, "type") <- "isomap_geodesic_normalized_similarity"
  
  S.iso
}


# ============================================================
# DBSCAN similarities
# ============================================================

#' Calculate DBSCAN-Induced Similarities
#'
#' Calculates a dense matrix of similarities induced by DBSCAN clustering,
#' local density and pairwise distances.
#'
#' This function combines distance-based similarity, local density information
#' and DBSCAN cluster membership to construct a similarity matrix suitable for
#' Riemannian statistical workflows.
#'
#' @param data A numeric data frame or matrix where rows are observations and
#'   columns are variables.
#' @param n.neighbors Integer. Number of neighbors used as the default value
#'   for `minPts` when `minPts = NULL`. Defaults to `3`.
#' @param metric Character string. Distance metric passed to [stats::dist()].
#'   Supported values are `"euclidean"`, `"maximum"`, `"manhattan"`,
#'   `"canberra"`, `"binary"` and `"minkowski"`. Unambiguous substrings are
#'   allowed, following [stats::dist()]. Defaults to `"euclidean"`.
#' @param sigma Numeric or `NULL`. Scale parameter used in the distance-based
#'   similarity term. If `NULL`, the median positive pairwise distance is used.
#' @param max.neighbors `NULL` or any value. Kept only for API compatibility
#'   with other similarity functions. It is not used by DBSCAN. Defaults to
#'   `NULL`.
#' @param verbose Logical. If `TRUE`, prints information about the selected
#'   DBSCAN parameters and local densities. Defaults to `FALSE`.
#' @param eps Numeric or `NULL`. DBSCAN radius parameter. If `NULL`, it is
#'   estimated from the `eps.quantile` quantile of the `minPts` nearest-neighbor
#'   distances.
#' @param eps.quantile Numeric. Quantile used to estimate `eps` when
#'   `eps = NULL`. Defaults to `0.90`.
#' @param minPts Integer or `NULL`. Minimum number of points used by DBSCAN.
#'   If `NULL`, uses `n.neighbors`.
#' @param density.power Numeric. Exponent controlling the effect of local
#'   density on the similarity matrix. Defaults to `1`.
#' @param between.cluster.factor Numeric between `0` and `1`. Penalization
#'   factor for pairs of observations assigned to different non-noise clusters.
#'   Defaults to `0.05`.
#' @param noise.factor Numeric between `0` and `1`. Penalization factor for
#'   pairs where at least one observation is classified as noise by DBSCAN.
#'   Defaults to `0.10`.
#' @param use.only.eps.neighborhood Logical. If `TRUE`, similarities are kept
#'   only for pairs of observations that belong to the same `eps` neighborhood.
#'   Defaults to `FALSE`.
#'
#' @return A dense numeric matrix of DBSCAN-induced similarities. The returned
#'   matrix has attributes `"eps"`, `"minPts"`, `"sigma"`, `"clusters"`,
#'   `"local.density"`, `"density.scaled"`, `"dbscan.object"`, `"metric"` and
#'   `"type"`.
#'
#' @details
#' The similarity between observations is computed from three components:
#'
#' \deqn{S_{dist}(i,j) = \exp(-d_{ij} / \sigma)}
#'
#' where `d_ij` is the pairwise distance between observations `i` and `j`.
#'
#' This distance-based similarity is then multiplied by a local density factor
#' and a cluster-membership factor. Observations in the same non-noise DBSCAN
#' cluster receive no cluster penalization, observations in different clusters
#' receive the factor `between.cluster.factor`, and pairs involving DBSCAN noise
#' receive the factor `noise.factor`.
#'
#' The diagonal is set to zero to follow the same convention used by
#' `riem.similarities.umap()`.
#'
#' @examples
#' similarities <- riem.similarities.dbscan(
#'   iris[, 1:4],
#'   n.neighbors = 5
#' )
#' dim(similarities)
#' attr(similarities, "eps")
#' table(attr(similarities, "clusters"))
#'
#' @export
riem.similarities.dbscan <- function(
    data,
    n.neighbors = 3,
    metric = "euclidean",
    sigma = NULL,
    max.neighbors = NULL,
    verbose = FALSE,
    eps = NULL,
    eps.quantile = 0.90,
    minPts = NULL,
    density.power = 1,
    between.cluster.factor = 0.05,
    noise.factor = 0.10,
    use.only.eps.neighborhood = FALSE
) {
  if (!requireNamespace("dbscan", quietly = TRUE)) {
    stop(
      "Package 'dbscan' is required for riem.similarities.dbscan(). ",
      "Please install it with install.packages('dbscan').",
      call. = FALSE
    )
  }
  
  data <- validate.numeric.data(data)
  X <- as.matrix(data)
  
  common <- .validate.similarity.common.parameters(
    data = X,
    n.neighbors = n.neighbors,
    metric = metric,
    allowed.metrics = .riem.dist.metrics,
    function.name = "riem.similarities.dbscan",
    allow.partial.metric = TRUE
  )
  
  n <- common$n
  n.neighbors <- common$n.neighbors
  metric <- common$metric
  
  .validate.logical.scalar(verbose, "verbose")
  .validate.logical.scalar(
    use.only.eps.neighborhood,
    "use.only.eps.neighborhood"
  )
  
  if (!is.null(max.neighbors) && isTRUE(verbose)) {
    message("max.neighbors is kept for API compatibility and is not used by DBSCAN.")
  }
  
  if (is.null(minPts)) {
    minPts <- n.neighbors
  }
  
  minPts <- .validate.numeric.scalar(
    x = minPts,
    name = "minPts",
    lower = 2,
    integer = TRUE
  )
  
  if (minPts >= n) {
    stop("minPts must be smaller than the number of observations.", call. = FALSE)
  }
  
  eps.quantile <- .validate.numeric.scalar(
    x = eps.quantile,
    name = "eps.quantile",
    lower = 0,
    upper = 1,
    lower.strict = TRUE
  )
  
  density.power <- .validate.numeric.scalar(
    x = density.power,
    name = "density.power",
    lower = 0
  )
  
  between.cluster.factor <- .validate.numeric.scalar(
    x = between.cluster.factor,
    name = "between.cluster.factor",
    lower = 0,
    upper = 1
  )
  
  noise.factor <- .validate.numeric.scalar(
    x = noise.factor,
    name = "noise.factor",
    lower = 0,
    upper = 1
  )
  
  D.original <- stats::dist(X, method = metric)
  D <- as.matrix(D.original)
  
  if (is.null(eps)) {
    D.k <- D
    diag(D.k) <- Inf
    
    k.distances <- apply(
      D.k,
      1L,
      function(row) {
        sort(row, na.last = NA)[minPts]
      }
    )
    
    if (any(!is.finite(k.distances))) {
      stop(
        "eps could not be estimated because some nearest-neighbor distances ",
        "are not finite.",
        call. = FALSE
      )
    }
    
    eps <- as.numeric(
      stats::quantile(
        k.distances,
        probs = eps.quantile,
        na.rm = TRUE
      )
    )
    
    if (isTRUE(verbose)) {
      message("Automatically selected eps: ", signif(eps, 6))
      message("minPts: ", minPts)
    }
  }
  
  eps <- .validate.numeric.scalar(
    x = eps,
    name = "eps",
    lower = 0,
    lower.strict = TRUE
  )
  
  db <- dbscan::dbscan(
    D.original,
    eps = eps,
    minPts = minPts
  )
  
  clusters <- db$cluster
  
  if (isTRUE(verbose)) {
    message("Clusters found by DBSCAN:")
    print(table(clusters))
    message("Note: cluster 0 corresponds to noise.")
  }
  
  nn <- dbscan::frNN(
    D.original,
    eps = eps,
    sort = FALSE
  )
  
  local.density <- vapply(
    seq_len(n),
    function(i) {
      ids <- nn$id[[i]]
      ids <- ids[ids != i]
      length(ids) + 1
    },
    numeric(1)
  )
  
  density.scaled <- local.density / max(local.density)
  
  if (isTRUE(verbose)) {
    message("Summary of local densities:")
    print(summary(local.density))
  }
  
  if (is.null(sigma)) {
    positive.distances <- D[upper.tri(D) & D > 0]
    
    if (length(positive.distances) == 0L) {
      stop(
        "sigma could not be estimated because all pairwise distances are zero.",
        call. = FALSE
      )
    }
    
    sigma <- stats::median(positive.distances, na.rm = TRUE)
  }
  
  sigma <- .validate.numeric.scalar(
    x = sigma,
    name = "sigma",
    lower = 0,
    lower.strict = TRUE
  )
  
  if (isTRUE(verbose)) {
    message("sigma used: ", signif(sigma, 6))
  }
  
  S.dist <- exp(-D / sigma)
  
  density.factor <- outer(
    density.scaled,
    density.scaled,
    function(a, b) {
      (sqrt(a * b))^density.power
    }
  )
  
  same.cluster <- outer(clusters, clusters, "==")
  both.nonnoise <- outer(clusters > 0, clusters > 0, "&")
  
  cluster.factor <- matrix(
    between.cluster.factor,
    nrow = n,
    ncol = n
  )
  
  cluster.factor[same.cluster & both.nonnoise] <- 1
  cluster.factor[!both.nonnoise] <- noise.factor
  
  S.dbscan <- S.dist * density.factor * cluster.factor
  
  if (isTRUE(use.only.eps.neighborhood)) {
    A.eps <- matrix(0, nrow = n, ncol = n)
    
    for (i in seq_len(n)) {
      ids <- nn$id[[i]]
      ids <- ids[ids != i]
      
      if (length(ids) > 0L) {
        A.eps[i, ids] <- 1
      }
    }
    
    A.eps <- pmax(A.eps, t(A.eps))
    
    S.dbscan <- S.dbscan * A.eps
  }
  
  S.dbscan <- .clean.similarity.matrix(S.dbscan)
  
  attr(S.dbscan, "eps") <- eps
  attr(S.dbscan, "minPts") <- minPts
  attr(S.dbscan, "sigma") <- sigma
  attr(S.dbscan, "clusters") <- clusters
  attr(S.dbscan, "local.density") <- local.density
  attr(S.dbscan, "density.scaled") <- density.scaled
  attr(S.dbscan, "dbscan.object") <- db
  attr(S.dbscan, "metric") <- metric
  attr(S.dbscan, "type") <- "dbscan_density_cluster_similarity"
  
  S.dbscan
}