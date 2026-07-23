# regression.R
# Riemannian regression utilities for riemannianStats

# ============================================================
# Internal helpers
# ============================================================

.validate.riem.lm.object <- function(object) {
  if (!inherits(object, "riem.lm")) {
    stop("object must be of class 'riem.lm'.", call. = FALSE)
  }
  
  invisible(TRUE)
}


.riem.solve.normal.system <- function(A, b, tol) {
  condition.value <- tryCatch(
    rcond(A),
    error = function(e) NA_real_
  )
  
  if (is.finite(condition.value) && condition.value >= tol) {
    beta <- solve(A, b)
    
    return(
      list(
        beta = beta,
        solver = "solve",
        rank = ncol(A),
        condition = condition.value
      )
    )
  }
  
  warning(
    "The matrix X_c^t W^2 X_c is close to singular. ",
    "A singular value decomposition solution will be used.",
    call. = FALSE
  )
  
  sv <- svd(A)
  
  if (length(sv$d) == 0L || max(sv$d) <= 0) {
    stop(
      "The coefficient system could not be solved because all singular values are zero.",
      call. = FALSE
    )
  }
  
  cutoff <- tol * max(sv$d)
  rank <- sum(sv$d > cutoff)
  
  d.inv <- ifelse(sv$d > cutoff, 1 / sv$d, 0)
  
  z <- as.vector(t(sv$u) %*% b)
  beta <- sv$v %*% (d.inv * z)
  
  list(
    beta = beta,
    solver = "svd",
    rank = rank,
    condition = condition.value
  )
}


# ============================================================
# Main function
# ============================================================

#' Riemannian Linear Regression
#'
#' Fits a Riemannian linear regression model using a similarity matrix induced
#' by UMAP, Isomap or DBSCAN.
#'
#' @param formula An object of class [stats::formula()] describing the model,
#'   with the numeric response on the left of `~` and the explanatory variables
#'   on the right. Alternatively, a numeric data frame or matrix can be supplied
#'   here for compatibility with the former positional interface.
#' @param data A data frame containing the variables referenced in `formula`.
#'   With the former interface, it can instead be the numeric matrix of
#'   explanatory variables when `formula = NULL`.
#' @param y Numeric response vector used only by the former `data` and `y`
#'   interface. Its length must equal the number of rows in `data`.
#' @param na.action A function that indicates what should happen when the model
#'   data contain missing values. Defaults to [stats::na.omit()].
#' @param similarities Character string. Similarity method used to construct
#'   the Riemannian structure. Must be one of `"umap"`, `"isomap"` or
#'   `"dbscan"`. Defaults to `"umap"`.
#' @param n.neighbors Integer. Number of neighbors used to construct the local
#'   similarity structure. Defaults to `3`.
#' @param min.dist Numeric or `NULL`. Kept for API compatibility with UMAP
#'   workflows and passed to [riem.similarities.umap()]. Defaults to `NULL`.
#' @param metric Character string. Distance metric passed to the selected
#'   similarity function. Defaults to `"euclidean"`.
#' @param tol Numeric. Tolerance used to detect near-singular systems.
#'   Defaults to `1e-10`.
#' @param verbose Logical. If `TRUE`, prints progress information from the
#'   selected similarity method. Defaults to `FALSE`.
#' @param max.neighbors Integer or `NULL`. Maximum number of neighbors to try
#'   when `similarities = "isomap"`. For other methods, it is kept only for API
#'   compatibility and is not used. Defaults to `NULL`.
#' @param sigma Numeric or `NULL`. Scale parameter used when
#'   `similarities = "dbscan"`. If `NULL`, it is estimated internally.
#' @param eps Numeric or `NULL`. DBSCAN radius parameter used when
#'   `similarities = "dbscan"`. If `NULL`, it is estimated internally.
#' @param eps.quantile Numeric. Quantile used to estimate `eps` when
#'   `similarities = "dbscan"` and `eps = NULL`. Defaults to `0.90`.
#' @param minPts Integer or `NULL`. Minimum number of points used by DBSCAN
#'   when `similarities = "dbscan"`. If `NULL`, uses `n.neighbors`.
#' @param density.power Numeric. Exponent controlling the local density effect
#'   when `similarities = "dbscan"`. Defaults to `1`.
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
#' @return An object of class `"riem.lm"`, which is a list containing:
#' \itemize{
#'   \item `beta.R`: Riemannian regression coefficients.
#'   \item `yhat.R`: fitted values in the Riemannian transformed scale.
#'   \item `y.R`: response vector in the Riemannian transformed scale.
#'   \item `residuals.R`: residuals in the Riemannian transformed scale.
#'   \item `R2.R`: Riemannian coefficient of determination.
#'   \item `lambda`: index of the Riemannian mean observation.
#'   \item `x.lambda`: explanatory variables at the Riemannian center.
#'   \item `y.lambda`: response value at the Riemannian center.
#'   \item `weights`: Riemannian weights derived from `rho`.
#'   \item `similarities`: similarity matrix.
#'   \item `rho`: Riemannian dissimilarity matrix.
#'   \item `distance.matrix`: Riemannian distance matrix.
#' }
#'
#' @details
#' The function first constructs a similarity matrix using one of
#' [riem.similarities.umap()], [riem.similarities.isomap()] or
#' [riem.similarities.dbscan()]. Then, it computes the corresponding
#' Riemannian dissimilarity matrix with [riem.rho()], obtains Riemannian
#' differences with [riem.diff()], and selects the Riemannian mean index using
#' [riem.mean.index()].
#'
#' The regression is fitted after centering the explanatory variables and
#' response around the Riemannian center and weighting the centered data using
#' the Riemannian weights.
#'
#' @examples
#' model <- riem.lm(
#'   Sepal.Length ~ Sepal.Width + Petal.Length + Petal.Width,
#'   data = iris,
#'   similarities = "umap",
#'   n.neighbors = 5
#' )
#'
#' model
#' coef(model)
#' summary(model)
#'
#' original <- riem.original.scale(model)
#' head(original$table)
#'
#' @export
riem.lm <- function(
    formula = NULL,
    data = NULL,
    y = NULL,
    na.action = stats::na.omit,
    similarities = c("umap", "isomap", "dbscan"),
    n.neighbors = 3,
    min.dist = NULL,
    metric = "euclidean",
    tol = 1e-10,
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
  call <- match.call()
  similarities <- match.arg(similarities)
  
  model.frame.object <- NULL
  terms.object <- NULL
  formula.used <- NULL
  
  if (inherits(formula, "formula")) {
    model.frame.object <- stats::model.frame(
      formula = formula,
      data = data,
      na.action = na.action,
      drop.unused.levels = TRUE
    )
    
    terms.object <- stats::terms(model.frame.object)
    y <- stats::model.response(model.frame.object)
    X <- stats::model.matrix(
      object = terms.object,
      data = model.frame.object
    )
    
    intercept.column <- match("(Intercept)", colnames(X))
    
    if (!is.na(intercept.column)) {
      X <- X[, -intercept.column, drop = FALSE]
    }
    
    if (ncol(X) == 0L) {
      stop(
        "The formula must contain at least one explanatory variable.",
        call. = FALSE
      )
    }
    
    formula.used <- formula
  } else {
    # Compatibility with riem.lm(data = X, y = y).
    if (is.null(formula)) {
      if (is.null(data) || is.null(y)) {
        stop(
          "Provide either a formula and data, or numeric data and y.",
          call. = FALSE
        )
      }
      
      X <- data
    } else {
      # Compatibility with the former positional call riem.lm(X, y).
      if (!is.null(y)) {
        stop(
          "formula must be an R formula, for example y ~ x1 + x2.",
          call. = FALSE
        )
      }
      
      X <- formula
      y <- data
    }
    
    X <- validate.numeric.data(X)
    X <- as.matrix(X)
  }
  
  X <- validate.numeric.data(X)
  X <- as.matrix(X)
  
  if (is.null(colnames(X))) {
    colnames(X) <- paste0("X", seq_len(ncol(X)))
  }
  
  if (is.null(rownames(X))) {
    rownames(X) <- seq_len(nrow(X))
  }
  
  if (is.data.frame(y) || is.matrix(y)) {
    if (NCOL(y) != 1L) {
      stop("y must be a numeric vector or a one-column object.", call. = FALSE)
    }
    
    y <- y[, 1L]
  }
  
  if (!is.numeric(y)) {
    stop("y must be numeric.", call. = FALSE)
  }
  
  y <- as.numeric(y)
  
  if (length(y) != nrow(X)) {
    stop(
      "The response length must match the number of rows in the model matrix.",
      call. = FALSE
    )
  }
  
  if (any(!is.finite(y))) {
    stop("y must contain only finite numeric values.", call. = FALSE)
  }
  
  tol <- .validate.numeric.scalar(
    x = tol,
    name = "tol",
    lower = 0,
    lower.strict = TRUE
  )
  
  .validate.logical.scalar(verbose, "verbose")
  
  n <- nrow(X)
  data.analysis <- X
  
  if (isTRUE(verbose)) {
    message("Fitting Riemannian linear regression.")
    message("Similarity method: ", similarities)
  }
  
  S <- switch(
    similarities,
    umap = riem.similarities.umap(
      data = data.analysis,
      n.neighbors = n.neighbors,
      min.dist = min.dist,
      metric = metric,
      sparse = FALSE,
      verbose = verbose
    ),
    isomap = riem.similarities.isomap(
      data = data.analysis,
      n.neighbors = n.neighbors,
      metric = metric,
      max.neighbors = max.neighbors,
      verbose = verbose
    ),
    dbscan = riem.similarities.dbscan(
      data = data.analysis,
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
  
  S <- as.matrix(S)
  
  if (nrow(S) != n || ncol(S) != n) {
    stop(
      "The similarity matrix must have dimensions n x n, where n is the number of observations.",
      call. = FALSE
    )
  }
  
  rho <- riem.rho(S)
  rho <- as.matrix(rho)
  
  riemannian.diff <- riem.diff(
    data = data.analysis,
    rho = rho
  )
  
  distance.matrix <- riem.dist(riemannian.diff)
  
  lambda <- riem.mean.index(distance.matrix)
  
  if (
    length(lambda) != 1L ||
    is.na(lambda) ||
    lambda < 1L ||
    lambda > n
  ) {
    stop("riem.mean.index() did not return a valid observation index.", call. = FALSE)
  }
  
  lambda <- as.integer(lambda)
  
  x.lambda <- X[lambda, , drop = TRUE]
  names(x.lambda) <- colnames(X)
  
  y.lambda <- y[lambda]
  
  X.c.lambda <- sweep(X, 2L, x.lambda, "-")
  y.c.lambda <- y - y.lambda
  
  w <- as.numeric(rho[, lambda])
  
  if (length(w) != n || any(!is.finite(w))) {
    stop("The Riemannian weights derived from rho are not valid.", call. = FALSE)
  }
  
  W <- diag(w, nrow = n, ncol = n)
  
  X.R <- X.c.lambda * w
  y.R <- as.vector(y.c.lambda * w)
  
  colnames(X.R) <- colnames(X)
  rownames(X.R) <- rownames(X)
  
  A <- crossprod(X.R)
  b <- crossprod(X.R, y.R)
  
  solution <- .riem.solve.normal.system(
    A = A,
    b = b,
    tol = tol
  )
  
  beta.R <- as.vector(solution$beta)
  names(beta.R) <- colnames(X)
  
  intercept.R <- as.numeric(
    y.lambda - sum(x.lambda * beta.R)
  )
  
  yhat.R <- as.vector(X.R %*% beta.R)
  residuals.R <- y.R - yhat.R
  
  SSE.R <- sum(residuals.R^2)
  SST.R <- sum(y.R^2)
  
  if (SST.R <= .Machine$double.eps) {
    R2.R <- NA_real_
    
    warning(
      "R2.R could not be computed because SST.R is approximately zero.",
      call. = FALSE
    )
  } else {
    R2.R <- 1 - SSE.R / SST.R
  }
  
  result <- list(
    call = call,
    formula = formula.used,
    terms = terms.object,
    model = model.frame.object,
    na.action = if (!is.null(model.frame.object)) {
      attr(model.frame.object, "na.action")
    } else {
      NULL
    },
    X = X,
    y = y,
    intercept.R = intercept.R,
    beta.R = beta.R,
    yhat.R = yhat.R,
    y.R = y.R,
    residuals.R = residuals.R,
    R2.R = R2.R,
    SSE.R = SSE.R,
    SST.R = SST.R,
    lambda = lambda,
    x.lambda = x.lambda,
    y.lambda = y.lambda,
    weights = w,
    W = W,
    X.c.lambda = X.c.lambda,
    y.c.lambda = y.c.lambda,
    X.R = X.R,
    similarities = S,
    rho = rho,
    riemannian.diff = riemannian.diff,
    distance.matrix = distance.matrix,
    similarities.method = similarities,
    similarities.attributes = attributes(S),
    n.neighbors = n.neighbors,
    min.dist = min.dist,
    metric = metric,
    tol = tol,
    solver = solution$solver,
    rank = solution$rank,
    condition = solution$condition
  )
  
  class(result) <- "riem.lm"
  
  result
}


# ============================================================
# Original scale
# ============================================================

#' Convert a Riemannian Regression Fit to the Original Scale
#'
#' Converts fitted values and residuals from a Riemannian regression model back
#' to the original response scale.
#'
#' @param object An object of class `"riem.lm"`.
#'
#' @return A list containing original response values, fitted values,
#' residuals, original-scale sums of squares, original-scale coefficients of
#' determination and a data frame with observation-level results.
#'
#' @details
#' The fitted values stored in a `"riem.lm"` object are computed in the
#' Riemannian transformed scale. This function reconstructs fitted values in
#' the original response scale using the Riemannian center.
#'
#' @examples
#' model <- riem.lm(
#'   data = iris[, 1:4],
#'   y = iris$Sepal.Length,
#'   similarities = "umap",
#'   n.neighbors = 5
#' )
#'
#' original <- riem.original.scale(model)
#' head(original$table)
#'
#' @export
riem.original.scale <- function(object) {
  .validate.riem.lm.object(object)
  
  required <- c(
    "beta.R",
    "X.c.lambda",
    "y.c.lambda",
    "y.lambda",
    "weights"
  )
  
  missing <- required[!required %in% names(object)]
  
  if (length(missing) > 0L) {
    stop(
      "The object does not contain the following required elements: ",
      paste(missing, collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  
  y.original <- as.numeric(object$y.lambda + object$y.c.lambda)
  
  yhat.c.lambda <- as.vector(object$X.c.lambda %*% object$beta.R)
  
  yhat.original <- as.numeric(object$y.lambda + yhat.c.lambda)
  
  residuals.original <- y.original - yhat.original
  
  SSE.original <- sum(residuals.original^2)
  
  SST.original.mean <- sum((y.original - mean(y.original))^2)
  
  if (SST.original.mean <= .Machine$double.eps) {
    R2.original.mean <- NA_real_
  } else {
    R2.original.mean <- 1 - SSE.original / SST.original.mean
  }
  
  SST.original.center <- sum((y.original - object$y.lambda)^2)
  
  if (SST.original.center <= .Machine$double.eps) {
    R2.original.center <- NA_real_
  } else {
    R2.original.center <- 1 - SSE.original / SST.original.center
  }
  
  table <- data.frame(
    y.original = y.original,
    yhat.original = yhat.original,
    residual.original = residuals.original,
    y.c.lambda = object$y.c.lambda,
    yhat.c.lambda = yhat.c.lambda,
    weight = object$weights
  )
  
  result <- list(
    y.original = y.original,
    yhat.original = yhat.original,
    yhat.c.lambda = yhat.c.lambda,
    residuals.original = residuals.original,
    SSE.original = SSE.original,
    SST.original.mean = SST.original.mean,
    SST.original.center = SST.original.center,
    R2.original.mean = R2.original.mean,
    R2.original.center = R2.original.center,
    table = table
  )
  
  result
}


# ============================================================
# S3 methods
# ============================================================

#' Print a Riemannian Linear Regression Model
#'
#' @param x An object of class `"riem.lm"`.
#' @param ... Additional arguments passed to or from other methods.
#'
#' @return Invisibly returns `x`.
#'
#' @export
print.riem.lm <- function(x, ...) {
  .validate.riem.lm.object(x)
  
  cat("Riemannian Linear Regression\n")
  cat("-----------------------------\n")
  cat("Similarity method:", x$similarities.method, "\n")
  cat("Riemannian center index lambda:", x$lambda, "\n")
  cat("Riemannian center y.lambda:", x$y.lambda, "\n")
  cat("Riemannian R-squared:", round(x$R2.R, 6), "\n")
  cat("Solver:", x$solver, "\n\n")
  
  cat("Riemannian coefficients:\n")
  print(round(x$beta.R, 6))
  
  invisible(x)
}


#' Summarize a Riemannian Linear Regression Model
#'
#' @param object An object of class `"riem.lm"`.
#' @param ... Additional arguments passed to or from other methods.
#'
#' @return An object of class `"summary.riem.lm"`.
#'
#' @method summary riem.lm
#' @export
summary.riem.lm <- function(object, ...) {
  .validate.riem.lm.object(object)
  
  original <- riem.original.scale(object)
  
  coefficients <- data.frame(
    Estimate = object$beta.R
  )
  
  result <- list(
    call = object$call,
    coefficients = coefficients,
    similarities.method = object$similarities.method,
    n.neighbors = object$n.neighbors,
    metric = object$metric,
    lambda = object$lambda,
    y.lambda = object$y.lambda,
    R2.R = object$R2.R,
    SSE.R = object$SSE.R,
    SST.R = object$SST.R,
    R2.original.mean = original$R2.original.mean,
    R2.original.center = original$R2.original.center,
    SSE.original = original$SSE.original,
    solver = object$solver,
    rank = object$rank,
    condition = object$condition,
    similarities.attributes = object$similarities.attributes
  )
  
  class(result) <- "summary.riem.lm"
  
  result
}


#' Print a Summary of a Riemannian Linear Regression Model
#'
#' @param x An object of class `"summary.riem.lm"`.
#' @param ... Additional arguments passed to or from other methods.
#'
#' @return Invisibly returns `x`.
#'
#' @export
print.summary.riem.lm <- function(x, ...) {
  cat("Summary of Riemannian Linear Regression\n")
  cat("---------------------------------------\n\n")
  
  cat("Call:\n")
  print(x$call)
  cat("\n")
  
  cat("Similarity method:", x$similarities.method, "\n")
  cat("Metric:", x$metric, "\n")
  cat("n.neighbors:", x$n.neighbors, "\n")
  cat("Riemannian center index lambda:", x$lambda, "\n")
  cat("Riemannian center y.lambda:", x$y.lambda, "\n")
  cat("Solver:", x$solver, "\n")
  cat("Rank:", x$rank, "\n")
  cat("Condition estimate:", signif(x$condition, 6), "\n\n")
  
  cat("Coefficients:\n")
  print(round(x$coefficients, 6))
  cat("\n")
  
  cat("Riemannian scale:\n")
  cat("  R-squared:", round(x$R2.R, 6), "\n")
  cat("  SSE:", round(x$SSE.R, 6), "\n")
  cat("  SST:", round(x$SST.R, 6), "\n\n")
  
  cat("Original scale:\n")
  cat("  R-squared using mean(y):", round(x$R2.original.mean, 6), "\n")
  cat("  R-squared using y.lambda:", round(x$R2.original.center, 6), "\n")
  cat("  SSE:", round(x$SSE.original, 6), "\n")
  
  invisible(x)
}


# =========================================
# Método S3 extras, no los veo necesarios 
# =========================================

#' Extract Riemannian Regression Coefficients
#'
#' @param object An object of class `"riem.lm"`.
#' @param ... Additional arguments passed to or from other methods.
#'
#' @return A named numeric vector of coefficients.
#'
#' @method coef riem.lm
#' @export
coef.riem.lm <- function(object, ...) {
  .validate.riem.lm.object(object)
  
  object$beta.R
}


#' Extract Riemannian Fitted Values
#'
#' @param object An object of class `"riem.lm"`.
#' @param ... Additional arguments passed to or from other methods.
#'
#' @return A numeric vector of fitted values in the Riemannian transformed
#'   scale.
#'
#' @method fitted riem.lm
#' @export
fitted.riem.lm <- function(object, ...) {
  .validate.riem.lm.object(object)
  
  object$yhat.R
}


#' Extract Riemannian Residuals
#'
#' @param object An object of class `"riem.lm"`.
#' @param ... Additional arguments passed to or from other methods.
#'
#' @return A numeric vector of residuals in the Riemannian transformed scale.
#'
#' @method residuals riem.lm
#' @export
residuals.riem.lm <- function(object, ...) {
  .validate.riem.lm.object(object)
  
  object$residuals.R
}