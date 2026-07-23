# visualization.R
# Visualization functions for riemannianStats

#' @importFrom rlang .data
NULL

# ============================================================
# Internal helpers
# ============================================================
.visualization.title <- function(title, default.title, explained.inertia) {
  inertia.text <- sprintf("(Explained Inertia: %.2f%%)", explained.inertia)
  
  if (!is.null(title) && nzchar(title)) {
    paste0(title, "\n", default.title, " ", inertia.text)
  } else {
    paste0(default.title, " ", inertia.text)
  }
}


.validate.components.for.plot <- function(components, min.cols = 2) {
  components <- as.matrix(components)
  
  if (!is.numeric(components)) {
    stop("components must be numeric.", call. = FALSE)
  }
  
  if (ncol(components) < min.cols) {
    stop(
      "The components matrix must have at least ",
      min.cols,
      " columns.",
      call. = FALSE
    )
  }
  
  components
}


.validate.plot.data.frame <- function(data) {
  if (!is.data.frame(data)) {
    data <- as.data.frame(data)
  }
  
  data
}


.validate.columns <- function(data, columns) {
  missing.cols <- setdiff(columns, colnames(data))
  
  if (length(missing.cols) > 0) {
    stop(
      "The following columns were not found in data: ",
      paste(missing.cols, collapse = ", "),
      call. = FALSE
    )
  }
  
  invisible(TRUE)
}


.get.row.labels <- function(data) {
  labels <- rownames(data)
  
  if (is.null(labels) || any(labels == "")) {
    labels <- as.character(seq_len(nrow(data)))
  }
  
  labels
}

# ============================================================
# riem.plot S3 interface
# ============================================================
#' Plot Riemannian PCA Results
#'
#' Plots individuals or variables from a Riemannian PCA object or from manually
#' supplied coordinates.
#'
#' @param data A `"riem.pca"` object or a numeric data frame/matrix used by the
#'   default plotting method.
#' @param ... Additional arguments passed to methods.
#'
#' @return A plot.
#'
#' @export
riem.plot <- function(data, ...) {
  UseMethod("riem.plot", data)
}
#' Plot Riemannian PCA Results
#'
#' @param data An object of class `"riem.pca"`.
#' @param choix Character string. Must be one of `"ind"` or `"var"`.
#' @param axes Integer vector of length 2 indicating the dimensions to plot.
#'   If `NULL`, uses `data$axes`.
#' @param title Character string. Plot title.
#' @param ... Additional arguments passed to [riem.plot.default()].
#'
#' @return A plot.
#'
#' @export
riem.plot.riem.pca <- function(
    data,
    choix = c("ind", "var"),
    axes = NULL,
    title = NULL,
    ...
) {
  choix <- match.arg(choix)
  
  if (is.null(axes)) {
    axes <- data$axes
  }
  
  if (is.null(axes)) {
    axes <- c(1, 2)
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
  
  if (any(axes > ncol(data$ind$coord))) {
    stop(
      "The selected axes are not available in data$ind$coord.",
      call. = FALSE
    )
  }
  
  if (any(axes > ncol(data$var$coord))) {
    stop(
      "The selected axes are not available in data$var$coord.",
      call. = FALSE
    )
  }
  
  explained.inertia <- sum(data$eig[axes, "percentage of variance"])
  
  if (choix == "ind") {
    components <- data$ind$coord[, axes, drop = FALSE]
    
    return(
      riem.plot.default(
        data = data$data,
        choix = "ind",
        components = components,
        explained.inertia = explained.inertia,
        title = title,
        ...
      )
    )
  }
  
  correlations <- data$var$coord[, axes, drop = FALSE]
  
  riem.plot.default(
    data = data$data,
    choix = "var",
    correlations = correlations,
    explained.inertia = explained.inertia,
    title = title,
    ...
  )
}
#' Default Method for Riemannian PCA Plots
#'
#' @param data A numeric data frame or matrix.
#' @param choix Character string. Must be one of `"ind"` or `"var"`.
#' @param components Coordinates of the individuals.
#' @param correlations Coordinates or correlations of the variables.
#' @param clusters Optional vector of cluster labels used to color individuals.
#' @param explained.inertia Percentage of explained inertia for the plotted axes.
#' @param title Character string. Plot title.
#' @param ... Additional arguments.
#'
#' @return A plot.
#'
#' @examples
#' data <- iris[, 1:4]
#' components <- prcomp(data, scale. = TRUE)$x
#' correlations <- cor(data, components[, 1:2])
#'
#' riem.plot(
#'   data = data,
#'   choix = "ind",
#'   components = components
#' )
#'
#' riem.plot(
#'   data = data,
#'   choix = "var",
#'   correlations = correlations
#' )
#'
#' @export
riem.plot.default <- function(
    data,
    choix = c("ind", "var"),
    components = NULL,
    correlations = NULL,
    clusters = NULL,
    explained.inertia = 0,
    title = "",
    ...
) {
  choix <- match.arg(choix)
  
  if (choix == "ind") {
    if (is.null(components)) {
      stop(
        "components must be provided when choix = 'ind'.",
        call. = FALSE
      )
    }
    
    return(
      .riem.plot.principal.plane(
        data = data,
        components = components,
        clusters = clusters,
        explained.inertia = explained.inertia,
        title = title,
        ...
      )
    )
  }
  
  if (choix == "var") {
    if (is.null(correlations)) {
      stop(
        "correlations must be provided when choix = 'var'.",
        call. = FALSE
      )
    }
    
    return(
      .riem.plot.correlation.circle(
        data = data,
        correlations = correlations,
        explained.inertia = explained.inertia,
        title = title,
        ...
      )
    )
  }
}

# ============================================================
# Helpers for riem.plot
# ============================================================
#' Plot a Correlation Circle
#'
#' Generates a correlation circle for the first two components. This plot is
#' useful for visualizing the relationship between the original variables and
#' the reduced component space.
#'
#' @param data A data frame containing the original variables. Column names are
#'   used as labels for the arrows.
#' @param correlations A matrix or data frame with at least two columns.
#' @param explained.inertia Numeric percentage of inertia explained by the
#'   plotted components. Defaults to `0`.
#' @param title Optional character string added above the default title.
#' @param scale Numeric scaling factor for the arrows. Defaults to `1`.
#' @param draw.circle Logical. If `TRUE`, draws a reference circle. Defaults to
#'   `TRUE`.
#' @param label.size Numeric size of variable labels. Defaults to `3`.
#' @param arrow.size Numeric line width for arrows. Defaults to `0.4`.
#'
#' @return A `ggplot` object.
#'
#' @noRd
.riem.plot.correlation.circle <- function(
    data,
    correlations,
    explained.inertia = 0,
    title = "",
    scale = 1,
    draw.circle = TRUE,
    label.size = 3,
    arrow.size = 0.4,
    var.color = "red"
) {
  data <- .validate.plot.data.frame(data)
  correlations <- as.data.frame(correlations)
  
  if (ncol(correlations) < 2) {
    stop("correlations must have at least two columns.", call. = FALSE)
  }
  
  if (nrow(correlations) > ncol(data)) {
    stop(
      "The number of rows in correlations cannot be greater than the number ",
      "of columns in data.",
      call. = FALSE
    )
  }
  
  variable.labels <- colnames(data)[seq_len(nrow(correlations))]
  
  plot.data <- data.frame(
    x = 0,
    y = 0,
    xend = correlations[[1]] * scale,
    yend = correlations[[2]] * scale,
    label = variable.labels
  )
  
  full.title <- .visualization.title(
    title = title,
    default.title = "Correlation Circle",
    explained.inertia = explained.inertia
  )
  
  p <- ggplot2::ggplot()
  
  if (isTRUE(draw.circle)) {
    theta <- seq(0, 2 * pi, length.out = 300)
    circle.data <- data.frame(
      x = 1.05 * cos(theta),
      y = 1.05 * sin(theta)
    )
    
    p <- p +
      ggplot2::geom_path(
        data = circle.data,
        ggplot2::aes(x = .data[["x"]], y = .data[["y"]]),
        linewidth = 0.5
      )
  }
  
  p +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed") +
    ggplot2::geom_segment(
      data = plot.data,
      ggplot2::aes(
        x = .data[["x"]],
        y = .data[["y"]],
        xend = .data[["xend"]],
        yend = .data[["yend"]]
      ),
      arrow = grid::arrow(length = grid::unit(0.15, "cm")),
      linewidth = arrow.size,
      alpha = 0.7,
      color = var.color
    ) +
    ggrepel::geom_text_repel(
      data = plot.data,
      ggplot2::aes(
        x = .data[["xend"]],
        y = .data[["yend"]],
        label = .data[["label"]]
      ),
      size = label.size,
      color = var.color
    ) +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = full.title,
      x = "Component 1",
      y = "Component 2"
    ) +
    ggplot2::theme_minimal()
}
#' Plot the Principal Plane whith ggplot2
#'
#' Generates a two-dimensional principal plane from a component matrix using
#' the first two components as coordinates. Points can optionally be colored
#' according to cluster labels.
#'
#' @param data A data frame containing the original data. Row names are used as
#'   point labels.
#' @param components A matrix or data frame containing at least two components.
#' @param clusters Optional vector of cluster labels aligned with rows of
#'   `data`. If `NULL`, points are plotted without cluster colors.
#' @param explained.inertia Numeric percentage of inertia explained by the
#'   plotted components. Defaults to `0`.
#' @param title Optional character string added above the default title.
#' @param point.size Numeric size of the points. Defaults to `2`.
#' @param alpha Numeric transparency value between 0 and 1. Defaults to `1`.
#' @param show.labels Logical. If `TRUE`, displays row labels. Defaults to
#'   `TRUE`.
#' @param label.size Numeric size of point labels. Defaults to `3`.
#'
#' @return A `ggplot` object.
#'
#' @examples
#' data <- iris[, 1:4]
#' components <- prcomp(data, scale. = TRUE)$x
#'
#' .riem.plot.principal.plane(data, components)
#'
#' .riem.plot.principal.plane(
#'   data = data,
#'   components = components,
#'   clusters = iris$Species
#' )
#'
#' @noRd
.riem.plot.principal.plane_ggplot2 <- function(
    data,
    components,
    clusters = NULL,
    explained.inertia = 0,
    title = "",
    point.size = 2,
    alpha = 1,
    show.labels = TRUE,
    label.size = 3
) {
  data <- .validate.plot.data.frame(data)
  components <- .validate.components.for.plot(components, min.cols = 2)
  
  if (nrow(data) != nrow(components)) {
    stop("data and components must have the same number of rows.", call. = FALSE)
  }
  
  has.clusters <- !is.null(clusters)
  
  if (has.clusters) {
    clusters <- validate.clusters(clusters, n = nrow(data))
    n.clusters <- length(levels(clusters))
    palette <- get.adaptive.palette(n.clusters)
    
    plot.data <- data.frame(
      Component.1 = components[, 1],
      Component.2 = components[, 2],
      cluster = clusters,
      label = .get.row.labels(data)
    )
    
    default.title <- "Principal Plane With Clusters"
  } else {
    plot.data <- data.frame(
      Component.1 = components[, 1],
      Component.2 = components[, 2],
      label = .get.row.labels(data)
    )
    
    default.title <- "Principal Plane"
  }
  
  full.title <- .visualization.title(
    title = title,
    default.title = default.title,
    explained.inertia = explained.inertia
  )
  
  if (has.clusters) {
    p <- ggplot2::ggplot(
      plot.data,
      ggplot2::aes(
        x = .data[["Component.1"]],
        y = .data[["Component.2"]],
        color = .data[["cluster"]]
      )
    ) +
      ggplot2::geom_point(size = point.size, alpha = alpha) +
      ggplot2::scale_color_manual(values = palette) +
      ggplot2::labs(
        title = full.title,
        x = "Component 1",
        y = "Component 2",
        color = "Clusters"
      )
  } else {
    p <- ggplot2::ggplot(
      plot.data,
      ggplot2::aes(
        x = .data[["Component.1"]],
        y = .data[["Component.2"]]
      )
    ) +
      ggplot2::geom_point(
        color = "gray40",
        size = point.size,
        alpha = alpha
      ) +
      ggplot2::labs(
        title = full.title,
        x = "Component 1",
        y = "Component 2"
      )
  }
  
  p <- p +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed") +
    ggplot2::theme_minimal()
  
  if (isTRUE(show.labels)) {
    if (has.clusters) {
      p <- p +
        ggrepel::geom_text_repel(
          ggplot2::aes(label = .data[["label"]]),
          size = label.size,
          show.legend = FALSE
        )
    } else {
      p <- p +
        ggrepel::geom_text_repel(
          ggplot2::aes(label = .data[["label"]]),
          size = label.size
        )
    }
  }
  
  p
}
#' Plot the Riemannian Principal Plane whit plotly
#'
#' Generates a two-dimensional principal plane using the first two Riemannian
#' components. Individuals are represented as points and, optionally, can be
#' colored according to cluster labels.
#'
#' If `interactive = TRUE`, the static `ggplot2` object is converted into an
#' interactive `plotly` object. In that case, hovering over each point displays
#' information about the individual, its cluster when available, and its
#' coordinates on the first two components.
#'
#' @param data A data frame containing the original observations. Row names are
#'   used as individual labels.
#' @param components A matrix or data frame containing at least two Riemannian
#'   components. The first two columns are used to construct the principal plane.
#' @param clusters Optional vector of cluster labels. If provided, individuals
#'   are colored according to the cluster they belong to.
#' @param explained.inertia Numeric percentage of inertia explained by the
#'   plotted components. Defaults to `0`.
#' @param title Optional character string added above the default title.
#' @param point.size Numeric size of the points. Defaults to `2`.
#' @param alpha Numeric transparency value between 0 and 1. Defaults to `1`.
#' @param show.labels Logical. If `TRUE`, displays individual labels on the
#'   plot. Defaults to `TRUE`.
#' @param label.size Numeric size of the individual labels. Defaults to `3`.
#' @param interactive Logical. If `TRUE`, returns an interactive `plotly` plot.
#'   If `FALSE`, returns a static `ggplot2` plot. Defaults to `FALSE`.
#' @param ... Additional arguments, currently unused.
#'
#' @return If `interactive = FALSE`, a `ggplot` object. If
#'   `interactive = TRUE`, a `plotly` object.
#'
#' @examples
#' # Static plot
#' .riem.plot.principal.plane(
#'   data = data.analysis,
#'   components = components,
#'   clusters = clusters,
#'   show.labels = FALSE
#' )
#'
#' # Interactive plot
#' .riem.plot.principal.plane(
#'   data = data.analysis,
#'   components = components,
#'   clusters = clusters,
#'   show.labels = FALSE,
#'   interactive = TRUE
#' )
#'
#' @noRd
.riem.plot.principal.plane <- function(
    data,
    components,
    clusters = NULL,
    explained.inertia = 0,
    title = "",
    point.size = 2,
    alpha = 1,
    show.labels = TRUE,
    label.size = 3,
    interactive = FALSE
) {
  data <- .validate.plot.data.frame(data)
  components <- .validate.components.for.plot(components, min.cols = 2)
  
  if (nrow(data) != nrow(components)) {
    stop("data and components must have the same number of rows.", call. = FALSE)
  }
  
  has.clusters <- !is.null(clusters)
  
  if (has.clusters) {
    clusters <- validate.clusters(clusters, n = nrow(data))
    n.clusters <- length(levels(clusters))
    palette <- get.adaptive.palette(n.clusters)
    
    plot.data <- data.frame(
      Component.1 = components[, 1],
      Component.2 = components[, 2],
      cluster = clusters,
      label = .get.row.labels(data)
    )
    
    plot.data$tooltip <- paste0(
      "Individual: ", plot.data$label
      #"<br>Cluster: ", plot.data$cluster,
      #"<br>Component 1: ", round(plot.data$Component.1, 4),
      #"<br>Component 2: ", round(plot.data$Component.2, 4)
    )
    
    default.title <- "Principal Plane With Clusters"
  } else {
    plot.data <- data.frame(
      Component.1 = components[, 1],
      Component.2 = components[, 2],
      label = .get.row.labels(data)
    )
    
    plot.data$tooltip <- paste0(
      "Individual: ", plot.data$label
      #"<br>Component 1: ", round(plot.data$Component.1, 4),
      #"<br>Component 2: ", round(plot.data$Component.2, 4)
    )
    
    default.title <- "Principal Plane"
  }
  
  full.title <- .visualization.title(
    title = title,
    default.title = default.title,
    explained.inertia = explained.inertia
  )
  
  if (has.clusters) {
    p <- ggplot2::ggplot(
      plot.data,
      ggplot2::aes(
        x = .data[["Component.1"]],
        y = .data[["Component.2"]],
        color = .data[["cluster"]],
        text = .data[["tooltip"]]
      )
    ) +
      ggplot2::geom_point(size = point.size, alpha = alpha) +
      ggplot2::scale_color_manual(values = palette) +
      ggplot2::labs(
        title = full.title,
        x = "Component 1",
        y = "Component 2",
        color = "Clusters"
      )
  } else {
    p <- ggplot2::ggplot(
      plot.data,
      ggplot2::aes(
        x = .data[["Component.1"]],
        y = .data[["Component.2"]],
        text = .data[["tooltip"]]
      )
    ) +
      ggplot2::geom_point(
        color = "gray40",
        size = point.size,
        alpha = alpha
      ) +
      ggplot2::labs(
        title = full.title,
        x = "Component 1",
        y = "Component 2"
      )
  }
  
  p <- p +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed") +
    ggplot2::theme_minimal()
  
  if (isTRUE(show.labels)) {
    p <- p +
      ggrepel::geom_text_repel(
        ggplot2::aes(label = .data[["label"]]),
        size = label.size,
        show.legend = FALSE
      )
  }
  
  if (isTRUE(interactive)) {
    if (!requireNamespace("plotly", quietly = TRUE)) {
      stop(
        "Package 'plotly' is required for interactive plots. ",
        "Please install it with install.packages('plotly').",
        call. = FALSE
      )
    }
    
    return(plotly::ggplotly(p, tooltip = "text"))
  }
  
  p
}

# ============================================================
# riem.biplot S3 interface
# ============================================================
#' Riemannian PCA Biplot
#'
#' Creates a biplot from a Riemannian PCA object or from manually supplied
#' coordinates.
#'
#' @param data A `"riem.pca"` object or a numeric data frame/matrix used by the
#'   default biplot method.
#' @param ... Additional arguments passed to methods.
#'
#' @return A biplot.
#'
#' @export
riem.biplot <- function(data, ...) {
  UseMethod("riem.biplot", data)
}
#' Riemannian PCA Biplot
#'
#' @param data An object of class `"riem.pca"`.
#' @param axes Integer vector of length 2 indicating the dimensions to plot.
#'   If `NULL`, uses `data$axes`.
#' @param title Character string. Plot title.
#' @param ... Additional arguments passed to [riem.biplot.default()].
#'
#' @return A biplot.
#'
#' @export
riem.biplot.riem.pca <- function(
    data,
    axes = NULL,
    title = NULL,
    ...
) {
  if (is.null(axes)) {
    axes <- data$axes
  }
  
  if (is.null(axes)) {
    axes <- c(1, 2)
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
  
  if (any(axes > ncol(data$ind$coord))) {
    stop(
      "The selected axes are not available in data$ind$coord.",
      call. = FALSE
    )
  }
  
  if (any(axes > ncol(data$var$coord))) {
    stop(
      "The selected axes are not available in data$var$coord.",
      call. = FALSE
    )
  }
  
  components <- data$ind$coord[, axes, drop = FALSE]
  correlations <- data$var$coord[, axes, drop = FALSE]
  explained.inertia <- sum(data$eig[axes, "percentage of variance"])
  
  riem.biplot.default(
    data = data$data,
    components = components,
    correlations = correlations,
    explained.inertia = explained.inertia,
    title = title,
    ...
  )
}
#' Default Method for Riemannian PCA Biplots
#'
#' Generates a biplot showing individuals on the principal plane and variables
#' as arrows projected onto the same component space.
#'
#' The biplot combines two types of information: the position of the individuals
#' on the first two Riemannian components and the contribution of the variables
#' represented as arrows. This allows the user to explore both the structure of
#' the observations and the relationship between variables and components.
#'
#' If `interactive = TRUE`, the static `ggplot2` object is converted into an
#' interactive `plotly` object. In that case, hovering over the points displays
#' information about the individuals, while hovering over the variable arrows or
#' labels displays information about the corresponding variables.
#'
#' @param data A data frame containing the original data. Row names are used as
#'   individual labels and column names are used as variable labels.
#' @param components A matrix or data frame containing at least two components.
#'   The first two columns are used to represent individuals on the principal
#'   plane.
#' @param correlations A matrix or data frame containing the correlations
#'   between variables and components. The first two columns are used to draw
#'   the variable arrows.
#' @param clusters Optional vector of cluster labels used to color individuals
#'   according to the cluster they belong to.
#' @param explained.inertia Numeric percentage of inertia explained by the
#'   plotted components. Defaults to `0`.
#' @param title Optional character string added above the default title.
#' @param var.scale Numeric scaling factor for variable arrows. Defaults to
#'   `NULL`, which automatically scales arrows to the individual plane.
#' @param point.size Numeric size of the points. Defaults to `2`.
#' @param alpha Numeric transparency value between 0 and 1. Defaults to `1`.
#' @param show.ind.labels Logical. If `TRUE`, displays individual labels.
#'   Defaults to `TRUE`.
#' @param show.var.labels Logical. If `TRUE`, displays variable labels.
#'   Defaults to `TRUE`.
#' @param ind.label.size Numeric size of individual labels. Defaults to `3`.
#' @param var.label.size Numeric size of variable labels. Defaults to `3`.
#' @param arrow.size Numeric line width for variable arrows. Defaults to `0.4`.
#' @param var.color Character string indicating the color of variable arrows and
#'   variable labels. Defaults to `"red"`.
#' @param interactive Logical. If `TRUE`, returns an interactive `plotly` plot.
#'   If `FALSE`, returns a static `ggplot2` plot. Defaults to `FALSE`.
#' @param ... Additional arguments, currently unused.
#'
#' @return If `interactive = FALSE`, a `ggplot` object. If
#'   `interactive = TRUE`, a `plotly` object.
#'
#' @examples
#' # Static biplot
#' data <- iris[, 1:4]
#' components <- prcomp(data, scale. = TRUE)$x
#' correlations <- cor(data, components[, 1:2])
#' riem.biplot(
#'   data = data,
#'   components = components,
#'   correlations = correlations,
#'   show.ind.labels = FALSE
#' )
#'
#' # Interactive biplot
#' riem.biplot(
#'   data = data,
#'   components = components,
#'   correlations = correlations,
#'   show.ind.labels = FALSE,
#'   interactive = TRUE
#' )
#'
#' @export
riem.biplot.default <- function(
    data,
    components = NULL,
    correlations = NULL,
    clusters = NULL,
    explained.inertia = 0,
    title = "",
    var.scale = NULL,
    point.size = 2,
    alpha = 1,
    show.ind.labels = TRUE,
    show.var.labels = TRUE,
    ind.label.size = 3,
    var.label.size = 3,
    arrow.size = 0.4,
    var.color = "red",
    interactive = FALSE,
    ...
) {
  if (is.null(components)) {
    stop(
      "components must be provided.",
      call. = FALSE
    )
  }
  
  if (is.null(correlations)) {
    stop(
      "correlations must be provided.",
      call. = FALSE
    )
  }
  
  data <- .validate.plot.data.frame(data)
  components <- .validate.components.for.plot(components, min.cols = 2)
  correlations <- as.data.frame(correlations)
  
  if (nrow(data) != nrow(components)) {
    stop("data and components must have the same number of rows.", call. = FALSE)
  }
  
  if (ncol(correlations) < 2) {
    stop("correlations must have at least two columns.", call. = FALSE)
  }
  
  if (nrow(correlations) != ncol(data)) {
    stop(
      "correlations must have one row for each variable in data.",
      call. = FALSE
    )
  }
  
  ind.data <- data.frame(
    Component.1 = components[, 1],
    Component.2 = components[, 2],
    label = .get.row.labels(data)
  )
  
  has.clusters <- !is.null(clusters)
  
  if (has.clusters) {
    clusters <- validate.clusters(clusters, n = nrow(data))
    n.clusters <- length(levels(clusters))
    palette <- get.adaptive.palette(n.clusters)
    
    ind.data$cluster <- clusters
    
    ind.data$tooltip <- paste0(
      "Individual: ", ind.data$label
      #"<br>Cluster: ", ind.data$cluster,
      #"<br>Component 1: ", round(ind.data$Component.1, 4),
      #"<br>Component 2: ", round(ind.data$Component.2, 4)
    )
  } else {
    ind.data$tooltip <- paste0(
      "Individual: ", ind.data$label
      #"<br>Component 1: ", round(ind.data$Component.1, 4),
      #"<br>Component 2: ", round(ind.data$Component.2, 4)
    )
  }
  
  if (is.null(var.scale)) {
    ind.max <- max(abs(c(ind.data$Component.1, ind.data$Component.2)))
    var.max <- max(abs(c(correlations[[1]], correlations[[2]])))
    
    if (var.max == 0) {
      var.scale <- 1
    } else {
      var.scale <- 0.8 * ind.max / var.max
    }
  }
  
  var.data <- data.frame(
    x = 0,
    y = 0,
    xend = correlations[[1]] * var.scale,
    yend = correlations[[2]] * var.scale,
    label = colnames(data)[seq_len(nrow(correlations))],
    correlation.1 = correlations[[1]],
    correlation.2 = correlations[[2]]
  )
  
  var.data$tooltip <- paste0(
    "Variable: ", var.data$label
    #"<br>Correlation with Component 1: ", round(var.data$correlation.1, 4),
    #"<br>Correlation with Component 2: ", round(var.data$correlation.2, 4)
  )
  
  full.title <- .visualization.title(
    title = title,
    default.title = "Biplot",
    explained.inertia = explained.inertia
  )
  
  if (has.clusters) {
    p <- ggplot2::ggplot(
      ind.data,
      ggplot2::aes(
        x = .data[["Component.1"]],
        y = .data[["Component.2"]],
        color = .data[["cluster"]],
        text = .data[["tooltip"]]
      )
    ) +
      ggplot2::geom_point(size = point.size, alpha = alpha) +
      ggplot2::scale_color_manual(values = palette) +
      ggplot2::labs(
        title = full.title,
        x = "Component 1",
        y = "Component 2",
        color = "Clusters"
      )
  } else {
    p <- ggplot2::ggplot(
      ind.data,
      ggplot2::aes(
        x = .data[["Component.1"]],
        y = .data[["Component.2"]],
        text = .data[["tooltip"]]
      )
    ) +
      ggplot2::geom_point(
        color = "gray40",
        size = point.size,
        alpha = alpha
      ) +
      ggplot2::labs(
        title = full.title,
        x = "Component 1",
        y = "Component 2"
      )
  }
  
  p <- p +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed") +
    ggplot2::geom_segment(
      data = var.data,
      ggplot2::aes(
        x = .data[["x"]],
        y = .data[["y"]],
        xend = .data[["xend"]],
        yend = .data[["yend"]],
        text = .data[["tooltip"]]
      ),
      inherit.aes = FALSE,
      arrow = grid::arrow(length = grid::unit(0.15, "cm")),
      linewidth = arrow.size,
      alpha = 0.8,
      color = var.color
    ) +
    ggplot2::coord_fixed() +
    ggplot2::theme_minimal()
  
  if (isTRUE(show.ind.labels)) {
    p <- p +
      ggrepel::geom_text_repel(
        ggplot2::aes(
          label = .data[["label"]],
          text = .data[["tooltip"]]
        ),
        size = ind.label.size,
        show.legend = FALSE
      )
  }
  
  if (isTRUE(show.var.labels)) {
    if (isTRUE(interactive)) {
      p <- p +
        ggplot2::geom_text(
          data = var.data,
          ggplot2::aes(
            x = .data[["xend"]],
            y = .data[["yend"]],
            label = .data[["label"]],
            text = .data[["tooltip"]]
          ),
          inherit.aes = FALSE,
          size = var.label.size,
          color = var.color,
          vjust = -0.6
        )
    } else {
      p <- p +
        ggrepel::geom_text_repel(
          data = var.data,
          ggplot2::aes(
            x = .data[["xend"]],
            y = .data[["yend"]],
            label = .data[["label"]]
          ),
          inherit.aes = FALSE,
          size = var.label.size,
          color = var.color
        )
    }
  }
  
  if (isTRUE(interactive)) {
    if (!requireNamespace("plotly", quietly = TRUE)) {
      stop(
        "Package 'plotly' is required for interactive plots. ",
        "Please install it with install.packages('plotly').",
        call. = FALSE
      )
    }
    
    return(plotly::ggplotly(p, tooltip = "text"))
  }
  
  p
}

# ============================================================
# Helpers for riem.biplot
# ============================================================
#' Plot a Biplot whit ggplot2
#'
#' Generates a biplot showing individuals on the principal plane and variables
#' as arrows projected onto the same component space.
#'
#' @param data A data frame containing the original data. Row names are used as
#'   point labels and column names are used as variable labels.
#' @param components A matrix or data frame containing at least two components.
#' @param correlations A matrix or data frame containing the correlations
#'   between variables and components.
#' @param clusters Optional vector of cluster labels used to color individuals
#'   according to the cluster they belong to.
#' @param explained.inertia Numeric percentage of inertia explained by the
#'   plotted components. Defaults to `0`.
#' @param title Optional character string added above the default title.
#' @param var.scale Numeric scaling factor for variable arrows. Defaults to
#'   `NULL`, which automatically scales arrows to the individual plane.
#' @param point.size Numeric size of the points. Defaults to `2`.
#' @param alpha Numeric transparency value between 0 and 1. Defaults to `1`.
#' @param show.ind.labels Logical. If `TRUE`, displays individual labels.
#'   Defaults to `TRUE`.
#' @param show.var.labels Logical. If `TRUE`, displays variable labels.
#'   Defaults to `TRUE`.
#' @param ind.label.size Numeric size of individual labels. Defaults to `3`.
#' @param var.label.size Numeric size of variable labels. Defaults to `3`.
#' @param arrow.size Numeric line width for arrows. Defaults to `0.4`.
#' @param var.color Character string indicating the color of variable arrows and
#'   variable labels. Defaults to `"red"`.
#'   
#' @return A `ggplot` object.
#'
#' @noRd
.riem.biplot_ggplot2 <- function(
    data,
    components,
    correlations,
    clusters = NULL,
    explained.inertia = 0,
    title = "",
    var.scale = NULL,
    point.size = 2,
    alpha = 1,
    show.ind.labels = TRUE,
    show.var.labels = TRUE,
    ind.label.size = 3,
    var.label.size = 3,
    arrow.size = 0.4,
    var.color = "red"
) {
  data <- .validate.plot.data.frame(data)
  components <- .validate.components.for.plot(components, min.cols = 2)
  correlations <- as.data.frame(correlations)
  
  if (nrow(data) != nrow(components)) {
    stop("data and components must have the same number of rows.", call. = FALSE)
  }
  
  if (ncol(correlations) < 2) {
    stop("correlations must have at least two columns.", call. = FALSE)
  }
  
  if (nrow(correlations) > ncol(data)) {
    stop(
      "The number of rows in correlations cannot be greater than the number ",
      "of columns in data.",
      call. = FALSE
    )
  }
  
  ind.data <- data.frame(
    Component.1 = components[, 1],
    Component.2 = components[, 2],
    label = .get.row.labels(data)
  )
  
  if (is.null(var.scale)) {
    ind.max <- max(abs(c(ind.data$Component.1, ind.data$Component.2)))
    var.max <- max(abs(c(correlations[[1]], correlations[[2]])))
    
    if (var.max == 0) {
      var.scale <- 1
    } else {
      var.scale <- 0.8 * ind.max / var.max
    }
  }
  
  var.data <- data.frame(
    x = 0,
    y = 0,
    xend = correlations[[1]] * var.scale,
    yend = correlations[[2]] * var.scale,
    label = colnames(data)[seq_len(nrow(correlations))]
  )
  
  full.title <- .visualization.title(
    title = title,
    default.title = "Biplot",
    explained.inertia = explained.inertia
  )
  
  has.clusters <- !is.null(clusters)
  
  if (has.clusters) {
    clusters <- validate.clusters(clusters, n = nrow(data))
    n.clusters <- length(levels(clusters))
    palette <- get.adaptive.palette(n.clusters)
    
    ind.data$cluster <- clusters
    
    p <- ggplot2::ggplot(
      ind.data,
      ggplot2::aes(
        x = .data[["Component.1"]],
        y = .data[["Component.2"]],
        color = .data[["cluster"]]
      )
    ) +
      ggplot2::geom_point(size = point.size, alpha = alpha) +
      ggplot2::scale_color_manual(values = palette) +
      ggplot2::labs(
        title = full.title,
        x = "Component 1",
        y = "Component 2",
        color = "Clusters"
      )
  } else {
    p <- ggplot2::ggplot(
      ind.data,
      ggplot2::aes(
        x = .data[["Component.1"]],
        y = .data[["Component.2"]]
      )
    ) +
      ggplot2::geom_point(
        color = "gray40",
        size = point.size,
        alpha = alpha
      ) +
      ggplot2::labs(
        title = full.title,
        x = "Component 1",
        y = "Component 2"
      )
  }
  
  p <- p +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed") +
    ggplot2::geom_segment(
      data = var.data,
      ggplot2::aes(
        x = .data[["x"]],
        y = .data[["y"]],
        xend = .data[["xend"]],
        yend = .data[["yend"]]
      ),
      inherit.aes = FALSE,
      arrow = grid::arrow(length = grid::unit(0.15, "cm")),
      linewidth = arrow.size,
      alpha = 0.8,
      color = var.color
    ) +
    ggplot2::coord_fixed() +
    ggplot2::theme_minimal()
  
  if (isTRUE(show.ind.labels)) {
    p <- p +
      ggrepel::geom_text_repel(
        ggplot2::aes(label = .data[["label"]]),
        size = ind.label.size,
        show.legend = FALSE
      )
  }
  
  if (isTRUE(show.var.labels)) {
    p <- p +
      ggrepel::geom_text_repel(
        data = var.data,
        ggplot2::aes(
          x = .data[["xend"]],
          y = .data[["yend"]],
          label = .data[["label"]]
        ),
        inherit.aes = FALSE,
        size = var.label.size,
        color = var.color
      )
  }
  
  p
}

# ============================================================
# Additional visualizations
# ============================================================
#' Plot a Three-Dimensional Scatter Plot
#'
#' Creates an interactive three-dimensional scatter plot from selected columns
#' of a data frame. Points can optionally be colored according to a cluster
#' column.
#'
#' This function requires the optional package `plotly`.
#'
#' @param data A data frame containing the variables to plot.
#' @param x.col Character string with the name of the x-axis column.
#' @param y.col Character string with the name of the y-axis column.
#' @param z.col Character string with the name of the z-axis column.
#' @param cluster.col Optional character string with the name of the cluster
#'   column. If provided, points are colored according to the cluster they
#'   belong to. Defaults to `NULL`.
#' @param label.col Optional character string with the name of the column used
#'   as individual labels. If `NULL`, row names are used. Defaults to `NULL`.
#' @param title Optional character string added above the default title.
#' @param explained.inertia Numeric percentage of inertia explained by the
#'   plotted components. Defaults to `0`.
#' @param point.size Numeric size of the markers. Defaults to `5`.
#' @param alpha Numeric transparency value between 0 and 1. Defaults to `1`.
#'
#' @return A `plotly` htmlwidget.
#'
#' @examples
#' \donttest{
#' riem.plot3d(
#'   data = iris,
#'   x.col = "Sepal.Length",
#'   y.col = "Sepal.Width",
#'   z.col = "Petal.Length"
#' )
#'
#' riem.plot3d(
#'   data = iris,
#'   x.col = "Sepal.Length",
#'   y.col = "Sepal.Width",
#'   z.col = "Petal.Length",
#'   cluster.col = "Species"
#' )
#' }
#'
#' @export
riem.plot3d <- function(
    data,
    x.col,
    y.col,
    z.col,
    cluster.col = NULL,
    label.col = NULL,
    title = "",
    explained.inertia = 0,
    point.size = 5,
    alpha = 1
) {
  if (!requireNamespace("plotly", quietly = TRUE)) {
    stop(
      "Package 'plotly' is required for 3D plots. ",
      "Install it with install.packages('plotly').",
      call. = FALSE
    )
  }
  
  data <- .validate.plot.data.frame(data)
  
  columns.to.validate <- c(x.col, y.col, z.col)
  
  if (!is.null(cluster.col)) {
    columns.to.validate <- c(columns.to.validate, cluster.col)
  }
  
  if (!is.null(label.col)) {
    columns.to.validate <- c(columns.to.validate, label.col)
  }
  
  .validate.columns(data, columns.to.validate)
  
  if (is.null(label.col)) {
    labels <- .get.row.labels(data)
  } else {
    labels <- as.character(data[[label.col]])
  }
  
  plot.data <- data.frame(
    x = data[[x.col]],
    y = data[[y.col]],
    z = data[[z.col]],
    label = labels
  )
  
  has.clusters <- !is.null(cluster.col)
  
  if (has.clusters) {
    clusters <- as.factor(data[[cluster.col]])
    
    plot.data$cluster <- clusters
    
    plot.data$tooltip <- paste0(
      "Individual: ", plot.data$label,
      "<br>", x.col, ": ", round(plot.data$x, 4),
      "<br>", y.col, ": ", round(plot.data$y, 4),
      "<br>", z.col, ": ", round(plot.data$z, 4)
    )
    
    n.clusters <- length(levels(clusters))
    palette <- get.adaptive.palette(n.clusters)
    
    default.title <- "3D Scatter Plot - Cluster Distribution"
  } else {
    plot.data$tooltip <- paste0(
      "Individual: ", plot.data$label,
      "<br>", x.col, ": ", round(plot.data$x, 4),
      "<br>", y.col, ": ", round(plot.data$y, 4),
      "<br>", z.col, ": ", round(plot.data$z, 4)
    )
    
    default.title <- "3D Scatter Plot"
  }
  
  full.title <- .visualization.title(
    title = title,
    default.title = default.title,
    explained.inertia = explained.inertia
  )
  
  if (has.clusters) {
    p <- plotly::plot_ly(
      data = plot.data,
      x = ~x,
      y = ~y,
      z = ~z,
      color = ~cluster,
      colors = palette,
      text = ~tooltip,
      hoverinfo = "text",
      type = "scatter3d",
      mode = "markers",
      marker = list(
        size = point.size,
        opacity = alpha
        #line = list(width = 1)
      )
    )
    
    legend.config <- list(title = list(text = "Clusters"))
  } else {
    p <- plotly::plot_ly(
      data = plot.data,
      x = ~x,
      y = ~y,
      z = ~z,
      text = ~tooltip,
      hoverinfo = "text",
      type = "scatter3d",
      mode = "markers",
      showlegend = FALSE,
      marker = list(
        size = point.size,
        opacity = alpha,
        color = "gray40"
        #line = list(width = 1)
      )
    )
    
    legend.config <- list()
  }
  
  plotly::layout(
    p,
    title = full.title,
    scene = list(
      xaxis = list(title = x.col),
      yaxis = list(title = y.col),
      zaxis = list(title = z.col)
    ),
    legend = legend.config
  )
}
