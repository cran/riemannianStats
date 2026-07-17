# utilities.R
# General utility functions for riemannianStats

#' Get the Custom Color Palette
#'
#' Returns the custom color palette used by the visualization functions in
#' `riemannianStats`. The palette is based on high-contrast colors and avoids
#' pure black and pure white.
#'
#' @return A character vector with hexadecimal color codes.
#'
#' @examples
#' colors <- get.custom.palette()
#' head(colors)
#'
#' @noRd
get.custom.palette <- function() {
  category.colors <- c(
    "#A65628", "#00BFC4", "#377EB8", "#FF7F00",
    "#4DAF4A", "#984EA3", "#808080", "#00FF00",
    "#F781BF", "#003F5C", "#FFD700", "#4B0082",
    "#FF4500", "#008080", "#3CB371", "#1E90FF",
    "#228B22", "#FF1493", "#9932CC", "#40E0D0",
    "#7B68EE", "#FFA500", "#006400", "#DA70D6",
    "#800080", "#7FFF00", "#B22222", "#00CED1",
    "#2F4F4F", "#FF69B4", "#4169E1", "#CD853F",
    "#8B4513", "#00FA9A", "#191970", "#FA8072",
    "#556B2F", "#BA55D3", "#C71585", "#20B2AA"
  )
  
  category.colors
}


#' Get an Adaptive Color Palette
#'
#' Internal helper that returns the first `n.clusters` colors from the custom
#' palette. This is useful for assigning one color to each cluster in
#' visualization functions.
#'
#' @param n.clusters Integer. Number of clusters that need unique colors.
#'
#' @return A character vector of hexadecimal color codes with length
#'   `n.clusters`.
#'
#' @noRd
get.adaptive.palette <- function(n.clusters) {
  if (!is.numeric(n.clusters) || length(n.clusters) != 1 || is.na(n.clusters)) {
    stop("n.clusters must be a single numeric value.", call. = FALSE)
  }
  
  if (n.clusters != as.integer(n.clusters)) {
    stop("n.clusters must be an integer.", call. = FALSE)
  }
  
  if (n.clusters < 1) {
    stop("n.clusters must be greater than or equal to 1.", call. = FALSE)
  }
  
  custom.palette <- get.custom.palette()
  
  if (n.clusters > length(custom.palette)) {
    stop(
      "Requested more colors (",
      n.clusters,
      ") than available in the custom palette (",
      length(custom.palette),
      ").",
      call. = FALSE
    )
  }
  
  custom.palette[seq_len(n.clusters)]
}


#' Get an Adaptive Colormap
#'
#' Internal alias for `get.adaptive.palette()`.
#'
#' @param n.clusters Integer. Number of clusters that need unique colors.
#'
#' @return A character vector of hexadecimal color codes with length
#'   `n.clusters`.
#'
#' @noRd
get.adaptive.colormap <- function(n.clusters) {
  get.adaptive.palette(n.clusters)
}