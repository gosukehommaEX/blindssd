#' Labels and theme of the plots of the package
#'
#' Adds the title, the axis labels and the theme to a plot: the black and
#' white theme of ggplot2 with the given base font size and the legend at
#' the given position. Several legends (as of \code{plot.blindssd_post()}) are
#' stacked, so that a legend at the bottom or the top is not wider than the
#' plot.
#'
#' @param p A ggplot object.
#' @param title Title, or \code{NULL} for none.
#' @param xlab,ylab Axis labels (character strings or plotmath
#'   expressions).
#' @param base_size Base font size in points.
#' @param legend_position \code{"bottom"}, \code{"top"}, \code{"left"},
#'   \code{"right"} or \code{"none"}.
#'
#' @return The ggplot object with the labels and the theme.
#' @keywords internal
#' @noRd
plot_finish <- function(p, title, xlab, ylab, base_size,
                        legend_position = "bottom") {
  check_num(base_size, "base_size", lower = 0, lower_open = TRUE)
  legend_position <- match.arg(legend_position,
                               c("bottom", "top", "left", "right", "none"))
  p + ggplot2::labs(title = title, x = xlab, y = ylab) +
    ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(legend.position = legend_position,
                   legend.box = "vertical",
                   legend.key.width = ggplot2::unit(2, "lines"))
}
