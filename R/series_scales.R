#' Scales of the series of a plot
#'
#' Manual color, line type and (optionally) shape scales of series that are
#' mapped to these aesthetics. The scales have the same values, labels,
#' guide and no title, so that ggplot2 merges them into one legend; at the
#' bottom or the top, the legend has the columns of \code{legend_ncol()}.
#'
#' @param breaks Values of the series in the data, in the order of the
#'   legend.
#' @param labels Labels of the series in the legend.
#' @param colors,linetypes,shapes Values given by the user, or \code{NULL}
#'   for the defaults: the colors of \code{plot_palette()}, solid, dashed,
#'   dotted, dot-dash, long-dash and two-dash lines, and filled points.
#' @param points Logical; if \code{TRUE}, the shape scale is included.
#' @param legend_position Position of the legend.
#'
#' @return A list of ggplot2 scales.
#' @keywords internal
#' @noRd
series_scales <- function(breaks, labels, colors, linetypes, shapes,
                          points, legend_position) {
  n <- length(breaks)
  guide <- ggplot2::guide_legend(ncol = legend_ncol(labels, legend_position))
  named <- function(v) stats::setNames(unname(v), breaks)
  col <- plot_values(colors, named(plot_palette(n)), "colors")
  lty <- plot_values(linetypes,
                     named(rep_len(c("solid", "dashed", "dotted", "dotdash",
                                     "longdash", "twodash"), n)),
                     "linetypes")
  out <- list(
    ggplot2::scale_colour_manual(name = NULL, values = col, limits = breaks,
                                 labels = labels, guide = guide),
    ggplot2::scale_linetype_manual(name = NULL, values = lty,
                                   limits = breaks, labels = labels,
                                   guide = guide))
  if (points) {
    shp <- plot_values(shapes,
                       named(rep_len(c(16, 17, 15, 18, 1, 2, 0, 5), n)),
                       "shapes")
    out <- c(out, list(ggplot2::scale_shape_manual(name = NULL, values = shp,
                                                   limits = breaks,
                                                   labels = labels,
                                                   guide = guide)))
  }
  out
}
