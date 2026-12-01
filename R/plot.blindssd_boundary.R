#' Plot a boundary of event counts
#'
#' Draws with ggplot2 the smallest event count with a signal (or that count
#' divided by the number of subjects or the exposure) against the number of
#' subjects or the exposure, as a step function with a point at each
#' analysis: a count on or above the line gives a signal.
#'
#' @param x An object of class \code{blindssd_boundary} from
#'   \code{\link{bppt_boundary}} or \code{\link{signal_count}}.
#' @param scale \code{"count"} or \code{"proportion"} (the count divided by
#'   the number of subjects or the exposure).
#' @param title Title of the plot, or \code{NULL} for none.
#' @param xlab,ylab Axis labels, or \code{NULL} for the defaults.
#' @param base_size Base font size in points of
#'   \code{\link[ggplot2]{theme_bw}}.
#' @param colors Color of the line and the points, or \code{NULL} for
#'   black.
#' @param linetypes Line type, or \code{NULL} for \code{"solid"}.
#' @param linewidth Width of the line in millimeters.
#' @param point_size Size of the points.
#' @param shapes Shape of the points, or \code{NULL} for a filled circle
#'   (16).
#' @param ... Not used.
#'
#' @return A ggplot object, which is drawn when printed and can be changed
#'   with ggplot2 functions.
#'
#' @seealso \code{\link{bppt_boundary}}, \code{\link{signal_count}}
#'
#' @examples
#' b <- bppt_boundary(n = seq(20, 198, by = 2), prior = c(2, 18),
#'                    crit = 0.10, cutoff = 0.8)
#' plot(b)
#' plot(b, scale = "proportion", point_size = 1)
#'
#' @export
plot.blindssd_boundary <- function(x, scale = c("count", "proportion"),
                               title = NULL, xlab = NULL, ylab = NULL,
                               base_size = 11, colors = NULL,
                               linetypes = NULL, linewidth = 0.6,
                               point_size = 2, shapes = NULL, ...) {
  check_dots(...)
  scale <- match.arg(scale)
  check_num(linewidth, "linewidth", lower = 0, lower_open = TRUE)
  check_num(point_size, "point_size", lower = 0, lower_open = TRUE)
  col <- plot_values(colors, c(boundary = "#000000"), "colors")
  lty <- plot_values(linetypes, c(boundary = "solid"), "linetypes")
  shp <- plot_values(shapes, c(boundary = 16), "shapes")
  size_name <- if ("n" %in% names(x)) "n" else "exposure"
  s <- x[[size_name]]
  y <- x[["y_crit"]]
  default_ylab <- "Smallest count with a signal"
  if (scale == "proportion") {
    y <- y / s
    default_ylab <- if (size_name == "n") {
      "Smallest proportion with a signal"
    } else {
      "Smallest rate with a signal"
    }
  }
  d <- data.frame(size = s, y = y)
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$size, y = .data$y)) +
    ggplot2::geom_step(direction = "hv", colour = col[[1L]],
                       linetype = lty[[1L]], linewidth = linewidth,
                       na.rm = TRUE) +
    ggplot2::geom_point(colour = col[[1L]], shape = shp[[1L]],
                        size = point_size, na.rm = TRUE)
  if (is.null(xlab)) {
    xlab <- if (size_name == "n") "Number of subjects" else "Exposure"
  }
  if (is.null(ylab)) {
    ylab <- default_ylab
  }
  plot_finish(p, title, xlab, ylab, base_size, "none")
}
