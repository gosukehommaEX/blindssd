#' Plot the operating characteristics of monitoring a pooled count
#'
#' Draws with ggplot2, for each scenario of \code{\link{bppt_oc}}, the
#' probability of a signal at or before each analysis against the number of
#' subjects (or the exposure), as a step function.
#'
#' @param x An object of class \code{blindssd_oc}.
#' @param title Title of the plot, or \code{NULL} for none.
#' @param xlab,ylab Axis labels, or \code{NULL} for the defaults.
#' @param base_size Base font size in points of
#'   \code{\link[ggplot2]{theme_bw}}.
#' @param legend_position Position of the legend: \code{"bottom"},
#'   \code{"top"}, \code{"left"}, \code{"right"} or \code{"none"}.
#' @param colors Colors of the scenarios, or \code{NULL} for the Okabe-Ito
#'   palette.
#' @param linetypes Line types of the scenarios, or \code{NULL} for solid,
#'   dashed, dotted, ... lines.
#' @param linewidth Width of the lines in millimeters.
#' @param ... Not used.
#'
#' @return A ggplot object, which is drawn when printed and can be changed
#'   with ggplot2 functions.
#'
#' @seealso \code{\link{bppt_oc}}, \code{\link{print.blindssd_oc}}
#'
#' @examples
#' b <- bppt_boundary(n = seq(20, 198, by = 2), prior = c(2, 18),
#'                    crit = 0.10, cutoff = 0.8)
#' plot(bppt_oc(b, rate_c = 0.10, rate_d = c(0.06, 0.10, 0.14, 0.18)))
#'
#' @export
plot.blindssd_oc <- function(x, title = NULL, xlab = NULL, ylab = NULL,
                         base_size = 11, legend_position = "bottom",
                         colors = NULL, linetypes = NULL, linewidth = 0.6,
                         ...) {
  check_dots(...)
  check_num(linewidth, "linewidth", lower = 0, lower_open = TRUE)
  bl <- x$by_look
  size_name <- names(bl)[2L]
  # scenario i of by_look is row i of summary
  keys <- paste0("scenario", seq_len(nrow(x$summary)))
  lab <- sprintf("control %g, study drug %g", x$summary$rate_c,
                 x$summary$rate_d)
  d <- data.frame(size = bl[[size_name]], prob = bl$prob_cum,
                  series = paste0("scenario", bl$scenario))
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$size, y = .data$prob,
                                       colour = .data$series,
                                       linetype = .data$series)) +
    ggplot2::geom_step(direction = "hv", linewidth = linewidth) +
    series_scales(keys, lab, colors, linetypes, NULL, FALSE,
                  legend_position) +
    ggplot2::expand_limits(y = c(0, 1))
  if (is.null(xlab)) {
    xlab <- if (size_name == "n") "Number of subjects" else "Exposure"
  }
  if (is.null(ylab)) {
    ylab <- "Probability of a signal so far"
  }
  plot_finish(p, title, xlab, ylab, base_size, legend_position)
}
