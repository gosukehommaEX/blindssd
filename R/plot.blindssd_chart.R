#' Plot a control chart of the total event count
#'
#' Draws with ggplot2 the quantiles of the total event count from
#' \code{\link{count_chart}}, divided by the number of subjects (or the
#' exposure), against the number of subjects, as step functions: the
#' control charts of Gould (2016, Figure 2). An observed overall event rate
#' above the line of the upper quantile suggests more events than the priors
#' anticipate.
#'
#' @param x An object of class \code{blindssd_chart}.
#' @param title Title of the plot, or \code{NULL} for none.
#' @param xlab,ylab Axis labels, or \code{NULL} for the defaults.
#' @param base_size Base font size in points of
#'   \code{\link[ggplot2]{theme_bw}}.
#' @param legend_position Position of the legend: \code{"bottom"},
#'   \code{"top"}, \code{"left"}, \code{"right"} or \code{"none"}.
#' @param colors Colors of the quantiles, or \code{NULL} for the Okabe-Ito
#'   palette.
#' @param linetypes Line types of the quantiles, or \code{NULL} for solid,
#'   dashed, dotted, ... lines.
#' @param linewidth Width of the lines in millimeters.
#' @param ... Not used.
#'
#' @return A ggplot object, which is drawn when printed and can be changed
#'   with ggplot2 functions.
#'
#' @references
#' Gould, A. L. (2016). Control charts for monitoring accumulating adverse
#' event count frequencies from single and multiple blinded trials.
#' \emph{Statistics in Medicine}, 35(30), 5561--5578.
#' \doi{10.1002/sim.7073}
#'
#' @seealso \code{\link{count_chart}}, \code{\link{print.blindssd_chart}}
#'
#' @examples
#' plot(count_chart(n = seq(200, 2000, by = 100), prior_c = c(52, 348),
#'                  prior_d = c(13, 87)))
#'
#' @export
plot.blindssd_chart <- function(x, title = NULL, xlab = NULL, ylab = NULL,
                            base_size = 11, legend_position = "bottom",
                            colors = NULL, linetypes = NULL,
                            linewidth = 0.6, ...) {
  check_dots(...)
  check_num(linewidth, "linewidth", lower = 0, lower_open = TRUE)
  q_cols <- grep("^q", names(x), value = TRUE)
  poisson <- identical(attr(x, "likelihood"), "poisson")
  n <- x$n
  d <- data.frame(n = rep(n, length(q_cols)),
                  y = unlist(lapply(q_cols, function(q) x[[q]] / n),
                             use.names = FALSE),
                  series = rep(q_cols, each = length(n)))
  lab <- paste0(100 * as.numeric(sub("^q", "", q_cols)), "% quantile")
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$n, y = .data$y,
                                       colour = .data$series,
                                       linetype = .data$series)) +
    ggplot2::geom_step(direction = "hv", linewidth = linewidth) +
    series_scales(q_cols, lab, colors, linetypes, NULL, FALSE,
                  legend_position)
  if (is.null(xlab)) {
    xlab <- if (poisson) "Exposure" else "Number of subjects"
  }
  if (is.null(ylab)) {
    ylab <- if (poisson) "Total event count / exposure" else
      "Total event count / number of subjects"
  }
  plot_finish(p, title, xlab, ylab, base_size, legend_position)
}
