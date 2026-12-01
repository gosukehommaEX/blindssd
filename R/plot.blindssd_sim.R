#' Plot the operating characteristics of the models by simulation
#'
#' Draws with ggplot2 the proportion of the simulated trials of
#' \code{\link{sim_oc}} with a signal at each analysis against the mean
#' analysis time, with one line and points for each model and, with
#' \code{ci = TRUE}, error bars of plus and minus 1.96 Monte Carlo standard
#' errors (cut at 0 and 1). The models are moved slightly apart
#' horizontally so that their error bars do not overlap.
#'
#' @param x An object of class \code{blindssd_sim}.
#' @param ci Logical; if \code{TRUE}, the error bars are drawn.
#' @param title Title of the plot, or \code{NULL} for none.
#' @param xlab,ylab Axis labels, or \code{NULL} for the defaults.
#' @param base_size Base font size in points of
#'   \code{\link[ggplot2]{theme_bw}}.
#' @param legend_position Position of the legend: \code{"bottom"},
#'   \code{"top"}, \code{"left"}, \code{"right"} or \code{"none"}.
#' @param colors Colors of the models, or \code{NULL} for the Okabe-Ito
#'   palette.
#' @param linetypes Line types of the models, or \code{NULL} for solid,
#'   dashed, dotted, ... lines.
#' @param linewidth Width of the lines in millimeters.
#' @param point_size Size of the points.
#' @param shapes Shapes of the points of the models, or \code{NULL} for
#'   filled circles, triangles, squares, ...
#' @param ... Not used.
#'
#' @return A ggplot object, which is drawn when printed and can be changed
#'   with ggplot2 functions.
#'
#' @seealso \code{\link{sim_oc}}, \code{\link{print.blindssd_sim}}
#'
#' @examples
#' design <- list(n = 100, k = 1, accrual = 0, follow_up = 52,
#'                analysis_time = c(26, 52), dist = "exponential",
#'                par_p = -log(0.9) / 52, par_d = -log(0.75) / 52)
#' oc <- sim_oc(n_sim = 20, design = design, models = c("BDRIBS1", "BDRIBS2"),
#'              priors = list(bdribs = list(lambda_hp = -log(0.9) / 52,
#'                                          pt_hp = 2000)),
#'              seed = 1)
#' plot(oc)
#'
#' @export
plot.blindssd_sim <- function(x, ci = TRUE, title = NULL, xlab = NULL,
                          ylab = NULL, base_size = 11,
                          legend_position = "bottom", colors = NULL,
                          linetypes = NULL, linewidth = 0.6, point_size = 2,
                          shapes = NULL, ...) {
  check_dots(...)
  if (!isTRUE(ci) && !isFALSE(ci)) {
    stop("'ci' must be TRUE or FALSE.", call. = FALSE)
  }
  check_num(linewidth, "linewidth", lower = 0, lower_open = TRUE)
  check_num(point_size, "point_size", lower = 0, lower_open = TRUE)
  s <- x$summary
  models <- unique(s$model)
  d <- data.frame(time = s$analysis_time, prob = s$prob_signal,
                  lo = pmax(s$prob_signal - 1.96 * s$se, 0),
                  hi = pmin(s$prob_signal + 1.96 * s$se, 1),
                  model = s$model)
  # the models are moved apart by up to 1/20 of the range of the analysis
  # times (or of the time of a single analysis)
  span <- diff(range(d$time, na.rm = TRUE))
  if (!is.finite(span) || span <= 0) {
    span <- max(abs(d$time), 1, na.rm = TRUE)
  }
  width <- if (length(models) > 1L) span / 20 else span / 40
  # and by less than the smallest distance between the analysis times
  gaps <- diff(sort(unique(d$time[!is.na(d$time)])))
  if (length(gaps) > 0L) {
    width <- min(width, 0.8 * min(gaps))
  }
  pos <- ggplot2::position_dodge(width = width)
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$time, y = .data$prob,
                                       colour = .data$model,
                                       linetype = .data$model,
                                       shape = .data$model))
  if (ci) {
    p <- p + ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$lo,
                                                 ymax = .data$hi),
                                    width = width / 2, linetype = "solid",
                                    linewidth = linewidth, position = pos,
                                    show.legend = FALSE, na.rm = TRUE)
  }
  p <- p +
    ggplot2::geom_line(linewidth = linewidth, position = pos, na.rm = TRUE) +
    ggplot2::geom_point(size = point_size, position = pos, na.rm = TRUE) +
    series_scales(models, models, colors, linetypes, shapes, TRUE,
                  legend_position) +
    ggplot2::expand_limits(y = c(0, 1))
  if (is.null(xlab)) {
    xlab <- "Analysis time"
  }
  if (is.null(ylab)) {
    ylab <- "Proportion of trials with a signal"
  }
  plot_finish(p, title, xlab, ylab, base_size, legend_position)
}
