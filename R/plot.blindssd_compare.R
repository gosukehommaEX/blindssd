#' Plot a comparison of the operating characteristics of the models
#'
#' Draws with ggplot2 the proportion of simulated trials with a signal
#' against the scenarios of \code{\link{compare_oc}}, with one line and
#' points for each model: at any analysis, or at one analysis.
#'
#' @param x An object of class \code{blindssd_compare}.
#' @param which \code{"any"} for a signal at any analysis, or the number of
#'   an analysis.
#' @param at Optional numeric values of the scenarios for the horizontal axis
#'   (for example the true rate ratios); by default the scenarios are equally
#'   spaced and labeled with their names.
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
#' @seealso \code{\link{compare_oc}}, \code{\link{print.blindssd_compare}}
#'
#' @examples
#' design <- list(n = 100, k = 1, accrual = 0, follow_up = 52,
#'                dist = "exponential", par_p = -log(0.9) / 52,
#'                par_d = -log(0.9) / 52)
#' rr <- c(1, 1.5, 2)
#' scenarios <- lapply(rr, function(r) list(par_d = -r * log(0.9) / 52))
#' cmp <- compare_oc(20, design, scenarios, models = c("BDRIBS1", "BDRIBS2"),
#'                   priors = list(bdribs = list(lambda_hp = -log(0.9) / 52,
#'                                               pt_hp = 2000)),
#'                   seed = 1)
#' plot(cmp, at = rr, xlab = "True hazard ratio")
#'
#' @export
plot.blindssd_compare <- function(x, which = "any", at = NULL, title = NULL,
                              xlab = NULL, ylab = NULL, base_size = 11,
                              legend_position = "bottom", colors = NULL,
                              linetypes = NULL, linewidth = 0.6,
                              point_size = 2, shapes = NULL, ...) {
  check_dots(...)
  check_num(linewidth, "linewidth", lower = 0, lower_open = TRUE)
  check_num(point_size, "point_size", lower = 0, lower_open = TRUE)
  n_scen <- length(x$scenarios)
  default_axis <- is.null(at)
  if (default_axis) {
    at <- seq_len(n_scen)
  } else {
    check_num(at, "at", len = n_scen)
  }
  if (identical(which, "any")) {
    key <- x$any
    prob <- key$prob_any
    default_ylab <- "Proportion with a signal at any analysis"
  } else {
    check_num(which, "which", integer = TRUE)
    key <- x$summary[x$summary$look == which, ]
    if (nrow(key) == 0L) {
      stop("There is no analysis ", which, ".", call. = FALSE)
    }
    prob <- key$prob_signal
    default_ylab <- sprintf("Proportion with a signal at analysis %d",
                            as.integer(which))
  }
  d <- data.frame(at = at[match(key$scenario, x$scenarios)], prob = prob,
                  model = key$model)
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$at, y = .data$prob,
                                       colour = .data$model,
                                       linetype = .data$model,
                                       shape = .data$model)) +
    ggplot2::geom_line(linewidth = linewidth) +
    ggplot2::geom_point(size = point_size) +
    series_scales(x$models, x$models, colors, linetypes, shapes, TRUE,
                  legend_position) +
    ggplot2::expand_limits(y = c(0, 1))
  if (default_axis) {
    p <- p + ggplot2::scale_x_continuous(breaks = at, labels = x$scenarios,
                                         minor_breaks = NULL)
  }
  if (is.null(xlab)) {
    xlab <- "Scenario"
  }
  if (is.null(ylab)) {
    ylab <- default_ylab
  }
  plot_finish(p, title, xlab, ylab, base_size, legend_position)
}
