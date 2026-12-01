#' Plot the posterior distribution of the tested quantity
#'
#' Draws with ggplot2 the posterior density (\code{type = "density"}) or the
#' posterior distribution function (\code{type = "cdf"}) of the quantity
#' that is compared with the critical value \code{rr0}: the rate ratio, the
#' ratio of the cumulative incidences, the study drug rate or probability,
#' the metric of \code{\link{canary_post}} or the pooled proportion or rate
#' of \code{\link{bppt_post}}. The critical value is drawn as a solid
#' vertical line and the equal-tailed credible interval as dashed vertical
#' lines. The posterior probability above the critical value is the shaded
#' area under the density, or the thick segment between the distribution
#' function and 1 at the critical value. The axis and the legend write the
#' tested quantity as a mathematical expression (for example
#' \eqn{\theta_d}{theta_d} for \code{theta_d} or \eqn{RR(t^*)}{RR(t*)} for
#' \code{RR(t_star)}).
#'
#' The distribution function is taken from the element \code{post_cdf} of
#' \code{x}, which the posterior functions compute with
#' \code{details = TRUE} at about 100 equally spaced points (41 points for
#' \code{\link{llbern_post}}, whose distribution function takes longer to
#' evaluate) on the credible interval widened by half its width on each
#' side (not below 0 for a positive quantity), together with the critical
#' value and the limits of the interval. The curves are drawn from the
#' monotone interpolating cubic spline of these values of
#' \code{\link[stats]{splinefun}} with method \code{"hyman"}, which is
#' smooth where its slopes are not adjusted to keep it monotone, and the
#' density is its derivative. The equally spaced points within half their
#' spacing of the critical value or a limit of the interval are not used,
#' because unevenly spaced points make the derivative wiggle. This also
#' drops the point 0 next to a lower limit of the interval near 0 (as when
#' part of the posterior is concentrated near 0, for example with
#' \code{\link{llbern_post}}), so that the curves start at that limit.
#'
#' @param x An object of class \code{blindssd_post}, computed with
#'   \code{details = TRUE}.
#' @param type \code{"density"} or \code{"cdf"}.
#' @param fill Logical; if \code{TRUE}, the area under the density above the
#'   critical value is shaded (not used for \code{type = "cdf"}).
#' @param title Title of the plot, or \code{NULL} for none.
#' @param xlab,ylab Axis labels, character strings or expressions;
#'   \code{NULL} for the defaults (the tested quantity, and the posterior
#'   density or distribution function).
#' @param base_size Base font size in points of
#'   \code{\link[ggplot2]{theme_bw}}.
#' @param legend_position Position of the legend: \code{"bottom"},
#'   \code{"top"}, \code{"left"}, \code{"right"} or \code{"none"}.
#' @param colors Colors of the curve, the critical value, the credible
#'   interval and the posterior probability above the critical value (in
#'   this order), or \code{NULL} for black and the vermillion, blue and sky
#'   blue of the Okabe-Ito palette.
#' @param linetypes Line types of the curve, the critical value and the
#'   credible interval, or \code{NULL} for \code{"solid"}, \code{"solid"}
#'   and \code{"dashed"}.
#' @param linewidth Width of the lines in millimeters.
#' @param ... Not used.
#'
#' @return A ggplot object, which is drawn when printed and can be changed
#'   with ggplot2 functions (for example
#'   \code{plot(fit) + ggplot2::coord_cartesian(xlim = c(0, 3))}).
#'
#' @seealso \code{\link{bdribs_post}}, \code{\link{binbeta_post}},
#'   \code{\link{multibin_post}}, \code{\link{canary_post}},
#'   \code{\link{expbern_post}}, \code{\link{llbern_post}},
#'   \code{\link{exptime_post}}, \code{\link{mapbern_post}},
#'   \code{\link{bppt_post}}, \code{\link{print.blindssd_post}}
#'
#' @examples
#' fit <- bdribs_post(y = 5, exposure = 500, k = 2, lambda_hp = 18 / 4000,
#'                    pt_hp = 4000)
#' plot(fit)
#' plot(fit, type = "cdf", title = "BDRIBS", legend_position = "right")
#'
#' @export
plot.blindssd_post <- function(x, type = c("density", "cdf"), fill = TRUE,
                           title = NULL, xlab = NULL, ylab = NULL,
                           base_size = 11, legend_position = "bottom",
                           colors = NULL, linetypes = NULL,
                           linewidth = 0.6, ...) {
  check_dots(...)
  type <- match.arg(type)
  pc <- x$post_cdf
  if (is.null(pc)) {
    stop("The posterior distribution function is not available; fit the ",
         "model with details = TRUE.", call. = FALSE)
  }
  if (!isTRUE(fill) && !isFALSE(fill)) {
    stop("'fill' must be TRUE or FALSE.", call. = FALSE)
  }
  check_num(linewidth, "linewidth", lower = 0, lower_open = TRUE)
  col <- plot_values(colors, c(curve = "#000000", critical = "#D55E00",
                               interval = "#0072B2", area = "#56B4E9"),
                     "colors")
  lty <- plot_values(linetypes, c(curve = "solid", critical = "solid",
                                  interval = "dashed"), "linetypes")
  # summaries of the tested quantity: the study drug parameter when it is
  # tested (exptime_post(), binbeta_post() and mapbern_post() with rate0),
  # otherwise the quantity summarized in rr
  tested_rate <- !is.null(x$rate_name) && identical(x$rr_label, x$rate_name)
  ci <- unname((if (tested_rate) x$rate else x$rr)[c("lower", "upper")])
  x0 <- x$rr0
  density <- type == "density"
  # the points of post_cdf nearest to the critical value and the limits of
  # the interval are used, and the equally spaced points within half their
  # spacing of these are not: unevenly spaced points make the derivative of
  # the spline wiggle, and 0 next to a tiny lower limit of the interval
  # would make it steep
  key <- vapply(c(x0, ci), function(v) which.min(abs(pc$x - v)), integer(1))
  h <- stats::median(diff(pc$x))
  near <- rowSums(abs(outer(pc$x, pc$x[key], "-")) < h / 2) > 0
  use <- !near | seq_len(nrow(pc)) %in% key
  f <- stats::splinefun(pc$x[use], pc$cdf[use], method = "hyman")
  lim <- range(pc$x[use])
  xx <- sort(unique(c(seq(lim[1L], lim[2L], length.out = 501L), x0, ci)))
  xx <- xx[xx >= lim[1L] & xx <= lim[2L]]
  yy <- if (density) pmax(f(xx, deriv = 1L), 0) else
    pmin(pmax(f(xx), 0), 1)
  d <- data.frame(x = xx, y = yy)

  # legend labels; the probability is the plotmath expression
  # P(lab > x0 ~ "|" ~ data) == prob, built with call() (R CMD check would
  # look for a function P in bquote())
  lab <- plot_label(x)
  x0_text <- format(signif(x0, 4))
  given <- call("~", call("~", call(">", lab, x0_text), "|"), quote(data))
  labels <- list(
    critical = paste("Critical value", x0_text),
    probability = call("==", call("P", given), format(signif(x$prob, 3))),
    interval = paste0(format(100 * x$level), "% credible interval"))
  items <- if (density) c("critical", "interval") else
    c("critical", "probability", "interval")
  item_col <- c(critical = col[["critical"]], probability = col[["area"]],
                interval = col[["interval"]])
  item_lty <- c(critical = lty[["critical"]], probability = "solid",
                interval = lty[["interval"]])

  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$x, y = .data$y))
  if (density && fill) {
    up <- d[d$x >= x0, ]
    up$lo <- 0
    up$item <- "probability"
    p <- p +
      ggplot2::geom_ribbon(data = up,
                           mapping = ggplot2::aes(x = .data$x,
                                                  ymin = .data$lo,
                                                  ymax = .data$y,
                                                  fill = .data$item),
                           alpha = 0.5, inherit.aes = FALSE) +
      ggplot2::scale_fill_manual(name = NULL,
                                 values = c(probability = col[["area"]]),
                                 labels = as.expression(
                                   unname(labels["probability"])))
  }
  vl <- data.frame(x = c(x0, ci), item = c("critical", "interval",
                                           "interval"))
  p <- p +
    ggplot2::geom_line(colour = col[["curve"]], linetype = lty[["curve"]],
                       linewidth = linewidth) +
    ggplot2::geom_vline(data = vl,
                        mapping = ggplot2::aes(xintercept = .data$x,
                                               colour = .data$item,
                                               linetype = .data$item),
                        linewidth = linewidth, key_glyph = "path")
  if (!density) {
    # the probability above the critical value: from F(x0) to 1
    seg <- data.frame(x = x0, y = f(x0), yend = 1, item = "probability")
    p <- p +
      ggplot2::geom_segment(data = seg,
                            mapping = ggplot2::aes(x = .data$x,
                                                   xend = .data$x,
                                                   y = .data$y,
                                                   yend = .data$yend,
                                                   colour = .data$item,
                                                   linetype = .data$item),
                            linewidth = 2 * linewidth, inherit.aes = FALSE,
                            key_glyph = "path")
  }
  item_labels <- as.expression(unname(labels[items]))
  key_width <- linewidth * ifelse(items == "probability", 2, 1)
  p <- p +
    ggplot2::scale_colour_manual(name = NULL, values = item_col[items],
                                 limits = items, labels = item_labels) +
    ggplot2::scale_linetype_manual(name = NULL, values = item_lty[items],
                                   limits = items, labels = item_labels) +
    ggplot2::guides(colour = ggplot2::guide_legend(
                      order = 1, override.aes = list(linewidth = key_width)),
                    linetype = ggplot2::guide_legend(order = 1),
                    fill = ggplot2::guide_legend(order = 2)) +
    ggplot2::expand_limits(y = if (density) 0 else c(0, 1))
  if (is.null(xlab)) {
    xlab <- as.expression(lab)
  }
  if (is.null(ylab)) {
    ylab <- if (density) "Posterior density" else
      "Posterior distribution function"
  }
  plot_finish(p, title, xlab, ylab, base_size, legend_position)
}
