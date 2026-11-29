#' Plot the posterior distribution of the tested quantity
#'
#' Draws the posterior density (\code{type = "density"}) or the posterior
#' distribution function (\code{type = "cdf"}) of the quantity that is
#' compared with the critical value \code{rr0}: the rate ratio, the ratio of
#' the cumulative incidences, the study drug rate or probability, the metric
#' of \code{\link{canary_post}} or the pooled proportion or rate of
#' \code{\link{bppt_post}}. The critical value is drawn as a solid vertical
#' line, the posterior probability above it as the shaded area under the
#' density, and the equal-tailed credible interval as dashed vertical lines.
#'
#' The distribution function is taken from the element \code{post_cdf} of
#' \code{x}, which the posterior functions compute with
#' \code{details = TRUE} at about 100 points (41 points for
#' \code{\link{llbern_post}}, whose distribution function takes longer to
#' evaluate) on the credible interval widened by half its width on each
#' side. The curves are drawn from a monotone interpolating spline of these
#' values (\code{\link[stats]{splinefun}} with method \code{"monoH.FC"}), and
#' the density is its derivative.
#'
#' @param x An object of class \code{bssd_post}, computed with
#'   \code{details = TRUE}.
#' @param type \code{"density"} or \code{"cdf"}.
#' @param ... Further graphical arguments of \code{\link[graphics]{plot}},
#'   which replace the defaults (for example \code{xlab}, \code{xlim},
#'   \code{main} or \code{log = "x"}).
#'
#' @return \code{x}, invisibly.
#'
#' @seealso \code{\link{bdribs_post}}, \code{\link{binbeta_post}},
#'   \code{\link{multibin_post}}, \code{\link{canary_post}},
#'   \code{\link{expbern_post}}, \code{\link{llbern_post}},
#'   \code{\link{exptime_post}}, \code{\link{mapbern_post}},
#'   \code{\link{bppt_post}}, \code{\link{print.bssd_post}}
#'
#' @examples
#' fit <- bdribs_post(y = 5, exposure = 500, k = 2, lambda_hp = 18 / 4000,
#'                    pt_hp = 4000)
#' plot(fit)
#' plot(fit, type = "cdf")
#'
#' @export
plot.bssd_post <- function(x, type = c("density", "cdf"), ...) {
  type <- match.arg(type)
  pc <- x$post_cdf
  if (is.null(pc)) {
    stop("The posterior distribution function is not available; fit the ",
         "model with details = TRUE.", call. = FALSE)
  }
  # summaries of the tested quantity: the study drug parameter when it is
  # tested (exptime_post(), binbeta_post() and mapbern_post() with rate0),
  # otherwise the quantity summarized in rr
  tested_rate <- !is.null(x$rate_name) && identical(x$rr_label, x$rate_name)
  ci <- unname((if (tested_rate) x$rate else x$rr)[c("lower", "upper")])
  x0 <- x$rr0
  f <- stats::splinefun(pc$x, pc$cdf, method = "monoH.FC")
  # points between those of post_cdf, with the same spacing (logarithmic for
  # ratios)
  xx <- stats::approx(seq_along(pc$x), pc$x, n = 501L)$y
  if (type == "density") {
    yy <- pmax(f(xx, deriv = 1L), 0)
    ylab <- "Posterior density"
    ylim <- c(0, max(yy))
  } else {
    yy <- pmin(pmax(f(xx), 0), 1)
    ylab <- "Posterior distribution function"
    ylim <- c(0, 1)
  }
  args <- list(x = xx, y = yy, type = "n", xlab = x$rr_label, ylab = ylab,
               ylim = ylim)
  dots <- list(...)
  args[names(dots)] <- dots
  do.call(graphics::plot, args)
  if (type == "density") {
    up <- xx > x0
    graphics::polygon(c(x0, x0, xx[up], max(xx)),
                      c(0, max(f(x0, deriv = 1L), 0), yy[up], 0),
                      col = "grey85", border = NA)
  }
  graphics::lines(xx, yy)
  graphics::abline(v = x0)
  graphics::abline(v = ci, lty = 2)
  lab <- c(sprintf("Critical value %s", format(signif(x0, 4))),
           sprintf("P(%s > %s | data) = %s", x$rr_label,
                   format(signif(x0, 4)), format(signif(x$prob, 3))),
           sprintf("%s%% credible interval", format(100 * x$level)))
  # the legend of the density is put on the side away from most of the
  # posterior mass; the distribution function is low on the left
  pos <- if (type == "cdf" || f(mean(range(xx))) <= 0.5) "topleft" else
    "topright"
  if (type == "density") {
    graphics::legend(pos, legend = lab, lty = c(1, NA, 2),
                     fill = c(NA, "grey85", NA), border = NA, bty = "n")
  } else {
    graphics::legend(pos, legend = lab, lty = c(1, NA, 2), bty = "n")
  }
  invisible(x)
}
