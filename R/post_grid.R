#' Posterior distribution function of the tested quantity on a grid
#'
#' Evaluates the posterior distribution function of the quantity that is
#' compared with the critical value at points that cover the credible
#' interval widened by half its width on each side, and the critical value.
#' The points are equally spaced on the logarithmic scale for ratios and on
#' the original scale otherwise. The critical value and the limits of the
#' credible interval are points of the grid; equally spaced points within
#' \code{1e-6} times the width of the interval of them are dropped.
#'
#' @param cdf Function that returns the posterior distribution function at
#'   a vector of increasing points.
#' @param lower,upper Limits of the credible interval.
#' @param x0 Critical value.
#' @param scale \code{"log"} or \code{"linear"}.
#' @param lim Range of the quantity.
#' @param n Number of equally spaced points.
#'
#' @return A data frame with the points \code{x} and the distribution
#'   function \code{cdf} (made nondecreasing), or \code{NULL} when the
#'   credible interval is not available.
#' @keywords internal
#' @noRd
post_grid <- function(cdf, lower, upper, x0, scale, lim = c(0, Inf),
                      n = 101L) {
  pos <- scale == "log"
  if (!isTRUE(is.finite(lower) && is.finite(upper) && upper > lower &&
              (!pos || lower > 0))) {
    return(NULL)
  }
  tr <- if (pos) log else identity
  inv <- if (pos) exp else identity
  ends <- tr(c(lower, upper))
  w <- ends[2L] - ends[1L]
  keep <- tr(c(x0, lower, upper))
  lo <- max(tr(lim[1L]), min(ends[1L] - w / 2, keep[1L] - w / 10))
  hi <- min(tr(lim[2L]), max(ends[2L] + w / 2, keep[1L] + w / 10))
  s <- seq(lo, hi, length.out = n)
  near <- rowSums(abs(outer(s, keep, "-")) < 1e-6 * w) > 0
  x <- sort(unique(c(inv(s[!near]), x0, lower, upper)))
  p <- cdf(x)
  data.frame(x = x, cdf = cummax(pmin(pmax(p, 0), 1)))
}
