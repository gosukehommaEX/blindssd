#' Posterior distribution function of the tested quantity on a grid
#'
#' Evaluates the posterior distribution function of the quantity that is
#' compared with the critical value at points that cover the credible
#' interval widened by half its width on each side, and the critical value,
#' within the range of the quantity. The points are equally spaced on the
#' original scale, also for ratios: on the logarithmic scale, a lower limit
#' of the interval next to 0 (as for LL_BERN when part of the posterior is
#' concentrated near 0) would spread the points over many orders of
#' magnitude. The critical value and the limits of the credible interval
#' are points of the grid; equally spaced points within \code{1e-6} times
#' the width of the interval of them are dropped, except the limits of the
#' range. At the limits of the range, the distribution function is 0 and 1
#' and \code{cdf} is not called (the distribution functions of ratios are
#' functions of their logarithms).
#'
#' @param cdf Function that returns the posterior distribution function at
#'   a vector of increasing points within the range.
#' @param lower,upper Limits of the credible interval, within the range.
#' @param x0 Critical value.
#' @param lim Range of the quantity (\code{c(0, Inf)} for ratios and
#'   rates).
#' @param n Number of equally spaced points.
#'
#' @return A data frame with the points \code{x} and the distribution
#'   function \code{cdf} (made nondecreasing), or \code{NULL} when the
#'   credible interval is not available or reaches a limit of the range.
#' @keywords internal
#' @noRd
post_grid <- function(cdf, lower, upper, x0, lim = c(0, Inf), n = 101L) {
  if (!isTRUE(is.finite(lower) && is.finite(upper) && upper > lower &&
              lower > lim[1L] && upper < lim[2L])) {
    return(NULL)
  }
  w <- upper - lower
  keep <- c(x0, lower, upper)
  lo <- max(lim[1L], min(lower - w / 2, x0 - w / 10))
  hi <- min(lim[2L], max(upper + w / 2, x0 + w / 10))
  s <- seq(lo, hi, length.out = n)
  inside <- s > lim[1L] & s < lim[2L]
  near <- inside & rowSums(abs(outer(s, keep, "-")) < 1e-6 * w) > 0
  x <- sort(unique(c(s[!near], keep)))
  inside <- x > lim[1L] & x < lim[2L]
  p <- as.numeric(x >= lim[2L])
  p[inside] <- cdf(x[inside])
  data.frame(x = x, cdf = cummax(pmin(pmax(p, 0), 1)))
}
