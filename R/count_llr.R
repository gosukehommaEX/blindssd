#' Log likelihood ratio of a pooled count
#'
#' The log likelihood ratio of the simple hypotheses \code{rate1} and
#' \code{rate0} (SPRT) or, without \code{rate1}, the maximized log
#' likelihood ratio of a rate above \code{rate0} and \code{rate0} (MaxSPRT),
#' which is 0 if the count does not exceed its expected value under
#' \code{rate0}.
#'
#' @param y Event counts.
#' @param size Numbers of subjects (binomial likelihood) or exposures
#'   (Poisson likelihood), of the length of \code{y} or of length 1.
#' @param rate0 Event probability or rate of the null hypothesis.
#' @param rate1 Event probability or rate of the alternative hypothesis, or
#'   \code{NULL} for the maximized log likelihood ratio.
#' @param binomial Logical; binomial or Poisson likelihood.
#'
#' @return A numeric vector of the length of \code{y}.
#' @keywords internal
#' @noRd
count_llr <- function(y, size, rate0, rate1 = NULL, binomial = TRUE) {
  size <- rep_len(size, length(y))
  if (!is.null(rate1)) {
    if (binomial) {
      return(y * log(rate1 / rate0) +
               (size - y) * (log1p(-rate1) - log1p(-rate0)))
    }
    return(y * log(rate1 / rate0) - size * (rate1 - rate0))
  }
  out <- numeric(length(y))
  # the maximum likelihood estimate is y / size above rate0
  j <- which(y > size * rate0)
  yj <- y[j]
  sj <- size[j]
  if (binomial) {
    # subjects without the event; x * log(x) is 0 at x = 0
    x <- sj - yj
    part <- numeric(length(j))
    pos <- x > 0
    part[pos] <- x[pos] * (log(x[pos] / sj[pos]) - log1p(-rate0))
    out[j] <- yj * log(yj / (sj * rate0)) + part
  } else {
    mu <- sj * rate0
    out[j] <- mu - yj + yj * log(yj / mu)
  }
  out
}
