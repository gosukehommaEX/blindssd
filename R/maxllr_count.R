#' Smallest pooled count that reaches a value of the maximized log
#' likelihood ratio
#'
#' The maximized log likelihood ratio (\code{count_llr} without
#' \code{rate1}) increases strictly with the count above the expected value
#' under \code{rate0}, so the count is found by bisection.
#'
#' @param llr_crit Critical value of the log likelihood ratio (positive).
#' @param size Numbers of subjects (binomial likelihood) or exposures
#'   (Poisson likelihood).
#' @param rate0 Event probability or rate of the null hypothesis.
#' @param min_events Smallest count that can give a signal.
#' @param binomial Logical; binomial or Poisson likelihood.
#'
#' @return A numeric vector of the length of \code{size}, \code{NA} where no
#'   count up to the number of subjects reaches \code{llr_crit} and
#'   \code{min_events}.
#' @keywords internal
#' @noRd
maxllr_count <- function(llr_crit, size, rate0, min_events = 1,
                         binomial = TRUE) {
  # the tolerance is for rounding errors when llr_crit is the log likelihood
  # ratio of a count
  reached <- function(y, s) {
    count_llr(y, s, rate0, binomial = binomial) >= llr_crit - 1e-9
  }
  # lo: a count without a signal; hi: a count with a signal
  lo <- floor(size * rate0)
  none <- rep(FALSE, length(size))
  if (binomial) {
    hi <- size
    none <- !reached(hi, size)
  } else {
    hi <- lo + 1
    repeat {
      j <- which(!reached(hi, size))
      if (length(j) == 0L) {
        break
      }
      lo[j] <- hi[j]
      hi[j] <- 2 * hi[j]
    }
  }
  repeat {
    j <- which(!none & hi - lo > 1)
    if (length(j) == 0L) {
      break
    }
    mid <- floor((lo[j] + hi[j]) / 2)
    s <- reached(mid, size[j])
    hi[j[s]] <- mid[s]
    lo[j[!s]] <- mid[!s]
  }
  y <- pmax(hi, min_events)
  if (binomial) {
    none <- none | y > size
  }
  y[none] <- NA_real_
  y
}
