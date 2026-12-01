#' Smallest pooled count with a BPPT signal
#'
#' For each number of subjects (or total exposure), finds the smallest
#' pooled event count for which the posterior probability of
#' \code{\link{bppt_post}} exceeds \code{cutoff}: the stopping boundaries
#' for harm of Ball (2011) and the Bayesian safety boundary of Ye et al.
#' (2020).
#'
#' @details
#' The posterior distribution of the pooled proportion (or rate) increases
#' stochastically with the count, so the posterior probability increases
#' with the count, and the smallest count with a signal is found by
#' bisection. For the binomial likelihood, the counts 0 to \code{n} are
#' searched, and \code{y_crit} is \code{NA} if even \code{n} subjects with
#' the event give no signal; for the Poisson likelihood a signal is always
#' reached. The boundary can be passed to \code{\link{bppt_oc}}.
#'
#' @param n Numbers of subjects (binomial likelihood). Give either \code{n}
#'   or \code{exposure}.
#' @param exposure Total exposures (Poisson likelihood).
#' @param prior,crit,cutoff Prior parameters, critical value and posterior
#'   probability threshold, as in \code{\link{bppt_post}}.
#'
#' @return A data frame of class \code{blindssd_boundary} (with \code{print} and
#'   \code{plot} methods) with columns \code{n} (or \code{exposure}),
#'   \code{y_crit} (the smallest count with a signal, \code{NA} if there is
#'   none), \code{prob} (the posterior probability at \code{y_crit}, or at
#'   \code{y = n} if \code{y_crit} is \code{NA}) and \code{prob_below} (at
#'   \code{y_crit - 1}, \code{NA} if \code{y_crit} is 0 or \code{NA}), as
#'   \code{\link{signal_count}}.
#'
#' @references
#' Ball, G. (2011). Continuous safety monitoring for randomized controlled
#' clinical trials with blinded treatment information. Part 4: One method.
#' \emph{Contemporary Clinical Trials}, 32(Suppl. 1), S11--S17.
#' \doi{10.1016/j.cct.2011.05.008}
#'
#' Ye, J., Wen, S., Schoenfelder, J. and Islam, S. (2020). Quantitative
#' safety monitoring in clinical trials: application of multiple statistical
#' methodologies for infrequent events. \emph{Therapeutic Innovation &
#' Regulatory Science}, 54, 1175--1184. \doi{10.1007/s43441-020-00142-2}
#'
#' @seealso \code{\link{bppt_post}}, \code{\link{bppt_oc}}
#'
#' @examples
#' # Ball (2011), Table 1: prior Beta(2, 18) (mean 0.10 from 20 subjects),
#' # signal if P(theta > 0.10) > 0.8, checked for every pair of subjects
#' b <- bppt_boundary(n = seq(20, 198, by = 2), prior = c(2, 18),
#'                    crit = 0.10, cutoff = 0.8)
#' head(b)
#'
#' @export
bppt_boundary <- function(n = NULL, exposure = NULL, prior, crit,
                          cutoff = 0.95) {
  if (is.null(n) == is.null(exposure)) {
    stop("Give exactly one of 'n' and 'exposure'.", call. = FALSE)
  }
  binomial <- !is.null(n)
  if (binomial) {
    check_num(n, "n", len = NULL, lower = 1, integer = TRUE)
    check_num(crit, "crit", lower = 0, upper = 1, lower_open = TRUE,
              upper_open = TRUE)
    size <- round(n)
  } else {
    check_num(exposure, "exposure", len = NULL, lower = 0, lower_open = TRUE)
    check_num(crit, "crit", lower = 0, lower_open = TRUE)
    size <- exposure
  }
  check_num(prior, "prior", len = 2L, lower = 0, lower_open = TRUE)
  check_num(cutoff, "cutoff", lower = 0, upper = 1, lower_open = TRUE,
            upper_open = TRUE)
  size <- as.numeric(size)
  a <- prior[[1L]]
  b <- prior[[2L]]
  crit <- crit[[1L]]
  prob_at <- function(y, s) {
    if (binomial) {
      pbeta(crit, a + y, b + s - y, lower.tail = FALSE)
    } else {
      pgamma(crit, a + y, b + s, lower.tail = FALSE)
    }
  }
  m <- length(size)
  # lo: a count without a signal (-1 stands for "below 0"); hi: a count with
  # a signal
  lo <- rep(-1, m)
  none <- rep(FALSE, m)
  if (binomial) {
    hi <- size
    none <- !(prob_at(hi, size) > cutoff)
  } else {
    hi <- rep(1, m)
    for (i in seq_len(60L)) {
      s <- prob_at(hi, size) > cutoff
      if (all(s)) {
        break
      }
      lo[!s] <- hi[!s]
      hi[!s] <- 2 * hi[!s]
    }
    if (!all(prob_at(hi, size) > cutoff)) {
      stop("No signal up to a count of ", max(hi), ".", call. = FALSE)
    }
  }
  repeat {
    j <- which(!none & hi - lo > 1)
    if (length(j) == 0L) {
      break
    }
    mid <- floor((lo[j] + hi[j]) / 2)
    s <- prob_at(mid, size[j]) > cutoff
    hi[j[s]] <- mid[s]
    lo[j[!s]] <- mid[!s]
  }
  y_crit <- ifelse(none, NA_real_, hi)
  prob <- prob_at(ifelse(none, size, hi), size)
  prob_below <- rep(NA_real_, m)
  has_below <- !none & hi > 0
  prob_below[has_below] <- prob_at(hi[has_below] - 1, size[has_below])
  out <- data.frame(size = size, y_crit = y_crit, prob = prob,
                    prob_below = prob_below)
  names(out)[1L] <- if (binomial) "n" else "exposure"
  attr(out, "method") <- "BPPT"
  class(out) <- c("blindssd_boundary", "data.frame")
  out
}
