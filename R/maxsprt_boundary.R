#' Smallest pooled count with a signal of the maximized sequential
#' probability ratio test
#'
#' For each planned analysis, finds the smallest pooled event count for which
#' the log likelihood ratio of the maximized sequential probability ratio
#' test (MaxSPRT) of Kulldorff et al. (2011) reaches its critical value. The
#' critical value is computed so that the probability of a signal at any of
#' the analyses is at most \code{alpha} under the background proportion (or
#' rate). The method is frequentist; it is included for comparison with the
#' Bayesian methods of the package.
#'
#' @details
#' The null hypothesis is that the pooled proportion (or rate) is
#' \code{rate0}, and the alternative hypothesis that it is greater; unlike
#' \code{\link{sprt_boundary}}, no value of the alternative has to be chosen.
#' The log likelihood ratio of a count \eqn{y}{y} at the maximum likelihood
#' estimate is
#' \deqn{y \log\frac{y}{n p_0} + (n - y) \log\frac{n - y}{n (1 - p_0)}}{y *
#' log(y / (n * p0)) + (n - y) * log((n - y) / (n * (1 - p0)))}
#' for \eqn{n}{n} subjects (binomial likelihood) and
#' \deqn{\mu - y + y \log(y / \mu)}{mu - y + y * log(y / mu)}
#' for an exposure \eqn{E}{E} with the expected count
#' \eqn{\mu = E \lambda_0}{mu = E * lambda0} (Poisson likelihood), and 0 if
#' the count does not exceed its expected value. A signal is given if the
#' count is at least \code{min_events} and the log likelihood ratio is at
#' least the critical value.
#'
#' The critical value is the smallest log likelihood ratio that a count can
#' attain at the planned analyses for which the probability of a signal
#' under \code{rate0} is at most \code{alpha}. The candidates are searched by
#' bisection, with the exact probability of \code{\link{bppt_oc}}. As counts
#' are discrete, the probability is usually less than \code{alpha}. Every
#' value between the next smaller candidate (not included) and the critical
#' value gives the same boundary, and other software may return another
#' value of this interval. The critical value depends on the number and the
#' times of the analyses, so \code{n} or \code{exposure} must hold all
#' planned analyses.
#'
#' \code{rate0} is the background proportion or rate that the pooled data
#' have if the study drug has no effect. It is taken as known: if the true
#' background is higher, the probability of a false signal exceeds
#' \code{alpha}.
#'
#' @param n Numbers of subjects of all planned analyses, in increasing order
#'   (binomial likelihood). Give either \code{n} or \code{exposure}.
#' @param exposure Total exposures of all planned analyses, in increasing
#'   order (Poisson likelihood).
#' @param rate0 Pooled event probability (binomial) or rate (Poisson) of the
#'   null hypothesis.
#' @param alpha Largest probability of a signal at any analysis under
#'   \code{rate0}. Not used if \code{llr_crit} is given.
#' @param min_events Smallest count that can give a signal.
#' @param llr_crit Critical value of the log likelihood ratio; computed by
#'   default. A given value (for example, that of the plan when the analyses
#'   take place at other times) does not limit the probability of a signal
#'   under \code{rate0} to \code{alpha}; check the attribute
#'   \code{prob_null} of the result.
#'
#' @return A data frame of class \code{blindssd_boundary} (with \code{print}
#'   and \code{plot} methods) with columns \code{n} (or \code{exposure}),
#'   \code{y_crit} (the smallest count with a signal, \code{NA} if even
#'   \code{n} subjects with the event give none), \code{llr} (the log
#'   likelihood ratio at \code{y_crit}, or at \code{y = n} if \code{y_crit}
#'   is \code{NA}) and \code{llr_below} (at \code{y_crit - 1}, \code{NA} if
#'   \code{y_crit} is \code{NA}). The critical value is the attribute
#'   \code{llr_crit}, and the probability of a signal at any analysis under
#'   \code{rate0} the attribute \code{prob_null}.
#'
#' @references
#' Kulldorff, M., Davis, R. L., Kolczak, M., Lewis, E., Lieu, T. and Platt,
#' R. (2011). A maximized sequential probability ratio test for drug and
#' vaccine safety surveillance. \emph{Sequential Analysis}, 30(1), 58--78.
#' \doi{10.1080/07474946.2011.539924}
#'
#' Kulldorff, M. and Silva, I. R. (2017). Continuous post-market sequential
#' safety surveillance with minimum events to signal. \emph{REVSTAT
#' Statistical Journal}, 15(3), 373--394.
#'
#' @seealso \code{\link{sprt_boundary}}, \code{\link{bppt_boundary}},
#'   \code{\link{bppt_oc}}
#'
#' @examples
#' # background probability 0.05, 10 analyses of up to 400 subjects
#' b <- maxsprt_boundary(n = seq(40, 400, by = 40), rate0 = 0.05)
#' b
#' bppt_oc(b, rate_c = 0.05, rate_d = c(0.05, 0.10, 0.15))
#'
#' @export
maxsprt_boundary <- function(n = NULL, exposure = NULL, rate0, alpha = 0.05,
                             min_events = 1, llr_crit = NULL) {
  if (is.null(n) == is.null(exposure)) {
    stop("Give exactly one of 'n' and 'exposure'.", call. = FALSE)
  }
  binomial <- !is.null(n)
  if (binomial) {
    check_num(n, "n", len = NULL, lower = 1, integer = TRUE)
    size <- round(as.numeric(n))
  } else {
    check_num(exposure, "exposure", len = NULL, lower = 0, lower_open = TRUE)
    size <- as.numeric(exposure)
  }
  size_name <- if (binomial) "n" else "exposure"
  if (length(size) > 1L && any(diff(size) <= 0)) {
    stop("'", size_name, "' must be increasing.", call. = FALSE)
  }
  check_num(rate0, "rate0", lower = 0, upper = if (binomial) 1 else Inf,
            lower_open = TRUE, upper_open = TRUE)
  check_num(min_events, "min_events", lower = 1, integer = TRUE)
  min_events <- round(min_events)

  # boundary and probability of a signal under rate0 for a critical value
  counts <- function(crit) {
    out <- data.frame(size = size,
                      y_crit = maxllr_count(crit, size, rate0, min_events,
                                            binomial))
    names(out)[1L] <- size_name
    out
  }
  prob_null <- function(b) {
    bppt_oc(b, rate_c = rate0, rate_d = rate0,
            allocation = "random")$summary$prob
  }

  if (is.null(llr_crit)) {
    check_num(alpha, "alpha", lower = 0, upper = 1, lower_open = TRUE,
              upper_open = TRUE)
    # the log likelihood ratios that a count can attain. Under rate0, the
    # probability that it reaches u at one analysis is at most exp(-u)
    # (Chernoff), so with u = log(m / alpha) at m analyses the probability
    # is at most alpha, and larger values are not needed
    from <- pmax(floor(size * rate0) + 1, min_events)
    to <- maxllr_count(log(length(size) / alpha), size, rate0, min_events,
                       binomial)
    to[is.na(to)] <- size[is.na(to)]
    cand <- unlist(lapply(which(from <= to), function(j) {
      count_llr(seq(from[j], to[j]), size[j], rate0, binomial = binomial)
    }))
    # positive values that differ by more than rounding errors
    cand <- sort(c(0, cand))
    cand <- cand[-1L][diff(cand) > 1e-9]
    hi <- length(cand)
    if (hi == 0L || prob_null(counts(cand[hi])) > alpha) {
      stop("No critical value keeps the probability of a signal at or below ",
           "'alpha': more subjects or a smaller 'min_events' are needed.",
           call. = FALSE)
    }
    # lo: a candidate with a probability above alpha (0 stands for none)
    lo <- 0L
    while (hi - lo > 1L) {
      mid <- (lo + hi) %/% 2L
      if (prob_null(counts(cand[mid])) <= alpha) {
        hi <- mid
      } else {
        lo <- mid
      }
    }
    llr_crit <- cand[hi]
  }
  check_num(llr_crit, "llr_crit", lower = 0, lower_open = TRUE)
  out <- counts(llr_crit)
  prob <- prob_null(out)
  y_crit <- out$y_crit
  none <- is.na(y_crit)
  out$llr <- count_llr(ifelse(none, size, y_crit), size, rate0,
                       binomial = binomial)
  out$llr_below <- NA_real_
  out$llr_below[!none] <- count_llr(y_crit[!none] - 1, size[!none], rate0,
                                    binomial = binomial)
  attr(out, "method") <- "MaxSPRT"
  attr(out, "llr_crit") <- llr_crit
  attr(out, "prob_null") <- prob
  class(out) <- c("blindssd_boundary", "data.frame")
  out
}
