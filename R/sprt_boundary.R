#' Smallest pooled count with a signal of the sequential probability ratio
#' test
#'
#' For each number of subjects (or total exposure), finds the smallest
#' pooled event count for which the log likelihood ratio of the sequential
#' probability ratio test (SPRT) of Wald reaches its upper boundary, as used
#' for blinded safety data by Yao et al. (2013) and Ye et al. (2020). The
#' method is frequentist; it is included for comparison with the Bayesian
#' methods of the package.
#'
#' @details
#' The pooled proportion (or rate) is \code{rate0} under the null hypothesis
#' and \code{rate1} under the alternative hypothesis. The log likelihood
#' ratio of a count \eqn{y}{y} is
#' \deqn{y \log\frac{p_1 (1 - p_0)}{p_0 (1 - p_1)} -
#' n \log\frac{1 - p_0}{1 - p_1}}{y * log(p1 * (1 - p0) / (p0 * (1 - p1))) -
#' n * log((1 - p0) / (1 - p1))}
#' for \eqn{n}{n} subjects (binomial likelihood) and
#' \deqn{y \log\frac{\lambda_1}{\lambda_0} - E (\lambda_1 - \lambda_0)}{y *
#' log(lambda1 / lambda0) - E * (lambda1 - lambda0)}
#' for an exposure \eqn{E}{E} (Poisson likelihood). A signal is given if it
#' is at least \eqn{\log((1 - \beta) / \alpha)}{log((1 - beta) / alpha)}.
#'
#' Only the upper boundary is used: a trial is never declared safe, and the
#' monitoring goes on until the end of the trial. The probability of a
#' signal at any analysis under \code{rate0} is then at most
#' \eqn{\alpha / (1 - \beta)}{alpha / (1 - beta)}, whatever the number and
#' the times of the analyses.
#'
#' \code{rate0} and \code{rate1} are \emph{pooled} proportions or rates. For
#' a randomization ratio \eqn{k:1}{k:1} of study drug to control, a control
#' rate \eqn{r_c}{r_c} and a relative risk \eqn{R}{R}, the pooled rate is
#' \eqn{r_c (1 + k R) / (1 + k)}{r_c * (1 + k * R) / (1 + k)}: with
#' \eqn{k = 1}{k = 1}, a doubled risk on study drug raises the pooled rate by
#' a factor of 1.5 only.
#'
#' The boundary can be passed to \code{\link{bppt_oc}} for the exact
#' probability of a signal.
#'
#' @param n Numbers of subjects (binomial likelihood). Give either \code{n}
#'   or \code{exposure}.
#' @param exposure Total exposures (Poisson likelihood).
#' @param rate0,rate1 Pooled event probability (binomial) or rate (Poisson)
#'   of the null and of the alternative hypothesis, \code{rate1} greater than
#'   \code{rate0}.
#' @param alpha,beta Nominal error probabilities of the test, with a sum
#'   less than 1. Not used if \code{llr_crit} is given.
#' @param llr_crit Critical value of the log likelihood ratio;
#'   \code{log((1 - beta) / alpha)} by default.
#'
#' @return A data frame of class \code{blindssd_boundary} (with \code{print}
#'   and \code{plot} methods) with columns \code{n} (or \code{exposure}),
#'   \code{y_crit} (the smallest count with a signal, \code{NA} if even
#'   \code{n} subjects with the event give none), \code{llr} (the log
#'   likelihood ratio at \code{y_crit}, or at \code{y = n} if \code{y_crit}
#'   is \code{NA}) and \code{llr_below} (at \code{y_crit - 1}, \code{NA} if
#'   \code{y_crit} is \code{NA}). The critical value is the attribute
#'   \code{llr_crit}.
#'
#' @references
#' Wald, A. (1945). Sequential tests of statistical hypotheses. \emph{The
#' Annals of Mathematical Statistics}, 16(2), 117--186.
#' \doi{10.1214/aoms/1177731118}
#'
#' Yao, B., Zhu, L., Jiang, Q. and Xia, H. A. (2013). Safety monitoring in
#' clinical trials. \emph{Pharmaceutics}, 5(1), 94--106.
#' \doi{10.3390/pharmaceutics5010094}
#'
#' Ye, J., Wen, S., Schoenfelder, J. and Islam, S. (2020). Quantitative
#' safety monitoring in clinical trials: application of multiple statistical
#' methodologies for infrequent events. \emph{Therapeutic Innovation &
#' Regulatory Science}, 54, 1175--1184. \doi{10.1007/s43441-020-00142-2}
#'
#' @seealso \code{\link{maxsprt_boundary}}, \code{\link{bppt_boundary}},
#'   \code{\link{bppt_oc}}
#'
#' @examples
#' # background probability 0.05, doubled risk on study drug with 1:1
#' # randomization, 10 analyses of up to 400 subjects
#' b <- sprt_boundary(n = seq(40, 400, by = 40), rate0 = 0.05,
#'                    rate1 = 0.05 * (1 + 2) / 2)
#' b
#' bppt_oc(b, rate_c = 0.05, rate_d = c(0.05, 0.10, 0.15))
#'
#' @export
sprt_boundary <- function(n = NULL, exposure = NULL, rate0, rate1,
                          alpha = 0.05, beta = 0.1, llr_crit = NULL) {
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
  upper <- if (binomial) 1 else Inf
  check_num(rate0, "rate0", lower = 0, upper = upper, lower_open = TRUE,
            upper_open = TRUE)
  check_num(rate1, "rate1", lower = rate0, upper = upper, lower_open = TRUE,
            upper_open = TRUE)
  if (is.null(llr_crit)) {
    check_num(alpha, "alpha", lower = 0, upper = 1, lower_open = TRUE,
              upper_open = TRUE)
    check_num(beta, "beta", lower = 0, upper = 1 - alpha, lower_open = TRUE,
              upper_open = TRUE)
    llr_crit <- log((1 - beta) / alpha)
  }
  check_num(llr_crit, "llr_crit", lower = 0, lower_open = TRUE)
  # llr = y * slope - size * drift
  drift <- -count_llr(0, 1, rate0, rate1, binomial)
  slope <- count_llr(1, 1, rate0, rate1, binomial) + drift
  # the tolerance is for rounding errors when a count lies on the line
  y_crit <- ceiling((llr_crit + size * drift) / slope - 1e-9)
  none <- binomial & y_crit > size
  llr <- count_llr(ifelse(none, size, y_crit), size, rate0, rate1, binomial)
  llr_below <- count_llr(y_crit - 1, size, rate0, rate1, binomial)
  y_crit[none] <- NA_real_
  llr_below[none] <- NA_real_
  out <- data.frame(size = size, y_crit = y_crit, llr = llr,
                    llr_below = llr_below)
  names(out)[1L] <- if (binomial) "n" else "exposure"
  attr(out, "method") <- "SPRT"
  attr(out, "llr_crit") <- llr_crit
  class(out) <- c("blindssd_boundary", "data.frame")
  out
}
