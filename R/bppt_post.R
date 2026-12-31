#' Posterior of the pooled event proportion or rate (BPPT)
#'
#' Computes the posterior probability that the event proportion or rate,
#' pooled over the blinded arms, exceeds a critical value: the Bayesian
#' posterior probability threshold (BPPT) method of Ball (2011) for the
#' proportion of subjects with the event and of Ye et al. (2020) for the
#' proportion and for the event rate per unit of exposure.
#'
#' @details
#' With \code{n} subjects of whom \code{y} had the event, the pooled
#' proportion \eqn{\theta}{theta} has the prior
#' \eqn{\mathrm{Beta}(a, b)}{Beta(a, b)} and the posterior
#' \eqn{\mathrm{Beta}(a + y, b + n - y)}{Beta(a + y, b + n - y)}; with
#' \code{y} events in the total exposure \code{exposure}, the pooled rate
#' \eqn{\lambda}{lambda} has the prior
#' \eqn{\mathrm{Gamma}(a, b)}{Gamma(a, b)} (shape and rate) and the posterior
#' \eqn{\mathrm{Gamma}(a + y, b + \mathrm{exposure})}{Gamma(a + y, b + exposure)}.
#' A signal is declared when
#' \eqn{P(\theta > \mathrm{crit} \mid y) > }{P(theta > crit | y) > }
#' \code{cutoff}. The method does not use the two-arm structure of the blinded
#' data: the critical value is a proportion or rate that would be of concern
#' for the pooled arms, determined from historical data of the control
#' treatment. Ball (2011) sets the prior to \eqn{a + b = m}{a + b = m}, the
#' minimum sample size, with mean \code{crit}; Ball (2011) and Ye et al.
#' (2020) signal when the probability is at least the threshold, which
#' differs from the rule here only when the probability equals
#' \code{cutoff} exactly.
#'
#' @param y Number of subjects with the event (binomial likelihood) or number
#'   of events (Poisson likelihood), a non-negative integer.
#' @param n Number of subjects (binomial likelihood). Give either \code{n} or
#'   \code{exposure}.
#' @param exposure Total exposure, for example in patient-years (Poisson
#'   likelihood).
#' @param prior Parameters of the prior: \code{c(shape1, shape2)} of the Beta
#'   prior of the proportion, or \code{c(shape, rate)} of the Gamma prior of
#'   the rate.
#' @param crit Critical value of the pooled proportion or rate.
#' @param cutoff Posterior probability threshold for a signal.
#' @param level Probability of the equal-tailed credible interval.
#'
#' @return An object of class \code{blindssd_post} with model \code{"BPPT"}: the
#'   posterior probability \code{prob}, the logical \code{signal}, the
#'   posterior summary \code{rr} (mean, median and credible interval) of the
#'   pooled proportion \code{theta} or rate \code{lambda}, the parameters of
#'   the posterior in \code{posterior}, its distribution function on a grid
#'   in \code{post_cdf} (used by \code{\link{plot.blindssd_post}}), and the
#'   elements \code{rr_label},
#'   \code{rr0} (\code{crit}), \code{cutoff}, \code{level}, \code{data},
#'   \code{prior} and \code{integration} (the closed form, with error 0) as
#'   in the other models.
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
#' @seealso \code{\link{bppt_boundary}} for the smallest count with a signal,
#'   \code{\link{bppt_oc}} for the operating characteristics of continuous
#'   monitoring.
#'
#' @examples
#' # Ye et al. (2020), Table 2: 1 myocardial infarction among 256 subjects,
#' # background proportion 0.0022
#' bppt_post(y = 1, n = 256, prior = c(1, 1), crit = 0.0022, cutoff = 0.8)
#' # Table 3: 1 event in 12.59 patient-years, background rate 0.0045
#' bppt_post(y = 1, exposure = 12.59, prior = c(0.001, 0.001),
#'           crit = 0.0045, cutoff = 0.8)
#'
#' @export
bppt_post <- function(y, n = NULL, exposure = NULL, prior, crit,
                      cutoff = 0.95, level = 0.95) {
  check_given(missing(prior), "prior",
              "parameters of the prior of the pooled proportion or rate")
  check_given(missing(crit), "crit",
              "critical value of the pooled proportion or rate")
  if (is.null(n) == is.null(exposure)) {
    stop("Give exactly one of 'n' and 'exposure'.", call. = FALSE)
  }
  binomial <- !is.null(n)
  if (binomial) {
    check_num(n, "n", lower = 1, integer = TRUE)
    check_num(y, "y", lower = 0, upper = n, integer = TRUE)
    check_num(crit, "crit", lower = 0, upper = 1, lower_open = TRUE,
              upper_open = TRUE)
  } else {
    check_num(exposure, "exposure", lower = 0, lower_open = TRUE)
    check_num(y, "y", lower = 0, integer = TRUE)
    check_num(crit, "crit", lower = 0, lower_open = TRUE)
  }
  check_num(prior, "prior", len = 2L, lower = 0, lower_open = TRUE)
  check_num(cutoff, "cutoff", lower = 0, upper = 1, lower_open = TRUE,
            upper_open = TRUE)
  check_num(level, "level", lower = 0, upper = 1, lower_open = TRUE,
            upper_open = TRUE)
  y <- round(y[[1L]])
  a1 <- prior[[1L]] + y
  pr <- c((1 - level) / 2, 0.5, (1 + level) / 2)
  if (binomial) {
    n <- round(n[[1L]])
    b1 <- prior[[2L]] + n - y
    prob <- pbeta(crit, a1, b1, lower.tail = FALSE)
    q <- qbeta(pr, a1, b1)
    post_mean <- a1 / (a1 + b1)
    posterior <- c(shape1 = a1, shape2 = b1)
    label <- "theta"
    text <- "proportion theta of subjects with the event, pooled over the arms"
    data <- list(n_event = y, n = n)
  } else {
    exposure <- exposure[[1L]]
    b1 <- prior[[2L]] + exposure
    prob <- pgamma(crit, a1, b1, lower.tail = FALSE)
    q <- qgamma(pr, a1, b1)
    post_mean <- a1 / b1
    posterior <- c(shape = a1, rate = b1)
    label <- "lambda"
    text <- "event rate lambda, pooled over the arms"
    data <- list(n_event = y, exposure = exposure)
  }
  crit <- crit[[1L]]
  # posterior distribution function on a grid for plot()
  post_cdf <- if (binomial) {
    post_grid(function(x) pbeta(x, a1, b1), q[1L], q[3L], crit, c(0, 1))
  } else {
    post_grid(function(x) pgamma(x, a1, b1), q[1L], q[3L], crit)
  }
  out <- list(
    model = "BPPT",
    prob = prob,
    signal = prob > cutoff,
    rr = c(mean = post_mean, median = q[2L], lower = q[1L], upper = q[3L]),
    rate = NULL,
    probs = c(pooled = prob),
    estimates = stats::setNames(post_mean, label),
    incidence = NULL,
    rr_label = label,
    rr0 = crit,
    rr_name = label,
    rate_name = NULL,
    description = paste("Tested quantity:", text),
    cutoff = cutoff,
    level = level,
    t_star = NULL,
    data = data,
    prior = list(prior = prior),
    posterior = posterior,
    post_cdf = post_cdf,
    integration = list(method = "closed form (conjugate prior)", error = 0)
  )
  class(out) <- "blindssd_post"
  out
}
