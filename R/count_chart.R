#' Control chart of the blinded total event count
#'
#' Computes quantiles of the marginal (prior predictive) distribution of
#' the blinded total event count for numbers of subjects or exposures: the
#' control charts of Gould (2016), whose upper quantile is the boundary
#' above which an observed count would suggest more events than expected.
#'
#' @details
#' For the binomial likelihood, \code{n} subjects are divided into
#' \eqn{N_d = \mathrm{round}(k n / (k + 1))}{N_d = round(k * n / (k + 1))}
#' on study drug (a fraction of 0.5 is rounded to the even number, as by
#' \code{\link{round}}) and \eqn{N_c = n - N_d}{N_c = n - N_d} on control, and
#' the total count is the sum of independent beta-binomial counts
#' \eqn{X \sim \mathrm{BetaBinomial}(N_d, a_d, b_d)}{X ~ BetaBinomial(N_d, a_d, b_d)} and
#' \eqn{Y \sim \mathrm{BetaBinomial}(N_c, a_c, b_c)}{Y ~ BetaBinomial(N_c, a_c, b_c)}
#' (Gould, 2016, expression 1). For the Poisson likelihood, \code{n} is the
#' total exposure, divided into \eqn{E_d = k n / (k + 1)}{E_d = k * n / (k + 1)}
#' and \eqn{E_c = n / (k + 1)}{E_c = n / (k + 1)}, and the counts are
#' negative binomial with sizes \eqn{a_d}{a_d}, \eqn{a_c}{a_c} and
#' probabilities \eqn{b_d / (b_d + E_d)}{b_d / (b_d + E_d)},
#' \eqn{b_c / (b_c + E_c)}{b_c / (b_c + E_c)} (expression 3). The two
#' distributions are convolved exactly, after removing the tails of each
#' whose probabilities are below \code{1e-20} times the largest one. The
#' quantile for probability \eqn{q}{q} is the smallest count \eqn{s}{s} with
#' \eqn{P(S \le s) \ge q}{P(S <= s) >= q}, compared with a tolerance of
#' \code{1e-12} for the rounding error of the sum; the code of Gould (2016,
#' Appendix 2) takes the count whose distribution function is closest to
#' \eqn{q}{q} instead.
#'
#' The study drug prior is the control prior by default (approach 1 of Gould,
#' 2016); \code{\link{rr_prior}} gives the priors of approaches 2 and 3.
#' Counts above the upper quantile can be turned into a critical count
#' \code{y_crit} (the quantile plus 1) for \code{\link{count_oc}} and
#' \code{\link{bppt_oc}}.
#'
#' @param n Numbers of subjects (binomial likelihood) or total exposures
#'   (Poisson likelihood).
#' @param k Randomization ratio of study drug to control (\code{k:1}).
#' @param prior_c Parameters of the prior of the control parameter:
#'   \code{c(shape1, shape2)} of a Beta distribution (binomial likelihood) or
#'   \code{c(shape, rate)} of a Gamma distribution (Poisson likelihood).
#' @param prior_d Parameters of the prior of the study drug parameter, of the
#'   same family.
#' @param probs Probabilities of the quantiles.
#' @param likelihood \code{"binomial"} or \code{"poisson"}.
#'
#' @return A data frame of class \code{blindssd_chart} (with \code{print} and
#'   \code{plot} methods) with one row for each element of \code{n} and the
#'   columns \code{n}, \code{mean} (the expected total count) and the
#'   quantiles (\code{q0.5} and \code{q0.95} for the default \code{probs}).
#'   Divided by \code{n}, they give the critical overall event rates of the
#'   charts of Gould (2016).
#'
#' @references
#' Gould, A. L. (2016). Control charts for monitoring accumulating adverse
#' event count frequencies from single and multiple blinded trials.
#' \emph{Statistics in Medicine}, 35(30), 5561--5578.
#' \doi{10.1002/sim.7073}
#'
#' @seealso \code{\link{rr_prior}}, \code{\link{count_oc}}
#'
#' @examples
#' # Gould (2016), Event 1: control prior Beta(52, 348) for both arms
#' count_chart(n = c(200, 1000, 2000), prior_c = c(52, 348))
#' # approach 2: the same mean and twice the interquartile range
#' count_chart(n = c(200, 1000, 2000), prior_c = c(52, 348),
#'             prior_d = c(13, 87))
#'
#' @export
count_chart <- function(n, k = 1, prior_c, prior_d = prior_c,
                        probs = c(0.5, 0.95),
                        likelihood = c("binomial", "poisson")) {
  likelihood <- match.arg(likelihood)
  binomial <- likelihood == "binomial"
  check_num(n, "n", len = NULL, lower = 0, lower_open = TRUE,
            integer = binomial)
  check_num(k, "k", lower = 0, lower_open = TRUE)
  check_num(prior_c, "prior_c", len = 2L, lower = 0, lower_open = TRUE)
  check_num(prior_d, "prior_d", len = 2L, lower = 0, lower_open = TRUE)
  check_num(probs, "probs", len = NULL, lower = 0, upper = 1,
            lower_open = TRUE, upper_open = TRUE)
  ac <- prior_c[[1L]]
  bc <- prior_c[[2L]]
  ad <- prior_d[[1L]]
  bd <- prior_d[[2L]]
  # negative binomial probabilities up to a count with a negligible tail
  nb_pmf <- function(size, prob) {
    top <- qnbinom(1e-18, size, prob, lower.tail = FALSE)
    if (!is.finite(top)) {
      m <- size * (1 - prob) / prob
      top <- ceiling(m + 50 * sqrt(m / prob) + 50)
    }
    dnbinom(0:(top + 10), size, prob)
  }
  rows <- lapply(as.numeric(n), function(nn) {
    if (binomial) {
      nn <- round(nn)
      nd <- round(k * nn / (k + 1))
      nc <- nn - nd
      px <- dbetabinom(0:nd, nd, ad, bd)
      py <- dbetabinom(0:nc, nc, ac, bc)
      mean_s <- nd * ad / (ad + bd) + nc * ac / (ac + bc)
    } else {
      ed <- nn * k / (k + 1)
      ec <- nn / (k + 1)
      px <- nb_pmf(ad, bd / (bd + ed))
      py <- nb_pmf(ac, bc / (bc + ec))
      mean_s <- ed * ad / bd + ec * ac / bc
    }
    tx <- trim_pmf(px)
    ty <- trim_pmf(py)
    cdf <- cumsum(conv_pmf(tx$p, ty$p))
    q <- vapply(probs, function(p) {
      # the tolerance keeps a count whose distribution function equals p
      # except for the rounding error of the sum
      j <- which(cdf >= p - 1e-12)[1L]
      if (is.na(j)) {
        j <- length(cdf)
      }
      tx$offset + ty$offset + j - 1
    }, numeric(1))
    c(nn, mean_s, q)
  })
  out <- as.data.frame(do.call(rbind, rows))
  names(out) <- c("n", "mean", paste0("q", probs))
  attr(out, "likelihood") <- likelihood
  class(out) <- c("blindssd_chart", "data.frame")
  out
}
