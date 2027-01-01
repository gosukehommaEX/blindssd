#' Distribution function of the ratio of the study drug and control
#' parameters
#'
#' Computes \eqn{P(R \le r)}{P(R <= r)} for the ratio
#' \eqn{R = p_d / p_c}{R = p_d / p_c} of independent study drug and control
#' event probabilities with Beta distributions (binomial likelihood) or
#' event rates with Gamma distributions (Poisson likelihood). With the prior
#' distributions, this is the prior distribution function of the event rate
#' ratio of Gould (2016, Figure 1).
#'
#' @details
#' For Gamma distributions with shapes \eqn{a_d}{a_d}, \eqn{a_c}{a_c} and
#' rates \eqn{b_d}{b_d}, \eqn{b_c}{b_c},
#' \eqn{U = b_d p_d / (b_d p_d + b_c p_c)}{U = b_d * p_d / (b_d * p_d + b_c * p_c)}
#' has the Beta(\eqn{a_d}{a_d}, \eqn{a_c}{a_c}) distribution, so
#' \eqn{P(R \le r) = P(U \le b_d r / (b_d r + b_c))}{P(R <= r) = P(U <= b_d * r / (b_d * r + b_c))}
#' (Gould, 2016, Section 3.3). For Beta distributions, the probability is
#' an expectation over the more concentrated of the two parameters (the one
#' whose logarithm has the smaller variance): over the control parameter,
#' \deqn{P(R \le r) = E\{F_d(\min(r p_c, 1))\},}{P(R <= r) = E(F_d(min(r * p_c, 1))),}
#' or over the study drug parameter,
#' \deqn{P(R \le r) = E\{1 - F_c(p_d / r)\},}{P(R <= r) = E(1 - F_c(p_d / r)),}
#' where \eqn{F_d}{F_d} and \eqn{F_c}{F_c} are the distribution functions of
#' \eqn{p_d}{p_d} and \eqn{p_c}{p_c}. The inner distribution function then
#' varies smoothly. The expectation is an integral over the normal quantile
#' \eqn{z}{z} of the outer parameter, from -8 to the point at which the
#' inner probability reaches 0 or 1 (\eqn{r p_c = 1}{r * p_c = 1} or
#' \eqn{p_d = r}{p_d = r}), computed by \code{\link[stats]{integrate}} with
#' relative tolerance \code{1e-10}; the probability beyond that point is
#' added exactly, and the probability beyond \eqn{|z| = 8}{|z| = 8} (below
#' \code{2e-15}) is left out. When both shape parameters of a distribution
#' are far below 1, \code{integrate} may not reach the tolerance; its
#' result is then used if its error estimate is below \code{1e-6}, and an
#' error is raised otherwise. Gould (2016, Appendix 1) gives a series for
#' this probability instead.
#'
#' The prior of the study drug comes before that of the control, unlike in the
#' other functions of the package, which have \code{prior_c} first. Use the
#' names of the arguments when both are given.
#'
#' @param r Values of the ratio (non-negative).
#' @param prior_d Parameters of the distribution of the study drug
#'   parameter: \code{c(shape1, shape2)} of a Beta distribution or
#'   \code{c(shape, rate)} of a Gamma distribution.
#' @param prior_c Parameters of the distribution of the control parameter,
#'   of the same family.
#' @param likelihood \code{"binomial"} (Beta distributions of event
#'   probabilities) or \code{"poisson"} (Gamma distributions of event rates).
#' @param lower.tail Logical; if \code{FALSE}, \eqn{P(R > r)}{P(R > r)} is
#'   returned.
#'
#' @return Numeric vector of probabilities, one for each element of
#'   \code{r}.
#'
#' @references
#' Gould, A. L. (2016). Control charts for monitoring accumulating adverse
#' event count frequencies from single and multiple blinded trials.
#' \emph{Statistics in Medicine}, 35(30), 5561--5578.
#' \doi{10.1002/sim.7073}
#'
#' @seealso \code{\link{rr_prior}}, \code{\link{count_chart}}
#'
#' @examples
#' # Gould (2016), Event 1: control prior Beta(52, 348) and the study drug
#' # priors of approaches 1 and 2 of Section 4.1
#' r <- c(1, 2, 4)
#' rr_cdf(r, prior_d = c(52, 348), prior_c = c(52, 348))
#' rr_cdf(r, prior_d = c(13, 87), prior_c = c(52, 348))
#' # the prior of the event rate ratio of approach 3 for the Poisson model
#' rr_cdf(r, prior_d = c(3.03, 10.5), prior_c = c(59.2, 455.4),
#'        likelihood = "poisson")
#'
#' @export
rr_cdf <- function(r, prior_d, prior_c, likelihood = c("binomial", "poisson"),
                   lower.tail = TRUE) {
  likelihood <- match.arg(likelihood)
  check_num(r, "r", len = NULL, lower = 0)
  check_num(prior_d, "prior_d", len = 2L, lower = 0, lower_open = TRUE)
  check_num(prior_c, "prior_c", len = 2L, lower = 0, lower_open = TRUE)
  if (!is.logical(lower.tail) || length(lower.tail) != 1L ||
        is.na(lower.tail)) {
    stop("'lower.tail' must be TRUE or FALSE.", call. = FALSE)
  }
  ad <- prior_d[[1L]]
  bd <- prior_d[[2L]]
  ac <- prior_c[[1L]]
  bc <- prior_c[[2L]]
  if (likelihood == "poisson") {
    return(pbeta(bd * r / (bd * r + bc), ad, ac, lower.tail = lower.tail))
  }
  # variances of the logarithms of the two parameters
  vd <- trigamma(ad) - trigamma(ad + bd)
  vc <- trigamma(ac) - trigamma(ac + bc)
  # Beta quantiles at the normal quantiles z (upper tail for z > 0)
  q_of <- function(z, a, b) {
    out <- numeric(length(z))
    neg <- z <= 0
    out[neg] <- qbeta(pnorm(z[neg]), a, b)
    out[!neg] <- qbeta(pnorm(-z[!neg]), a, b, lower.tail = FALSE)
    out
  }
  vapply(r, function(rr) {
    if (rr == 0) {
      return(if (lower.tail) 0 else 1)
    }
    if (vc <= vd) {
      # over p_c: F_d(r p_c) is 1 above p_c = 1 / r
      zk <- if (rr > 1) min(qnorm(pbeta(1 / rr, ac, bc)), 8) else 8
      beyond <- if (rr > 1) pbeta(1 / rr, ac, bc, lower.tail = FALSE) else 0
      inner <- function(z) {
        pbeta(rr * q_of(z, ac, bc), ad, bd, lower.tail = lower.tail)
      }
      add <- if (lower.tail) beyond else 0
    } else {
      # over p_d: 1 - F_c(p_d / r) is 0 above p_d = r
      zk <- if (rr < 1) min(qnorm(pbeta(rr, ad, bd)), 8) else 8
      beyond <- if (rr < 1) pbeta(rr, ad, bd, lower.tail = FALSE) else 0
      inner <- function(z) {
        pbeta(q_of(z, ad, bd) / rr, ac, bc, lower.tail = !lower.tail)
      }
      add <- if (lower.tail) 0 else beyond
    }
    if (zk <= -8) {
      return(add)
    }
    res <- integrate(function(z) inner(z) * dnorm(z), -8, zk,
                     rel.tol = 1e-10, abs.tol = 1e-15, subdivisions = 1000L,
                     stop.on.error = FALSE)
    # integrate() can report that it did not reach the tolerance (for
    # example, roundoff error) when a shape parameter is far below 1; the
    # value is used if its error estimate is small
    if (res$message != "OK" && !(res$abs.error <= 1e-6)) {
      stop("The integral in rr_cdf() did not converge: ", res$message, ".",
           call. = FALSE)
    }
    res$value + add
  }, numeric(1))
}
