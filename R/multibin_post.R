#' Posterior of the rate ratio from blinded event counts of several studies
#'
#' Computes the posterior distribution of a rate ratio common to several
#' blinded studies from the total numbers of subjects with the event in each
#' study, with the Bayesian model of Goren et al. (2020). Completed studies
#' that have been unblinded can be included with their event counts by
#' group, and the blinded studies can be given less weight, as in the
#' meta-analysis of blinded and unblinded studies of Lin et al. (2020).
#'
#' @details
#' Study \eqn{s}{s} has \eqn{N_s}{N_s} enrolled subjects, \eqn{Y_s}{Y_s}
#' subjects with the event, and the probability
#' \eqn{r_s = k_s / (k_s + 1)}{r_s = k_s / (k_s + 1)} of study drug. The
#' model is
#' \deqn{Y_s \sim \mathrm{Binomial}(N_s, \theta_s (1 - r_s + r_s \delta)), \quad \theta_s \sim \mathrm{Beta}(a_s, b_s), \quad \log \delta \sim N(m, v^2),}{Y_s ~ Binomial(N_s, theta_s * (1 - r_s + r_s * delta)), theta_s ~ Beta(a_s, b_s), log(delta) ~ N(m, v^2),}
#' restricted to \eqn{\theta_s \le 1 / \delta}{theta_s <= 1 / delta}, so
#' that the study drug probability \eqn{\delta \theta_s}{delta * theta_s} is
#' at most 1. The control probabilities \eqn{\theta_s}{theta_s} may differ
#' between studies, and \eqn{\delta}{delta} is common. Given
#' \eqn{\delta}{delta}, each \eqn{\theta_s}{theta_s} is integrated out by
#' composite Gauss-Legendre quadrature on
#' \eqn{\mathrm{logit}(\theta_s)}{logit(theta_s)} over the region where the
#' integrand is not negligible, so the posterior of \eqn{\delta}{delta} is
#' one-dimensional. A coarse grid locates the posterior mass in
#' \eqn{z = (\log \delta - m) / v}{z = (log(delta) - m) / v}, and the
#' posterior is integrated at Chebyshev points of \eqn{z}{z} or of the prior
#' distribution function \eqn{\Phi(z)}{pnorm(z)}, whichever represents the
#' density more accurately (\code{integration$coordinate}); \eqn{z}{z} is
#' used when the data conflict with an informative prior of
#' \eqn{\log \delta}{log(delta)}. Goren et al. (2020) sample the same
#' posterior by Hamiltonian Monte Carlo.
#'
#' The restriction \eqn{\theta_s \le 1 / \delta}{theta_s <= 1 / delta} applies
#' only for \eqn{\delta > 1}{delta > 1}. When all or most subjects of a group
#' had the event, the posterior density therefore has a kink at
#' \eqn{\delta = 1}{delta = 1}, and it is represented by one Chebyshev series
#' on each side of this point. The difference of \code{prob} between two
#' numbers of Chebyshev points is reported as the integration error estimate.
#' The estimate refers to \code{prob}; the quantiles and the posterior mean of
#' \eqn{\log \delta}{log(delta)} can be less accurate, mainly when all
#' subjects of a group had the event. It does not include the posterior mass
#' outside the region of the integration, which is of the order of
#' \code{control$eps}.
#'
#' A signal is declared when
#' \eqn{P(\delta > rr_0 \mid \mathrm{data}) > }{P(delta > rr0 | data) > }
#' \code{cutoff}. With a single study, the likelihood is that of
#' \code{\link{binbeta_post}} with \eqn{\theta_d = \delta \theta_c}{theta_d = delta * theta_c}.
#'
#' The posterior mean of \eqn{\delta}{delta} is not reported, because with
#' the vague prior recommended by Goren et al. (2020) (\eqn{v = 5}{v = 5}) it
#' depends on the far right tail of the prior; the posterior median and the
#' credible interval are reported instead, and \code{estimates} holds the
#' posterior mean of \eqn{\log \delta}{log(delta)}. Lin et al. (2020) report
#' posterior means of \eqn{\delta}{delta}, which are larger than the median
#' when the posterior distribution is skewed to the right.
#'
#' @section Blinded and unblinded studies:
#' A completed study \eqn{u}{u} that has been unblinded has the numbers of
#' subjects with the event \eqn{Y_{cu}}{Y_cu} among \eqn{N_{cu}}{N_cu} subjects
#' with control and \eqn{Y_{du}}{Y_du} among \eqn{N_{du}}{N_du} subjects with
#' study drug. In the model of Lin et al. (2020),
#' \deqn{Y_{cu} \sim \mathrm{Binomial}(N_{cu}, \theta_u), \quad Y_{du} \sim \mathrm{Binomial}(N_{du}, \theta_u \delta), \quad \theta_u \sim \mathrm{Beta}(a_u, b_u),}{Y_cu ~ Binomial(N_cu, theta_u), Y_du ~ Binomial(N_du, theta_u * delta), theta_u ~ Beta(a_u, b_u),}
#' restricted to \eqn{\theta_u \le 1 / \delta}{theta_u <= 1 / delta}, and
#' \eqn{\delta}{delta} is common to the blinded and the unblinded studies.
#' The posterior is
#' \deqn{p(\delta \mid \mathrm{data}) \propto p(\delta) \Big\{\prod_s L_s(\delta)\Big\}^{\omega} \prod_u L_u(\delta),}{p(delta | data) = const * p(delta) * (product of L_s(delta))^omega * product of L_u(delta),}
#' where \eqn{L_s}{L_s} and \eqn{L_u}{L_u} are the likelihoods of
#' \eqn{\delta}{delta} of the blinded and the unblinded studies after
#' integration over their control probabilities, and
#' \eqn{\omega}{omega} is \code{weight}: 1 uses the blinded studies fully and
#' 0 leaves them out. Without unblinded studies and with \code{weight = 1},
#' this is the model of Goren et al. (2020).
#'
#' Lin et al. (2020) define the weight in two ways: in the formula, it is the
#' power of the product of the likelihood and the prior density of the control
#' probabilities, and in the text, the power of the likelihood alone (the
#' usual power prior). Neither definition reproduces the published results.
#' The power of the integrated likelihood is used here because it reproduces
#' them and because it tends to the result without the blinded studies when
#' the weight tends to 0. The power of the likelihood together with the prior
#' \eqn{\mathrm{Beta}(\omega a_s, \omega b_s)}{Beta(omega * a_s, omega * b_s)}
#' reproduces the published results as well; see \code{vignette("binbeta")}.
#'
#' The default prior Beta(1, 1) of the control probabilities of the unblinded
#' studies is that of Lin et al. (2020). It acts like one additional control
#' subject with the event and one without in each study, so for rare events
#' it moves \eqn{\delta}{delta} to smaller values. With few events in the
#' control groups, compare the result with that of another prior, for
#' example \code{prior_c_unblinded = c(0.5, 0.5)}.
#'
#' With the default \code{weight = 1}, the blinded and the unblinded studies
#' count equally. Lin et al. (2020) advise against treating them with equal
#' credibility, because the informative priors of the blinded studies can be
#' misspecified, but they give no rule for the choice of the weight.
#'
#' Only studies that have been unblinded according to their protocols belong
#' in \code{unblinded}. Fix the weight before looking at the data, and show
#' the results for several weights, including 0 and 1.
#'
#' @param y Numbers of subjects with the event, one per blinded study.
#' @param n Numbers of enrolled subjects, one per blinded study. \code{y},
#'   \code{n} and \code{prior_c} can be omitted when \code{unblinded} is
#'   given.
#' @param k Randomization ratios of study drug to control of the blinded
#'   studies, one per study or one for all.
#' @param prior_c Shape parameters of the Beta prior of the control
#'   probabilities of the blinded studies: \code{c(a, b)} for all studies, or
#'   a matrix with one row \code{c(a_s, b_s)} per study.
#' @param lrr_prior Mean and standard deviation \code{c(m, v)} of the normal
#'   prior of \eqn{\log \delta}{log(delta)}; the default is that of Goren et
#'   al. (2020).
#' @param rr0 Critical value of the rate ratio.
#' @param cutoff Posterior probability threshold for a signal.
#' @param level Probability of the equal-tailed credible interval.
#' @param details Logical; if \code{FALSE}, the quantiles (which are then
#'   \code{NA}) and the distribution function \code{post_cdf} are not
#'   computed.
#' @param control List of settings of the numerical integration:
#'   \code{n_coarse} (default 41), \code{n_v} (Chebyshev points, default 49),
#'   \code{n_theta} (Gauss-Legendre nodes per panel of the integral over each
#'   control probability, default 12), \code{check} (default \code{TRUE}),
#'   \code{eps} (posterior mass that may be left outside the region of the
#'   integration, default 1e-8) and \code{max_iter} (default 12).
#' @param unblinded Data frame with one row per unblinded study and the
#'   columns \code{y_c} and \code{n_c} (numbers of subjects with the event and
#'   of subjects in the control group), \code{y_d} and \code{n_d} (the same
#'   for study drug), or \code{NULL} for none. Other columns are not used.
#' @param prior_c_unblinded Shape parameters of the Beta prior of the control
#'   probabilities of the unblinded studies, in the form of \code{prior_c}.
#' @param weight Weight of the blinded studies, a number between 0 and 1.
#'
#' @return An object of class \code{blindssd_post} with model
#'   \code{"MULTIBIN"}, \code{prob}, \code{signal}, \code{rr} (posterior
#'   median and credible interval of \eqn{\delta}{delta}; the mean is
#'   \code{NA}), \code{estimates} (posterior mean of
#'   \eqn{\log \delta}{log(delta)}), \code{post_cdf} (the posterior
#'   distribution function of \eqn{\delta}{delta} on a grid, used by
#'   \code{\link{plot.blindssd_post}}; \code{NULL} with \code{details = FALSE}),
#'   labels and settings, \code{data} (with \code{unblinded} and
#'   \code{weight}), \code{prior} and \code{integration}.
#'
#' @references
#' Goren, E., Lin, L.-A., Blaustein, R. O. and Ball, G. (2020). Bayesian
#' meta-analysis of safety outcomes using blinded clinical trial data.
#' \emph{Therapeutic Innovation & Regulatory Science}, 54, 1557--1565.
#' \doi{10.1007/s43441-020-00183-7}
#'
#' Lin, L.-A., Yuan, S. S., Li, L. and Ball, G. (2020). Meta-analysis of
#' blinded and unblinded studies for ongoing aggregate safety monitoring and
#' evaluation. \emph{Contemporary Clinical Trials}, 95, 106068.
#' \doi{10.1016/j.cct.2020.106068}
#'
#' @examples
#' # four studies with randomization 1:1 and a control prior with mean 0.02
#' multibin_post(y = c(6, 10, 25, 47), n = c(200, 400, 800, 1600), k = 1,
#'               prior_c = c(2, 98))
#'
#' # three unblinded and four blinded studies of Lin et al. (2020), with the
#' # weight 0.5 of the blinded studies; the article states the control prior
#' # Beta(8, 492), but its figures agree with Beta(7, 493), see
#' # vignette("binbeta")
#' unblinded <- data.frame(y_c = c(0, 1, 4), n_c = c(118, 102, 80),
#'                         y_d = c(8, 3, 16), n_d = c(236, 203, 164))
#' multibin_post(y = c(5, 6, 2, 7), n = c(307, 582, 68, 307),
#'               k = c(1, 1, 1, 2), prior_c = c(7, 493),
#'               unblinded = unblinded, weight = 0.5)
#'
#' @export
multibin_post <- function(y, n, k = 1, prior_c, lrr_prior = c(0, 5),
                          rr0 = 1, cutoff = 0.95, level = 0.95,
                          details = TRUE, control = list(),
                          unblinded = NULL, prior_c_unblinded = c(1, 1),
                          weight = 1) {
  check_num(weight, "weight", lower = 0, upper = 1)
  n_u <- 0L
  if (!is.null(unblinded)) {
    unblinded <- check_unblinded(unblinded)
    n_u <- nrow(unblinded)
    prior_c_unblinded <- beta_prior_rows(prior_c_unblinded,
                                         "prior_c_unblinded", n_u)
  } else if (!missing(prior_c_unblinded)) {
    stop("'prior_c_unblinded' is used only with 'unblinded'.", call. = FALSE)
  }
  if (n_u > 0L && missing(y) && missing(n)) {
    # unblinded studies only
    if (!missing(k) || !missing(prior_c) || !missing(weight)) {
      stop("'k', 'prior_c' and 'weight' refer to blinded studies, but 'y' ",
           "and 'n' are not given.", call. = FALSE)
    }
    n_s <- 0L
    y <- n <- k <- prior_c <- NULL
  } else {
    check_given(missing(y), "y", "numbers of subjects with the event")
    check_given(missing(n), "n", "numbers of enrolled subjects")
    check_given(missing(prior_c), "prior_c",
                "shape parameters of the Beta prior of the control probability")
    check_num(n, "n", len = NULL, lower = 1, integer = TRUE)
    n_s <- length(n)
    check_num(y, "y", len = n_s, lower = 0, integer = TRUE)
    if (any(y > n)) {
      stop("'y' must not exceed 'n'.", call. = FALSE)
    }
    if (length(k) == 1L) {
      k <- rep(k, n_s)
    }
    check_num(k, "k", len = n_s, lower = 0, lower_open = TRUE)
    prior_c <- beta_prior_rows(prior_c, "prior_c", n_s)
    if (weight <= 0 && n_u == 0L) {
      stop("'weight' must be positive without unblinded studies.",
           call. = FALSE)
    }
    y <- round(y)
    n <- round(n)
  }
  check_num(lrr_prior, "lrr_prior", len = 2L)
  if (lrr_prior[2L] <= 0) {
    stop("The standard deviation in 'lrr_prior' must be positive.",
         call. = FALSE)
  }
  check_common(rr0, cutoff, level, details)
  ctrl <- merge_control(control, list(n_coarse = 41L, n_v = 49L,
                                      n_theta = 12L, check = TRUE,
                                      eps = 1e-8, max_iter = 12L))
  r <- k / (k + 1)
  m <- lrr_prior[[1L]]
  sd <- lrr_prior[[2L]]
  w_v <- function(v) qnorm(pmax(v, .Machine$double.xmin), m, sd)

  # the blinded studies are left out when their weight is 0
  use_s <- if (weight > 0) seq_len(n_s) else integer(0)
  loglik_w <- function(w) {
    out <- 0
    for (j in use_s) {
      cc <- 1 - r[j] + r[j] * exp(w)
      out <- out + (if (y[j] > 0) y[j] * log(cc) else 0) +
        multibin_inner(w, y[j], n[j], r[j], prior_c[j, 1L], prior_c[j, 2L],
                       ctrl$n_theta)
    }
    out <- weight * out
    # an unblinded study is a study with study drug only (r = 1) whose prior
    # is updated by the control group
    for (j in seq_len(n_u)) {
      u <- unblinded[j, ]
      out <- out + u$y_d * w +
        multibin_inner(w, u$y_d, u$n_d, 1, prior_c_unblinded[j, 1L] + u$y_c,
                       prior_c_unblinded[j, 2L] + u$n_c - u$y_c,
                       ctrl$n_theta)
    }
    out
  }
  # posterior density of the standardized log rate ratio z = (w - m) / v
  logpost_z <- function(nodes) {
    loglik_w(m + sd * nodes[[1L]]) + dnorm(nodes[[1L]], log = TRUE)
  }
  zb <- refine_box(logpost_z, -8, 8, ctrl$n_coarse, ctrl$eps, ctrl$max_iter,
                   -Inf, Inf)
  # coordinate of the integration: the prior distribution function
  # v = pnorm(z) or z, whichever gives the faster decay of the Chebyshev
  # coefficients of the density (v is used only where it is not 0 or 1 in
  # double precision)
  tail_share <- function(l) {
    l[is.na(l)] <- -Inf
    if (!any(is.finite(l))) {
      return(Inf)
    }
    a <- abs(cheb_coef_matrix(length(l)) %*% exp(l - max(l)))
    k0 <- floor(0.75 * length(l))
    sum(a[(k0 + 1L):length(l)]) / max(sum(a), .Machine$double.xmin)
  }
  vb <- pnorm(c(zb$lo, zb$hi))
  xc <- cheb_nodes(ctrl$n_v)
  use_v <- zb$hi <= 8 && zb$lo >= -37 &&
    tail_share(loglik_w(w_v((vb[2L] + vb[1L]) / 2 +
                              (vb[2L] - vb[1L]) / 2 * xc))) <
    tail_share(logpost_z(list((zb$hi + zb$lo) / 2 +
                                (zb$hi - zb$lo) / 2 * xc)))
  # x0 and x1 are the points of delta = rr0 and delta = 1; the density has a
  # kink at delta = 1, where the upper limit min(1, 1 / delta) of the control
  # probabilities changes
  if (use_v) {
    box <- list(lo = vb[1L], hi = vb[2L])
    w_of <- w_v
    logpost <- function(nodes) loglik_w(w_v(nodes[[1L]]))
    x0 <- pnorm(log(rr0), m, sd)
    x1 <- pnorm(0, m, sd)
  } else {
    box <- list(lo = zb$lo, hi = zb$hi)
    w_of <- function(z) m + sd * z
    logpost <- logpost_z
    x0 <- (log(rr0) - m) / sd
    x1 <- -m / sd
  }
  probs <- c((1 - level) / 2, 0.5, (1 + level) / 2)

  fine <- function(n_v, quantiles) {
    g <- post1d(logpost, box, n_v, split = x1)
    q <- rep(NA_real_, 3L)
    post_cdf <- NULL
    if (quantiles) {
      q <- exp(w_of(inv_cdf(g$cdf, probs, box$lo, box$hi)))
      # P(delta <= x) for plot(), on the coordinate of the integration (as
      # x0 for rr0)
      x_of <- if (use_v) {
        function(x) pnorm(log(x), m, sd)
      } else {
        function(x) (log(x) - m) / sd
      }
      post_cdf <- post_grid(function(x) g$cdf(x_of(x)), q[1L], q[3L], rr0)
    }
    # the mean of log(delta) by adaptive quadrature of the Chebyshev series
    # of the density
    lrr <- sum(vapply(seq_along(g$edges)[-1L], function(j) {
      integrate(function(vv) w_of(vv) * g$dens(vv), g$edges[j - 1L],
                g$edges[j], rel.tol = 1e-8, subdivisions = 1000L)$value
    }, numeric(1)))
    list(prob = 1 - g$cdf(x0), q = q, lrr = lrr, post_cdf = post_cdf)
  }
  if (isTRUE(ctrl$check)) {
    res1 <- fine(ctrl$n_v, quantiles = FALSE)
    n_v <- as.integer(round(1.5 * (ctrl$n_v - 1L))) + 1L
    res <- fine(n_v, quantiles = details)
    err <- abs(res$prob - res1$prob)
  } else {
    n_v <- ctrl$n_v
    res <- fine(n_v, quantiles = details)
    err <- NA_real_
  }

  description <- "Tested quantity: rate ratio delta common to the studies"
  if (n_u > 0L || weight < 1) {
    description <- paste0(description, "\nStudies: ", n_u, " unblinded, ",
                          n_s, " blinded",
                          if (n_s > 0L) paste(" with weight", weight))
  }
  out <- list(
    model = "MULTIBIN",
    prob = res$prob,
    signal = res$prob > cutoff,
    rr = c(mean = NA_real_, median = res$q[2L], lower = res$q[1L],
           upper = res$q[3L]),
    estimates = c(log_delta = res$lrr),
    incidence = NULL,
    post_cdf = res$post_cdf,
    rr_label = "delta",
    rr0 = rr0,
    description = description,
    cutoff = cutoff,
    level = level,
    t_star = NULL,
    data = list(n = n, n_event = y, k = k, unblinded = unblinded,
                weight = if (n_s > 0L) weight),
    prior = list(prior_c = prior_c, lrr_prior = lrr_prior,
                 prior_c_unblinded = if (n_u > 0L) prior_c_unblinded),
    integration = list(method = "Chebyshev and Gauss-Legendre quadrature",
                       coordinate = if (use_v) "pnorm(z)" else "z",
                       nodes = c(v = n_v, theta = ctrl$n_theta),
                       box = c(lower = box$lo, upper = box$hi), error = err)
  )
  class(out) <- "blindssd_post"
  out
}
