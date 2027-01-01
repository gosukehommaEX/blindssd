#' Meta-analytic predictive prior of an event probability
#'
#' Derives the meta-analytic predictive (MAP) prior of the event probability
#' per unit time in a new control arm from historical control arms with the
#' hierarchical Beta model of Brock et al. (2023), and returns it as a
#' mixture of Beta distributions for \code{\link{mapbern_post}}.
#'
#' @details
#' Historical arm \eqn{j}{j} of \eqn{J}{J} has \eqn{N_j}{N_j} subjects, and
#' \eqn{N = \sum_j N_j}{N = sum(N_j)}. With the event probability
#' \eqn{\pi_j}{pi_j} per unit time and a constant hazard, a subject with
#' follow-up time \eqn{t}{t} has the event with probability
#' \eqn{1 - (1 - \pi_j)^t}{1 - (1 - pi_j)^t}. The model is
#' \deqn{\pi_j \mid a, b \sim \mathrm{Beta}(a b N, (1 - a) b N), \quad a \sim \mathrm{Beta}(a_1, a_2), \quad b \sim \mathrm{Beta}(b_1, b_2),}{pi_j | a, b ~ Beta(a * b * N, (1 - a) * b * N), a ~ Beta(a1, a2), b ~ Beta(b1, b2),}
#' so \eqn{a}{a} is the mean event probability and \eqn{b}{b} discounts the
#' historical information. The MAP prior of the probability
#' \eqn{\pi^*}{pi*} in a new arm is
#' \deqn{p(\pi^*) = \int\int \mathrm{Beta}(\pi^*; a b N, (1 - a) b N) \, p(a, b \mid \mathrm{data}) \, da \, db.}{p(pi*) = integral of Beta(pi*; a * b * N, (1 - a) * b * N) * p(a, b | data) da db.}
#' The posterior of \eqn{(a, b)}{(a, b)} is integrated by Gauss-Legendre
#' quadrature on \eqn{(\mathrm{logit}(a), \mathrm{logit}(b))}{(logit(a), logit(b))}
#' after a coarse grid has located the region of the posterior mass; each
#' quadrature node gives one Beta component of the mixture, with the
#' quadrature weight times the posterior density as its weight. The
#' components with the smallest weights, which together have a weight of at
#' most \code{tol}, are dropped. Brock et al. (2023) sample the same model by
#' MCMC and approximate the predictive distribution by a mixture fitted to the
#' draws.
#'
#' The likelihood of an arm is the Beta-binomial probability when only the
#' numbers of events (\code{events}, \code{n}) are given, which assumes one
#' unit of follow-up time for every subject. With subject-level data
#' (\code{y}, \code{t}, \code{study}), the integral over \eqn{\pi_j}{pi_j}
#' has a closed form for an arm without events, and it is computed by
#' Gauss-Legendre quadrature on \eqn{\mathrm{logit}(\pi_j)}{logit(pi_j)} for
#' the other arms.
#'
#' The integration over \eqn{\mathrm{logit}(a)}{logit(a)} and
#' \eqn{\mathrm{logit}(b)}{logit(b)} ends at \eqn{-40}{-40} and
#' \eqn{40}{40}. The posterior mass beyond these limits is negligible with
#' the default priors (about \eqn{10^{-5}}{1e-5} or less), but not with much
#' smaller shape parameters in \code{a_prior} or \code{b_prior} and few arms
#' with events. It is included in the attribute \code{error}.
#'
#' @param events Numbers of subjects with the event in the historical arms
#'   (summary data with one unit of follow-up time per subject).
#' @param n Numbers of subjects in the historical arms (summary data).
#' @param y,t,study Subject-level data instead of \code{events} and
#'   \code{n}: event indicators, follow-up times (for subjects with the
#'   event too, not the time to the event), and arm identifiers.
#' @param a_prior Shape parameters of the Beta prior of \eqn{a}{a}; the
#'   default is that of Brock et al. (2023).
#' @param b_prior Shape parameters of the Beta prior of \eqn{b}{b}; the
#'   default is that of Brock et al. (2023).
#' @param tol Total weight of the components that may be dropped.
#' @param control List of settings of the numerical integration:
#'   \code{n_coarse} (default 41), \code{n_ab} (Gauss-Legendre nodes per
#'   coordinate, default 32), \code{n_pi} (nodes per panel for
#'   subject-level data, default 16), \code{eps} (default 1e-8),
#'   \code{max_iter} (default 12) and \code{check} (default \code{TRUE}).
#'
#' @return A data frame with columns \code{w}, \code{shape1} and
#'   \code{shape2}, one row per component of the mixture, ordered by
#'   decreasing weight. Its attributes are \code{n_total} (\eqn{N}{N}),
#'   \code{hyper} (posterior means of \eqn{a}{a} and \eqn{b}{b}),
#'   \code{moments} (mean and standard deviation of the MAP prior) and
#'   \code{error} (with \code{control$check = TRUE}, the largest absolute
#'   difference of the MAP prior distribution function at its 2.5, 50 and
#'   97.5 percent points between the default and a finer grid, plus the
#'   posterior mass beyond the limits of the integration; see Details).
#'
#' @references
#' Brock, K., Chen, C., Ho, S., Fuller, G., Woolfolk, J., McShea, C. and
#' Penard, N. (2023). A Bayesian method for safety signal detection in
#' ongoing blinded randomised controlled trials. \emph{Pharmaceutical
#' Statistics}, 22(2), 378--395. \doi{10.1002/pst.2278}
#'
#' @seealso \code{\link{mapbern_post}}
#'
#' @examples
#' prior <- map_beta(events = c(9, 11, 10), n = c(100, 100, 100))
#' attr(prior, "moments")
#' nrow(prior)
#'
#' @export
map_beta <- function(events = NULL, n = NULL, y = NULL, t = NULL,
                     study = NULL, a_prior = c(1 / 3, 1 / 3),
                     b_prior = c(5, 5), tol = 1e-10, control = list()) {
  ctrl <- merge_control(control, list(n_coarse = 41L, n_ab = 32L,
                                      n_pi = 16L, eps = 1e-8,
                                      max_iter = 12L, check = TRUE))
  check_num(a_prior, "a_prior", len = 2L, lower = 0, lower_open = TRUE)
  check_num(b_prior, "b_prior", len = 2L, lower = 0, lower_open = TRUE)
  check_num(tol, "tol", lower = 0, upper = 0.01)
  summary_data <- !is.null(events) || !is.null(n)
  if (summary_data) {
    if (!is.null(y) || !is.null(t) || !is.null(study)) {
      stop("Give either 'events' and 'n' or 'y', 't' and 'study'.",
           call. = FALSE)
    }
    check_num(n, "n", len = NULL, lower = 1, integer = TRUE)
    check_num(events, "events", len = length(n), lower = 0, integer = TRUE)
    if (any(events > n)) {
      stop("'events' must not exceed 'n'.", call. = FALSE)
    }
    n_j <- round(n)
    e_j <- round(events)
    arm_ll <- NULL
  } else {
    dat <- check_subject_data(y, t)
    if (is.null(study) || length(study) != length(dat$y)) {
      stop("'study' must have the length of 'y'.", call. = FALSE)
    }
    arms <- split(seq_along(dat$y), as.character(study))
    n_j <- vapply(arms, length, numeric(1))
    e_j <- vapply(arms, function(idx) sum(dat$y[idx] > 0.5), numeric(1))
    # without events, the likelihood of the arm is (1 - pi)^sum(t)
    arm_grids <- function(n_pi) {
      lapply(seq_along(arms), function(j) {
        idx <- arms[[j]]
        if (e_j[j] > 0) {
          map_arm_grid(dat$y[idx], dat$t[idx], n_pi, sum(n_j))
        } else {
          list(t0 = sum(dat$t[idx]))
        }
      })
    }
    arm_ll <- arm_grids(ctrl$n_pi)
  }
  n_total <- sum(n_j)

  # log marginal likelihood of all arms for vectors of shape parameters
  log_marg <- function(s1, s2) {
    out <- 0
    if (summary_data) {
      for (j in seq_along(n_j)) {
        out <- out + lbeta(s1 + events[j], s2 + (n_j[j] - events[j])) -
          lbeta(s1, s2)
      }
    } else {
      for (g in arm_ll) {
        if (is.null(g$lw)) {
          out <- out + lbeta(s1, s2 + g$t0) - lbeta(s1, s2)
          next
        }
        L <- outer(s1, g$l1) + outer(s2, g$l0) +
          rep(g$lw, each = length(s1))
        if (!is.null(g$tail)) {
          # integral of the likelihood times the Beta density above the grid
          r <- s2 + g$tail[["t0"]]
          L <- cbind(L, -r * g$tail[["z"]] - log(r))
        }
        m <- L[cbind(seq_along(s1), max.col(L, ties.method = "first"))]
        out <- out + m + log(rowSums(exp(L - m))) - lbeta(s1, s2)
      }
    }
    out
  }
  lp_logit <- function(x, p) {
    p[1L] * plogis(x, log.p = TRUE) + p[2L] * plogis(-x, log.p = TRUE)
  }
  logpost <- function(nodes) {
    a <- plogis(nodes[[1L]])
    b <- plogis(nodes[[2L]])
    na <- length(a)
    s1 <- as.vector(outer(a, b)) * n_total
    s2 <- as.vector(outer(plogis(-nodes[[1L]]), b)) * n_total
    L <- matrix(log_marg(s1, s2), na, length(b))
    L + outer(lp_logit(nodes[[1L]], a_prior), lp_logit(nodes[[2L]], b_prior),
              "+")
  }
  box <- refine_box(logpost, c(-15, -15), c(15, 15), ctrl$n_coarse,
                    ctrl$eps, ctrl$max_iter, lim_lo = c(-40, -40),
                    lim_hi = c(40, 40))
  # rates of the exponential decrease of the posterior density at the limits
  # -40 and 40 of logit(a) and logit(b)
  rate_lo <- c(a_prior[1L] + sum(e_j > 0),
               b_prior[1L] + sum(e_j > 0 & e_j < n_j))
  rate_hi <- c(a_prior[2L] + sum(e_j < n_j), b_prior[2L])

  build <- function(n_ab) {
    g <- gl_nodes(n_ab)
    ua <- (box$hi[1L] - box$lo[1L]) / 2 * g$x + (box$hi[1L] + box$lo[1L]) / 2
    ub <- (box$hi[2L] - box$lo[2L]) / 2 * g$x + (box$hi[2L] + box$lo[2L]) / 2
    wa <- g$w * (box$hi[1L] - box$lo[1L]) / 2
    wb <- g$w * (box$hi[2L] - box$lo[2L]) / 2
    L <- logpost(list(ua, ub)) + outer(log(wa), log(wb), "+")
    L[is.na(L)] <- -Inf
    w <- exp(L - max(L))
    log_total <- max(L) + log(sum(w))
    w <- as.vector(w / sum(w))
    # posterior mass outside the box where the box ends at the limits
    mass <- function(l, rate) sum(exp(l - log_total)) / rate
    at_lo <- function(i) box$lo[i] <= -40
    at_hi <- function(i) box$hi[i] >= 40
    outside <-
      (if (at_lo(1L)) mass(logpost(list(-40, ub)) + log(wb), rate_lo[1L]) else 0) +
      (if (at_hi(1L)) mass(logpost(list(40, ub)) + log(wb), rate_hi[1L]) else 0) +
      (if (at_lo(2L)) mass(logpost(list(ua, -40)) + log(wa), rate_lo[2L]) else 0) +
      (if (at_hi(2L)) mass(logpost(list(ua, 40)) + log(wa), rate_hi[2L]) else 0)
    a <- rep(plogis(ua), times = n_ab)
    a1 <- rep(plogis(-ua), times = n_ab)
    b <- rep(plogis(ub), each = n_ab)
    o <- order(w, decreasing = TRUE)
    keep <- o[seq_len(which(cumsum(w[o]) >= 1 - tol)[1L])]
    mix <- data.frame(w = w[keep] / sum(w[keep]),
                      shape1 = a[keep] * b[keep] * n_total,
                      shape2 = a1[keep] * b[keep] * n_total)
    attr(mix, "hyper") <- c(a = sum(w * a), b = sum(w * b))
    attr(mix, "outside") <- outside
    mix
  }
  mix <- build(ctrl$n_ab)
  err <- NA_real_
  if (isTRUE(ctrl$check)) {
    coarse <- mix
    if (!summary_data) {
      arm_ll <- arm_grids(as.integer(round(1.5 * ctrl$n_pi)))
    }
    mix <- build(as.integer(round(1.5 * ctrl$n_ab)))
    pts <- qmixbeta(c(0.025, 0.5, 0.975), mix)
    err <- max(abs(pmixbeta(pts, coarse) - pmixbeta(pts, mix))) +
      attr(mix, "outside")
  }
  attr(mix, "outside") <- NULL
  m1 <- sum(mix$w * mix$shape1 / (mix$shape1 + mix$shape2))
  m2 <- sum(mix$w * mix$shape1 * (mix$shape1 + 1) /
              ((mix$shape1 + mix$shape2) * (mix$shape1 + mix$shape2 + 1)))
  rownames(mix) <- NULL
  attr(mix, "n_total") <- n_total
  attr(mix, "moments") <- c(mean = m1, sd = sqrt(max(m2 - m1^2, 0)))
  attr(mix, "error") <- err
  mix
}
