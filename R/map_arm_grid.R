#' Quadrature grid for the likelihood of one historical arm
#'
#' Evaluates the log-likelihood of the subject-level data of one arm as a
#' function of \eqn{z = \mathrm{logit}(\pi)}{z = logit(pi)} and returns the
#' nodes and log weights of a composite Gauss-Legendre rule over the region
#' where the likelihood is not negligible (within 60 log units of its
#' maximum on \eqn{z \in [-30, 30]}{z in [-30, 30]}).
#'
#' The integrand is this likelihood times the density of a Beta distribution
#' whose shape parameters sum to at most \code{size}. With a large
#' \code{size}, this density can be much narrower than the likelihood. The
#' standard deviation of the integrand in \eqn{z}{z} is at least about
#' \eqn{\{M \pi (1 - \pi)\}^{-1/2}}{(M * pi * (1 - pi))^(-1/2)}, where
#' \eqn{M}{M} is \code{size} plus the total follow-up time, and the panels are
#' at most ten times as long.
#'
#' @param y Event indicators.
#' @param t Follow-up times.
#' @param n_pi Gauss-Legendre nodes per panel.
#' @param size Largest sum of the shape parameters of the Beta distributions.
#'
#' @return A list with \code{l1} (\eqn{\log \pi}{log(pi)}), \code{l0}
#'   (\eqn{\log(1 - \pi)}{log(1 - pi)}) and \code{lw} (log quadrature weight
#'   plus log-likelihood) at the nodes.
#' @keywords internal
#' @noRd
map_arm_grid <- function(y, t, n_pi, size) {
  pat <- group_patterns(y, t)
  ll <- function(z) {
    tl <- outer(plogis(-z, log.p = TRUE), pat$t)
    ev <- log(-expm1(tl))
    Y <- matrix(pat$y > 0.5, length(z), length(pat$y), byrow = TRUE)
    drop(ifelse(Y, ev, tl) %*% pat$w)
  }
  zg <- seq(-30, 30, by = 0.05)
  lg <- ll(zg)
  keep <- which(lg > max(lg) - 60)
  lo <- zg[max(min(keep) - 1L, 1L)]
  hi <- zg[min(max(keep) + 1L, length(zg))]
  # number of panels below z: at least 4 panels in total, which follow the
  # exponential decrease of the likelihood to the left, and panels of at most
  # ten standard deviations of the integrand
  zp <- seq(lo, hi, length.out = 2001L)
  rate <- sqrt((size + sum(pat$w * pat$t)) * plogis(zp) * plogis(-zp)) / 10 +
    4 / (hi - lo)
  cum <- c(0, cumsum((rate[-1L] + rate[-2001L]) / 2 * diff(zp)))
  edges <- approx(cum, zp, seq(0, cum[2001L],
                               length.out = ceiling(cum[2001L]) + 1L))$y
  # the likelihood does not vanish as pi -> 1 when all (or almost all)
  # subjects have the event: panels of increasing length up to the point z1
  # above which the factors 1 - (1 - pi)^t of the events are 1, and the
  # integral above z1 in closed form (tail)
  tail <- NULL
  t0 <- sum(pat$w[pat$y < 0.5] * pat$t[pat$y < 0.5])
  if (max(keep) == length(zg)) {
    z1 <- max(30, 40 / min(pat$t[pat$y > 0.5]))
    n_add <- ceiling(log2(z1 / 30))
    edges <- c(edges, 30 * (z1 / 30)^(seq_len(n_add) / max(n_add, 1L)))
    tail <- c(z = z1, t0 = t0)
  }
  n_panel <- length(edges) - 1L
  g <- gl_nodes(n_pi)
  half <- diff(edges) / 2
  mid <- (edges[-1L] + edges[-(n_panel + 1L)]) / 2
  z <- as.vector(outer(g$x, half) + rep(mid, each = n_pi))
  w <- rep(g$w, n_panel) * rep(half, each = n_pi)
  list(l1 = plogis(z, log.p = TRUE), l0 = plogis(-z, log.p = TRUE),
       lw = log(w) + ll(z), tail = tail)
}
