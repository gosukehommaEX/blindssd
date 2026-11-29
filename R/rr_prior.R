#' Prior of the study drug parameter for control charts
#'
#' Determines the parameters of the prior distribution of the study drug
#' event probability (Beta) or event rate (Gamma) from the prior of the
#' control parameter by approach 2 or 3 of Gould (2016, Section 3): the mean
#' of the control prior with a wider interquartile range, or given prior
#' probabilities of the ratio of the study drug and control parameters.
#'
#' @details
#' With \code{method = "iqr"}, the prior has the mean of \code{prior_c} and
#' an interquartile range \code{iqr_ratio} times that of \code{prior_c}
#' (Gould, 2016, Section 3.2). The mean fixes the ratio of the two
#' parameters, and the sum of the Beta parameters (or the Gamma shape) is
#' found by \code{\link[stats]{uniroot}}. For a fixed mean, the
#' interquartile range is largest at a small value of this sum (or shape)
#' and smaller on both sides of it; the solution is searched for on the side
#' of \code{prior_c}, on which the interquartile range changes monotonically
#' from that of \code{prior_c}.
#'
#' With \code{method = "ratio"}, the prior satisfies
#' \eqn{P(R < r_{crit}) = q_{crit}}{P(R < r_crit) = q_crit} and
#' \eqn{P(R > r_{max}) = q_{max}}{P(R > r_max) = q_max} for the ratio
#' \eqn{R = p_d / p_c}{R = p_d / p_c} of the independent study drug and
#' control parameters (Gould, 2016, Section 3.3), computed by
#' \code{\link{rr_cdf}}. For each value of the first parameter, the second
#' parameter (Beta shape2 or Gamma rate) solves the first equation; the
#' first parameter then solves the second equation. It is located on a grid
#' of its logarithm from -4 to 8 with step 0.5 and refined by
#' \code{\link[stats]{uniroot}}; the smallest solution on the grid is
#' returned. Gould (2016) finds the parameters by a grid search.
#'
#' Approach 1 of Gould (2016) uses the control prior for the study drug as
#' well (\code{prior_d = prior_c} in \code{\link{count_chart}}).
#'
#' @param prior_c Parameters of the prior of the control parameter:
#'   \code{c(shape1, shape2)} of a Beta distribution (binomial likelihood) or
#'   \code{c(shape, rate)} of a Gamma distribution (Poisson likelihood).
#' @param method \code{"iqr"} (approach 2 of Gould, 2016) or \code{"ratio"}
#'   (approach 3).
#' @param likelihood \code{"binomial"} or \code{"poisson"}.
#' @param iqr_ratio Ratio of the interquartile range of the study drug prior
#'   to that of the control prior (\code{method = "iqr"}).
#' @param r_crit,q_crit The ratio is below \code{r_crit} with prior
#'   probability \code{q_crit} (\code{method = "ratio"}).
#' @param r_max,q_max The ratio is above \code{r_max} with prior probability
#'   \code{q_max} (\code{method = "ratio"}).
#'
#' @return A list with elements
#'   \item{prior_d}{the parameters of the prior of the study drug parameter,
#'     \code{c(shape1, shape2)} or \code{c(shape, rate)};}
#'   \item{method, likelihood}{the arguments;}
#'   \item{check}{for \code{method = "iqr"}, the means (\code{mean_c},
#'     \code{mean_d}) and the interquartile ranges (\code{iqr_c},
#'     \code{iqr_d}) of the two priors; for \code{method = "ratio"}, the prior
#'     probabilities \code{prob_below} of \eqn{R < r_{crit}}{R < r_crit} and
#'     \code{prob_above} of \eqn{R > r_{max}}{R > r_max}.}
#'
#' @references
#' Gould, A. L. (2016). Control charts for monitoring accumulating adverse
#' event count frequencies from single and multiple blinded trials.
#' \emph{Statistics in Medicine}, 35(30), 5561--5578.
#' \doi{10.1002/sim.7073}
#'
#' @seealso \code{\link{count_chart}}, \code{\link{rr_cdf}}
#'
#' @examples
#' # Gould (2016), Event 2: control prior Beta(39, 1911)
#' rr_prior(c(39, 1911), method = "iqr")
#' rr_prior(c(39, 1911), method = "ratio")
#'
#' @export
rr_prior <- function(prior_c, method = c("iqr", "ratio"),
                     likelihood = c("binomial", "poisson"), iqr_ratio = 2,
                     r_crit = 2, q_crit = 0.5, r_max = 4, q_max = 0.1) {
  method <- match.arg(method)
  likelihood <- match.arg(likelihood)
  check_num(prior_c, "prior_c", len = 2L, lower = 0, lower_open = TRUE)
  binomial <- likelihood == "binomial"
  par_names <- if (binomial) c("shape1", "shape2") else c("shape", "rate")
  ac <- prior_c[[1L]]
  bc <- prior_c[[2L]]
  if (method == "iqr") {
    check_num(iqr_ratio, "iqr_ratio", lower = 0, lower_open = TRUE)
    m <- if (binomial) ac / (ac + bc) else ac / bc
    s0 <- if (binomial) ac + bc else ac
    par_of <- function(s) {
      if (binomial) c(m * s, (1 - m) * s) else c(s, s / m)
    }
    iqr_of <- function(s) {
      p <- par_of(s)
      q <- if (binomial) {
        qbeta(c(0.25, 0.75), p[1L], p[2L])
      } else {
        qgamma(c(0.25, 0.75), p[1L], p[2L])
      }
      q[2L] - q[1L]
    }
    iqr_c <- iqr_of(s0)
    s <- s0
    if (iqr_ratio != 1) {
      g <- function(ls) log(iqr_of(exp(ls))) - log(iqr_ratio * iqr_c)
      ls0 <- log(s0)
      # move log(s) in the direction in which g approaches 0, doubling or
      # halving s until g changes its sign; stop if g moves the other way
      slope <- g(ls0 + 1e-3) - g(ls0 - 1e-3)
      dir <- if ((iqr_ratio > 1) == (slope > 0)) 1 else -1
      lo <- ls0
      g_lo <- g(lo)
      found <- FALSE
      for (i in seq_len(60L)) {
        hi <- lo + dir * log(2)
        g_hi <- g(hi)
        if (!is.finite(g_hi) || (iqr_ratio > 1 && g_hi <= g_lo) ||
              (iqr_ratio < 1 && g_hi >= g_lo)) {
          break
        }
        if (sign(g_hi) != sign(g_lo)) {
          found <- TRUE
          break
        }
        lo <- hi
        g_lo <- g_hi
      }
      if (!found) {
        stop("No prior with the mean of 'prior_c' has an interquartile ",
             "range 'iqr_ratio' times that of 'prior_c'.", call. = FALSE)
      }
      s <- exp(uniroot(g, sort(c(lo, hi)), tol = 1e-12)$root)
    }
    pd <- par_of(s)
    names(pd) <- par_names
    check <- c(mean_c = m, mean_d = if (binomial) pd[[1L]] / sum(pd) else
      pd[[1L]] / pd[[2L]], iqr_c = iqr_c, iqr_d = iqr_of(s))
    return(list(prior_d = pd, method = method, likelihood = likelihood,
                check = check))
  }
  check_num(r_crit, "r_crit", lower = 0, lower_open = TRUE)
  check_num(r_max, "r_max", lower = 0, lower_open = TRUE)
  check_num(q_crit, "q_crit", lower = 0, upper = 1, lower_open = TRUE,
            upper_open = TRUE)
  check_num(q_max, "q_max", lower = 0, upper = 1, lower_open = TRUE,
            upper_open = TRUE)
  if (r_crit >= r_max) {
    stop("'r_crit' must be smaller than 'r_max'.", call. = FALSE)
  }
  if (q_crit + q_max >= 1) {
    stop("'q_crit' + 'q_max' must be smaller than 1.", call. = FALSE)
  }
  p_below <- function(a, b) rr_cdf(r_crit, c(a, b), prior_c, likelihood)
  p_above <- function(a, b) {
    rr_cdf(r_max, c(a, b), prior_c, likelihood, lower.tail = FALSE)
  }
  # second parameter for the first one a; P(R < r_crit) increases with it
  b_of <- function(a) {
    exp(uniroot(function(lb) p_below(a, exp(lb)) - q_crit, c(-5, 10),
                tol = 1e-12, extendInt = "upX")$root)
  }
  f_ratio <- function(la) {
    a <- exp(la)
    p_above(a, b_of(a)) - q_max
  }
  grid <- seq(-4, 8, by = 0.5)
  vals <- vapply(grid, function(la) {
    tryCatch(suppressWarnings(f_ratio(la)), error = function(e) NA_real_)
  }, numeric(1))
  i <- which(!is.na(vals[-1L]) & !is.na(vals[-length(vals)]) &
               sign(vals[-1L]) != sign(vals[-length(vals)]))
  if (length(i) == 0L) {
    stop("No prior of the study drug parameter gives these probabilities ",
         "of the ratio.", call. = FALSE)
  }
  la <- uniroot(f_ratio, grid[c(i[1L], i[1L] + 1L)], tol = 1e-12)$root
  pd <- c(exp(la), b_of(exp(la)))
  names(pd) <- par_names
  list(prior_d = pd, method = method, likelihood = likelihood,
       check = c(prob_below = p_below(pd[[1L]], pd[[2L]]),
                 prob_above = p_above(pd[[1L]], pd[[2L]])))
}
