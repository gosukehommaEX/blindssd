#' Exact operating characteristics of continuous monitoring of a pooled
#' count
#'
#' Computes the probability that the pooled event count crosses a boundary
#' at some analysis, and the distribution of the number of subjects (or the
#' exposure) at the first signal, under true event probabilities or rates of
#' study drug and control: the operating characteristics that Ball (2011,
#' Tables 1 to 5) estimated by simulation.
#'
#' @details
#' A signal is given at the first analysis \eqn{j}{j} at which the pooled
#' count reaches \code{y_crit[j]} (no signal is possible at an analysis with
#' \code{y_crit} equal to \code{NA}). The distribution of the count among the
#' trials without a signal so far is carried from one analysis to the next
#' by adding the independent count of the subjects (or exposure) in between,
#' and the part at or above the boundary is removed (absorbed) at each
#' analysis. The results are exact up to rounding errors.
#'
#' For the binomial likelihood with \code{allocation = "fixed"}, the
#' analysis with \code{n} subjects has
#' \eqn{N_d = \mathrm{round}(k n / (k + 1))}{N_d = round(k * n / (k + 1))}
#' subjects on study drug and \eqn{n - N_d}{n - N_d} on control, so with
#' \code{k = 1} and analyses after every second subject, each pair holds one
#' subject of each arm, as in the simulations of Ball (2011); the count of
#' the new subjects is the sum of binomial counts of the two arms. With
#' \code{allocation = "random"}, each subject is on study drug with
#' probability \eqn{k / (k + 1)}{k / (k + 1)}, and the new count is binomial
#' with the pooled probability
#' \eqn{(p_c + k p_d) / (k + 1)}{(p_c + k * p_d) / (k + 1)}. For the Poisson
#' likelihood (a boundary with the column \code{exposure}), the exposure is
#' divided between the arms in the ratio \eqn{k:1}{k:1}, and the new count is
#' Poisson with mean the new exposure times the pooled rate
#' \eqn{(\lambda_c + k \lambda_d) / (k + 1)}{(lambda_c + k * lambda_d) / (k + 1)}.
#'
#' The boundary can come from \code{\link{bppt_boundary}},
#' \code{\link{signal_count}}, \code{\link{sprt_boundary}},
#' \code{\link{maxsprt_boundary}} or any other rule on the pooled count.
#'
#' @param boundary A data frame with increasing numbers of subjects
#'   \code{n} (binomial likelihood) or exposures \code{exposure} (Poisson
#'   likelihood) of the analyses, and the critical counts \code{y_crit} (a
#'   signal if the pooled count is at least \code{y_crit}; \code{NA}, not
#'   allowed for the Poisson likelihood, for no signal).
#' @param rate_c,rate_d True event probabilities (binomial) or rates
#'   (Poisson) of control and study drug; recycled to a common length, one
#'   scenario for each element.
#' @param k Randomization ratio of study drug to control (\code{k:1}).
#' @param allocation \code{"fixed"} or \code{"random"} arm sizes (binomial
#'   likelihood only).
#' @param n_max Number of subjects (or exposure) counted for the trials
#'   without a signal in the distribution of the number at the first signal;
#'   by default the last analysis.
#' @param probs Probabilities of the quantiles of the number of subjects (or
#'   exposure) at the first signal.
#'
#' @return An object of class \code{blindssd_oc} (with \code{print} and
#'   \code{plot} methods), a list of two data frames:
#'   \item{summary}{one row per scenario with \code{rate_c}, \code{rate_d},
#'     the pooled rate \code{rate_pooled}, the probability \code{prob} of a
#'     signal at some analysis, the expected number \code{expected} of
#'     subjects (or exposure) at the first signal or \code{n_max}, and its
#'     quantiles (columns \code{q0.25}, \code{q0.5}, \code{q0.75} for the
#'     default \code{probs}; the smallest analysis at which the probability
#'     of a signal so far reaches the probability, or \code{n_max});}
#'   \item{by_look}{one row per scenario and analysis with \code{scenario}
#'     (the row of \code{summary}), \code{n} (or \code{exposure}),
#'     \code{prob_first} (the probability of the first signal at this
#'     analysis) and \code{prob_cum} (the probability of a signal so far).}
#'
#' @references
#' Ball, G. (2011). Continuous safety monitoring for randomized controlled
#' clinical trials with blinded treatment information. Part 4: One method.
#' \emph{Contemporary Clinical Trials}, 32(Suppl. 1), S11--S17.
#' \doi{10.1016/j.cct.2011.05.008}
#'
#' @seealso \code{\link{bppt_boundary}}, \code{\link{sprt_boundary}},
#'   \code{\link{maxsprt_boundary}}, \code{\link{count_oc}} for one
#'   analysis.
#'
#' @examples
#' # Ball (2011), Table 1: true SAE rate 0.10 on standard therapy and 0.06
#' # to 0.18 on the experimental treatment
#' b <- bppt_boundary(n = seq(20, 198, by = 2), prior = c(2, 18),
#'                    crit = 0.10, cutoff = 0.8)
#' oc <- bppt_oc(b, rate_c = 0.10, rate_d = c(0.06, 0.10, 0.14, 0.18),
#'               n_max = 200)
#' oc$summary
#'
#' @export
bppt_oc <- function(boundary, rate_c, rate_d, k = 1,
                    allocation = c("fixed", "random"), n_max = NULL,
                    probs = c(0.25, 0.5, 0.75)) {
  allocation <- match.arg(allocation)
  if (!is.data.frame(boundary) || !("y_crit" %in% names(boundary)) ||
        sum(c("n", "exposure") %in% names(boundary)) != 1L) {
    stop("'boundary' must be a data frame with the column 'y_crit' and ",
         "one of the columns 'n' and 'exposure'.", call. = FALSE)
  }
  binomial <- "n" %in% names(boundary)
  size_name <- if (binomial) "n" else "exposure"
  size <- as.numeric(boundary[[size_name]])
  y_crit <- as.numeric(boundary[["y_crit"]])
  check_num(size, size_name, len = NULL, lower = 0, lower_open = TRUE,
            integer = binomial)
  if (length(size) > 1L && any(diff(size) <= 0)) {
    stop("'boundary$", size_name, "' must be increasing.", call. = FALSE)
  }
  if (!binomial && anyNA(y_crit)) {
    stop("'boundary$y_crit' must not be NA for the Poisson likelihood.",
         call. = FALSE)
  }
  ok <- !is.na(y_crit)
  if (any(ok)) {
    check_num(y_crit[ok], "y_crit", len = NULL, lower = 0, integer = TRUE)
  }
  y_crit <- round(y_crit)
  check_num(k, "k", lower = 0, lower_open = TRUE)
  upper <- if (binomial) 1 else Inf
  len <- max(length(rate_c), length(rate_d))
  rate_c <- rep_len(rate_c, len)
  rate_d <- rep_len(rate_d, len)
  check_num(rate_c, "rate_c", len = NULL, lower = 0, upper = upper)
  check_num(rate_d, "rate_d", len = NULL, lower = 0, upper = upper)
  if (is.null(n_max)) {
    n_max <- size[length(size)]
  }
  check_num(n_max, "n_max", lower = size[length(size)])
  check_num(probs, "probs", len = NULL, lower = 0, upper = 1,
            lower_open = TRUE, upper_open = TRUE)
  if (binomial) {
    size <- round(size)
  }
  wc <- 1 / (k + 1)
  pooled <- wc * rate_c + (1 - wc) * rate_d
  m <- length(size)

  # probability of the first signal at each analysis for one scenario
  first_signal <- function(rc, rd, rp) {
    first <- numeric(m)
    dist <- 1
    prev <- 0
    prev_d <- 0
    for (j in seq_len(m)) {
      if (length(dist) == 0L) {
        break
      }
      yc <- y_crit[j]
      if (binomial) {
        if (allocation == "fixed") {
          nd <- round(k * size[j] / (k + 1))
          nc <- size[j] - nd
          dd <- nd - prev_d
          dc <- nc - (prev - prev_d)
          inc <- conv_pmf(dbinom(0:dd, dd, rd), dbinom(0:dc, dc, rc))
          prev_d <- nd
        } else {
          dn <- size[j] - prev
          inc <- dbinom(0:dn, dn, rp)
        }
        dist <- conv_pmf(dist, inc)
        if (!is.na(yc) && yc < length(dist)) {
          first[j] <- sum(dist[(yc + 1):length(dist)])
          dist <- dist[seq_len(yc)]
        }
      } else {
        mu <- (size[j] - prev) * rp
        if (yc == 0) {
          first[j] <- sum(dist)
          dist <- numeric(0)
        } else {
          x <- seq_along(dist) - 1
          # a state x reaches the boundary if the new count is at least
          # yc - x
          first[j] <- sum(dist * ppois(yc - x - 1, mu, lower.tail = FALSE))
          dist <- conv_pmf(dist, dpois(0:(yc - 1), mu))[seq_len(yc)]
        }
      }
      prev <- size[j]
    }
    first
  }

  sums <- vector("list", len)
  looks <- vector("list", len)
  for (i in seq_len(len)) {
    first <- first_signal(rate_c[i], rate_d[i], pooled[i])
    cum <- cumsum(first)
    prob <- cum[m]
    q <- vapply(probs, function(p) {
      # tolerance for the rounding error of the sum, as in count_chart()
      j <- which(cum >= p - 1e-12)[1L]
      if (is.na(j)) n_max else size[j]
    }, numeric(1))
    names(q) <- paste0("q", probs)
    sums[[i]] <- data.frame(rate_c = rate_c[i], rate_d = rate_d[i],
                            rate_pooled = pooled[i], prob = prob,
                            expected = sum(size * first) +
                              n_max * (1 - prob),
                            t(q), check.names = FALSE)
    looks[[i]] <- data.frame(scenario = i, size = size, prob_first = first,
                             prob_cum = cum)
  }
  by_look <- do.call(rbind, looks)
  names(by_look)[2L] <- size_name
  out <- list(summary = do.call(rbind, sums), by_look = by_look)
  class(out) <- "blindssd_oc"
  out
}
