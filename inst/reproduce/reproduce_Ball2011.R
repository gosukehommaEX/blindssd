# Reproduction of the operating characteristics (Tables 1 to 5) of
#   Ball G (2011). Continuous safety monitoring for randomized controlled
#   clinical trials with blinded treatment information. Part 4: One method.
#   Contemporary Clinical Trials 32(Suppl. 1):S11-S17.
#   doi:10.1016/j.cct.2011.05.008
# with bppt_boundary() and bppt_oc() of the blindssd package.
#
# Run from the package root after devtools::load_all() or library(blindssd):
#   source("inst/reproduce/reproduce_Ball2011.R")
# Output: inst/reproduce/results/reproduce_Ball2011.csv
# Run time: a few seconds.
#
# Design (Section 2): critical SAE rate 0.10; prior Beta(0.1 m, 0.9 m), with
# the minimum sample size m = 20 or 40 as alpha_0 + beta_0 and mean 0.10;
# signal if P(theta > 0.10 | x_n) is at least P = 0.80 or 0.90 (blindssd signals
# if it is greater; equality has probability 0). The rule applies for
# m <= n < M = 200, and the simulated patients enter in pairs of one patient
# of each arm, so the analyses are at n = m, m + 2, ..., 198 (allocation
# "fixed" with k = 1), and a trial without a signal counts as 200 in the
# sample size at the first signal. Table 5: modified SPRT of theta = 0.10
# against 0.14, signal if the log likelihood ratio C_n is at least
# log(2.7), at the same analyses for m = 20.
#
# The published values come from 10,000 simulated trials, and the exact
# values of bppt_oc() are compared with them within the Monte Carlo error:
# - proportion with a signal: tolerance three standard errors
#   sqrt(p (1 - p) / 10000) of the exact proportion p, plus 0.0005 for the
#   rounding to 0.1 percentage points;
# - quartiles and median of the sample size N at the first signal: a
#   simulated q-quantile equals the published n if the fraction of the
#   trials with N < n is at most q and the fraction with N <= n is at least
#   q. The item compares q with the nearest point of the exact interval
#   [P(N < n), P(N <= n)] for the published n, with tolerance three standard
#   errors sqrt(q (1 - q) / 10000) of a simulated fraction.

source("inst/reproduce/judge.R")
explained <- read_explained()

rows <- list()
add <- function(id, source, quantity, published, reproduced, tolerance,
                note = "") {
  rows[[length(rows) + 1L]] <<- data.frame(
    id = id, source = source, quantity = quantity, published = published,
    reproduced = reproduced, tolerance = tolerance, note = note,
    stringsAsFactors = FALSE)
}

n_sim <- 10000
scen <- data.frame(rate_c = rep(c(0.08, 0.10, 0.12), 4),
                   rate_d = rep(c(0.06, 0.10, 0.14, 0.18), each = 3))
# published proportions (percent) and the first quartile, median and third
# quartile of the sample size at the first signal, in the order of scen
tables <- list(
  list(table = 1, m = 20, cutoff = 0.80,
       prob = c(11.1, 19.1, 30.5, 30.8, 44.9, 58.6, 59.2, 73.0, 83.0, 83.5,
                91.1, 95.2),
       q = c(200, 200, 200, 200, 200, 200, 98, 200, 200, 90, 200, 200,
             50, 200, 200, 34, 126, 200, 34, 122, 200, 26, 72, 200,
             20, 52, 138, 20, 52, 134, 20, 42, 94, 20, 34, 72)),
  list(table = 2, m = 20, cutoff = 0.90,
       prob = c(3.6, 7.1, 13.9, 14.4, 24.4, 37.8, 37.7, 53.2, 67.1, 67.5,
                79.7, 88.3),
       q = c(200, 200, 200, 200, 200, 200, 200, 200, 200, 200, 200, 200,
             200, 200, 200, 94, 200, 200, 92, 200, 200, 58, 178, 200,
             42, 110, 200, 42, 110, 200, 34, 80, 170, 28, 60, 128)),
  list(table = 3, m = 40, cutoff = 0.80,
       prob = c(6.1, 13.1, 23.3, 23.9, 38.0, 52.3, 52.7, 68.2, 79.5, 79.9,
                88.9, 94.0),
       q = c(200, 200, 200, 200, 200, 200, 200, 200, 200, 200, 200, 200,
             92, 200, 200, 58, 178, 200, 58, 176, 200, 48, 102, 200,
             40, 74, 166, 40, 70, 160, 40, 58, 114, 40, 50, 92)),
  list(table = 4, m = 40, cutoff = 0.90,
       prob = c(1.6, 4.3, 9.8, 9.9, 19.4, 32.0, 31.3, 47.4, 62.3, 62.5,
                76.2, 85.8),
       q = c(200, 200, 200, 200, 200, 200, 200, 200, 200, 200, 200, 200,
             200, 200, 200, 140, 200, 200, 140, 200, 200, 86, 200, 200,
             62, 140, 200, 64, 138, 200, 50, 98, 192, 44, 78, 146)),
  list(table = 5, m = 20, cutoff = NA,
       prob = c(3.8, 7.5, 14.4, 14.8, 25.1, 38.2, 37.8, 53.5, 67.0, 67.2,
                79.6, 88.1),
       q = c(200, 200, 200, 200, 200, 200, 200, 200, 200, 200, 200, 200,
             196, 200, 200, 86, 200, 200, 84, 200, 200, 58, 170, 200,
             42, 104, 200, 42, 104, 200, 34, 74, 162, 28, 60, 120)))

# P(N < n) and P(N <= n) for the sample size N at the first signal, with
# N = n_max for the trials without a signal
level_of <- function(look, n, prob, n_max) {
  c(sum(look$prob_first[look$n < n]) + if (n > n_max) 1 - prob else 0,
    sum(look$prob_first[look$n <= n]) + if (n >= n_max) 1 - prob else 0)
}
q_names <- c("first quartile", "median", "third quartile")
for (tb in tables) {
  n_look <- seq(tb$m, 198, by = 2)
  if (tb$table == 5) {
    th0 <- 0.10
    th1 <- 0.14
    # smallest count with C_n >= log(2.7)
    y_crit <- ceiling((log(2.7) + n_look * log((1 - th0) / (1 - th1))) /
                        log(th1 * (1 - th0) / (th0 * (1 - th1))) - 1e-9)
    bound <- data.frame(n = n_look, y_crit = y_crit)
  } else {
    bound <- bppt_boundary(n = n_look, prior = c(0.1, 0.9) * tb$m,
                           crit = 0.10, cutoff = tb$cutoff)
  }
  oc <- bppt_oc(bound, scen$rate_c, scen$rate_d, k = 1, n_max = 200)
  qs <- matrix(tb$q, ncol = 3, byrow = TRUE)
  for (i in seq_len(nrow(scen))) {
    lab <- sprintf("standard %.2f, experimental %.2f", scen$rate_c[i],
                   scen$rate_d[i])
    p <- oc$summary$prob[i]
    add(sprintf("B_T%d_%d_prob", tb$table, i), sprintf("Table %d", tb$table),
        paste("proportion with a signal,", lab), tb$prob[i] / 100, p,
        3 * sqrt(p * (1 - p) / n_sim) + 0.0005)
    look <- oc$by_look[oc$by_look$scenario == i, ]
    for (j in 1:3) {
      q <- c(0.25, 0.5, 0.75)[j]
      n_pub <- qs[i, j]
      lv <- level_of(look, n_pub, p, 200)
      add(sprintf("B_T%d_%d_q%d", tb$table, i, 100 * q),
          sprintf("Table %d", tb$table),
          sprintf("%s of the sample size at the first signal (level), %s",
                  q_names[j], lab),
          q, min(max(q, lv[1L]), lv[2L]), 3 * sqrt(q * (1 - q) / n_sim),
          sprintf(paste0("published %g, exact quantile %g; P(N < %g) = %.4f,",
                         " P(N <= %g) = %.4f"),
                  n_pub, oc$summary[[paste0("q", q)]][i], n_pub, lv[1L],
                  n_pub, lv[2L]))
    }
  }
}

tab <- judge(do.call(rbind, rows), explained)
print_counts(tab, "reproduce_Ball2011")
dir.create("inst/reproduce/results", showWarnings = FALSE, recursive = TRUE)
utils::write.csv(tab, "inst/reproduce/results/reproduce_Ball2011.csv",
                 row.names = FALSE)
# the results are saved first so that a failed self-check can be inspected
self_check(tab)
