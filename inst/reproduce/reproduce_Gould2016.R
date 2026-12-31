# Reproduction of the prior parameters of Section 4 of
#   Gould AL (2016). Control charts for monitoring accumulating adverse
#   event count frequencies from single and multiple blinded trials.
#   Statistics in Medicine 35(30):5561-5578. doi:10.1002/sim.7073
# with elicit_prior(), rr_prior() and rr_cdf() of the blindssd package. The
# control charts themselves are shown only in figures (count_chart()
# computes them).
#
# Run from the package root after devtools::load_all() or library(blindssd):
#   source("inst/reproduce/reproduce_Gould2016.R")
# Output: inst/reproduce/results/reproduce_Gould2016.csv
# Run time: about ten seconds.
#
# Control priors: an expected rate of 13% with 85% prior probability between
# 10% and 15% (Event 1) and of 2% with 95% probability between 1.5% and 3%
# (Event 2), as Beta (Section 4.1) and Gamma (Section 4.2) distributions
# from elicit_prior() with the mean; tolerance 1% of the published value
# (the parameters are rounded to two or three significant digits).
# Approach 2: the mean of the control prior and twice its interquartile
# range (rr_prior(method = "iqr")); tolerance 2% of the published value
# (13 and 87, rounded to a sum of 100, for Event 1).
# Approach 3: P(R < 2) = 0.5 and P(R > 4) = 0.1 for R = p_T / p_C. The
# article finds the parameters by a grid search, so the items compare the
# prior probabilities of the published parameters (rr_cdf()) with 0.5 and
# 0.1, with tolerance 0.015. The parameters of rr_prior(method = "ratio"),
# which solves the two equations, are compared with tolerance 2% of the
# published value; the differences are registered in explained.csv.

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
add_pair <- function(id, source, quantity, published, reproduced, rel_tol,
                     note = "") {
  for (j in 1:2) {
    add(sprintf("%s_%d", id, j), source,
        sprintf("%s, parameter %d", quantity, j), published[j],
        reproduced[[j]], if (is.na(rel_tol)) NA else rel_tol * published[j],
        note)
  }
}

events <- list(
  list(id = "B1", event = 1, lik = "binomial", q = c(0.10, 0.15), p = 0.85,
       mean = 0.13, family = "beta", control = c(52, 348),
       iqr = c(13, 87), ratio = c(2.5, 5.14), section = "Section 4.1"),
  list(id = "B2", event = 2, lik = "binomial", q = c(0.015, 0.03), p = 0.95,
       mean = 0.02, family = "beta", control = c(39, 1911),
       iqr = c(11, 539), ratio = c(3.2, 70), section = "Section 4.1"),
  list(id = "P1", event = 1, lik = "poisson", q = c(0.10, 0.15), p = 0.85,
       mean = 0.13, family = "gamma", control = c(59.2, 455.4),
       iqr = c(14.55, 111.92), ratio = c(3.03, 10.5),
       section = "Section 4.2"),
  list(id = "P2", event = 2, lik = "poisson", q = c(0.015, 0.03), p = 0.95,
       mean = 0.02, family = "gamma", control = c(39.5, 1975),
       iqr = c(9.46, 473), ratio = c(2.95, 67.5), section = "Section 4.2"))
for (ev in events) {
  lab <- sprintf("Event %d, %s", ev$event, ev$lik)
  pc <- elicit_prior(ev$q, ev$p, ev$family, mean = ev$mean)
  add_pair(paste0("G16_PRIOR_", ev$id), ev$section,
           paste("control prior,", lab), ev$control, pc, 0.01)
  r2 <- rr_prior(ev$control, method = "iqr", likelihood = ev$lik)
  add_pair(paste0("G16_IQR_", ev$id), ev$section,
           paste("approach 2 prior,", lab), ev$iqr, r2$prior_d, 0.02)
  q_iqr <- function(pr) {
    q <- if (ev$lik == "binomial") qbeta(c(0.25, 0.75), pr[1], pr[2]) else
      qgamma(c(0.25, 0.75), pr[1], pr[2])
    q[2] - q[1]
  }
  add(paste0("G16_IQR_", ev$id, "_ratio"), ev$section,
      paste("interquartile range of the published approach 2 prior",
            "divided by that of the control prior,", lab),
      2, q_iqr(ev$iqr) / q_iqr(ev$control), NA,
      paste("property of the published prior, not a result of blindssd;",
            "the prior itself is judged"))
  add(paste0("G16_RATIO_", ev$id, "_crit"), ev$section,
      paste("P(R < 2) under the published approach 3 prior,", lab), 0.5,
      rr_cdf(2, ev$ratio, ev$control, ev$lik), 0.015)
  add(paste0("G16_RATIO_", ev$id, "_max"), ev$section,
      paste("P(R > 4) under the published approach 3 prior,", lab), 0.1,
      rr_cdf(4, ev$ratio, ev$control, ev$lik, lower.tail = FALSE), 0.015)
  r3 <- rr_prior(ev$control, method = "ratio", likelihood = ev$lik)
  add_pair(paste0("G16_RATIO_", ev$id, "_par"), ev$section,
           paste("approach 3 prior from rr_prior(),", lab), ev$ratio,
           r3$prior_d, 0.02)
}
# Event 1, binomial: the first parameter 2.05 instead of the published 2.5
alt <- c(2.05, 5.14)
add("G16_RATIO_B1_alt_crit", "Section 4.1",
    "P(R < 2) under Beta(2.05, 5.14), Event 1, binomial", 0.5,
    rr_cdf(2, alt, c(52, 348)), NA,
    "a prior that is not in the article, shown for comparison")
add("G16_RATIO_B1_alt_max", "Section 4.1",
    "P(R > 4) under Beta(2.05, 5.14), Event 1, binomial", 0.1,
    rr_cdf(4, alt, c(52, 348), lower.tail = FALSE), NA,
    "a prior that is not in the article, shown for comparison")

tab <- judge(do.call(rbind, rows), explained)
print_counts(tab, "reproduce_Gould2016")
dir.create("inst/reproduce/results", showWarnings = FALSE, recursive = TRUE)
utils::write.csv(tab, "inst/reproduce/results/reproduce_Gould2016.csv",
                 row.names = FALSE)
# the results are saved first so that a failed self-check can be inspected
self_check(tab)
