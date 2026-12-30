# Validation of the simulations of sim_oc() for the models of the pooled
# count (BINBETA, CANARY and BPPT) and for the rules of the SPRT and the
# MaxSPRT (MAXSPRT) against exact probabilities. In a design
# with one analysis, all subjects entering at time 0 and followed up to the
# analysis, the number of subjects with the event is the sum of two binomial
# counts with the arm sizes of sim_blinded() (round(n * k / (k + 1)) on study
# drug). The posterior probability of each model (or the log likelihood
# ratio) increases with the count over the range of the simulated counts, so
# a trial has a signal exactly when its count is at least the critical count
# of signal_count(), bppt_boundary(), sprt_boundary() or maxsprt_boundary(),
# and count_oc() gives the probability of a signal.
#
# Run from the package root after devtools::load_all() or library(blindssd):
#   source("inst/validation/validate_sim_oc_exact.R")
# Output: inst/validation/results/validate_sim_oc_exact.csv
# Run time: about a minute.
#
# Items, for each scenario and model:
# - the number of simulated trials whose signal differs from (count >= the
#   critical count); it must be 0 (tolerance 0.5 for an integer);
# - the proportion of trials with a signal against the exact probability of
#   count_oc(), within four Monte Carlo standard errors of the exact
#   probability;
# and, for each scenario, the mean count of the simulated trials against its
# expectation, within four standard errors. The critical counts (15 for
# BPPT, 17 for BINBETA, 23 for CANARY, 19 for the SPRT and 16 for the
# MaxSPRT) and the exact probabilities were computed before in Python with
# the methods of python/ref_binbeta.py, python/ref_canary.py and
# python/ref_sprt.py.

source("inst/reproduce/judge.R")
explained <- read_explained("inst/validation/explained.csv")

n <- 200
k <- 2
n_sim <- 4000
seed <- 20261129
p_c <- 0.05
p_d <- c(null = 0.05, doubled = 0.10, tripled = 0.15)
cutoff <- 0.9
rr0 <- 1
rate_of <- function(p) -log(1 - p) / 52
design <- list(n = n, k = k, accrual = 0, follow_up = 52,
               analysis_time = 52, dist = "exponential",
               par_p = rate_of(p_c), par_d = rate_of(p_c))
priors <- list(binbeta = list(prior_c = c(5, 95), prior_d = c(1, 1)),
               canary = list(prior_c = c(5, 95)),
               bppt = list(prior = c(1, 19), crit = 0.05),
               # pooled probability with a doubled risk on study drug
               sprt = list(rate0 = p_c, rate1 = p_c * (1 + 2 * k) / (1 + k)))
b_max <- maxsprt_boundary(n = n, rate0 = p_c)
priors$maxsprt <- list(rate0 = p_c, llr_crit = attr(b_max, "llr_crit"))
# critical counts with the settings of sim_oc() (no convergence check)
no_check <- list(check = FALSE)
y_crit <- c(
  BINBETA = signal_count(n, method = "binbeta", k = k, prior_c = c(5, 95),
                         prior_d = c(1, 1), rr0 = rr0, cutoff = cutoff,
                         control = no_check)$y_crit,
  CANARY = signal_count(n, method = "canary", k = k, prior_c = c(5, 95),
                        crit = rr0, cutoff = cutoff,
                        control = no_check)$y_crit,
  BPPT = bppt_boundary(n = n, prior = c(1, 19), crit = 0.05,
                       cutoff = cutoff)$y_crit,
  SPRT = sprt_boundary(n = n, rate0 = priors$sprt$rate0,
                       rate1 = priors$sprt$rate1)$y_crit,
  MAXSPRT = b_max$y_crit)
n_d <- round(n * k / (k + 1))
n_c <- n - n_d

rows <- list()
add <- function(id, source, quantity, reference, blindssd, tolerance,
                note = "") {
  rows[[length(rows) + 1L]] <<- data.frame(
    id = id, source = source, quantity = quantity, published = reference,
    reproduced = blindssd, tolerance = tolerance, note = note,
    stringsAsFactors = FALSE)
}

for (s in names(p_d)) {
  design_s <- utils::modifyList(design, list(par_d = rate_of(p_d[[s]])))
  oc <- sim_oc(n_sim, design_s, models = names(y_crit), priors = priors,
               rr0 = rr0, cutoff = cutoff, seed = seed, keep = TRUE)
  r <- oc$results
  for (m in names(y_crit)) {
    x <- r[r$model == m, ]
    rule <- x$n_event >= y_crit[[m]]
    differ <- sum(is.na(x$signal) | x$signal != rule)
    lab <- sprintf("scenario %s (p_c = %g, p_d = %g)", s, p_c, p_d[[s]])
    add(sprintf("SX_%s_%s_RULE", s, m), m,
        sprintf("trials whose signal differs from count >= %d, %s",
                y_crit[[m]], lab),
        0, differ, 0.5, sprintf("%d trials", nrow(x)))
    pe <- count_oc(y_crit[[m]], n, rate_c = p_c, rate_d = p_d[[s]], k = k)
    add(sprintf("SX_%s_%s_PROB", s, m), m,
        sprintf("probability of a signal, count_oc() vs simulation, %s", lab),
        pe, mean(x$signal), 4 * sqrt(pe * (1 - pe) / nrow(x)),
        sprintf("y_crit = %d, %d trials, tolerance 4 SE", y_crit[[m]],
                nrow(x)))
  }
  y <- r$n_event[r$model == "BPPT"]
  ey <- n_c * p_c + n_d * p_d[[s]]
  vy <- n_c * p_c * (1 - p_c) + n_d * p_d[[s]] * (1 - p_d[[s]])
  add(sprintf("SX_%s_COUNT", s), "sim_blinded",
      sprintf("mean number of subjects with the event, scenario %s", s),
      ey, mean(y), 4 * sqrt(vy / length(y)),
      sprintf("%d trials, tolerance 4 SE", length(y)))
}

tab <- judge(do.call(rbind, rows), explained)
print_counts(tab, "validate_sim_oc_exact")
self_check(tab)
names(tab)[names(tab) == "published"] <- "reference"
names(tab)[names(tab) == "reproduced"] <- "blindssd"
dir.create("inst/validation/results", showWarnings = FALSE, recursive = TRUE)
utils::write.csv(tab, "inst/validation/results/validate_sim_oc_exact.csv",
                 row.names = FALSE)
