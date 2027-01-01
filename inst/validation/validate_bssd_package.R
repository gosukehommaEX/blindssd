# Validation of map_beta() and mapbern_post() against the bssd package of the
# authors of Brock et al. (2023), which samples the same model with Stan.
#
# Requirements: the R package bssd (version 0.5.2 or later) from CRAN, which
# installs rstan and RBesT.
# Run from the package root after devtools::load_all() or library(blindssd):
#   source("inst/validation/validate_bssd_package.R")
# Output: inst/validation/results/validate_bssd_package.csv
# Run time: about 45 minutes with four cores.
#
# Part 1 compares both steps of the method for five data sets. The mean and
# the distribution function of the MAP prior from map_beta() are compared with
# the draws of bssd::stan_map_patient_data(). The posterior is then computed by
# bssd::stan_bssd() and mapbern_post() with the same mixture prior, which
# bssd::fit_mixture() fits to these draws. An item is PASS when the blindssd
# value is within four Monte Carlo standard errors of the MCMC value. In the
# first four data sets, map_beta() gets the numbers of events and subjects of
# the historical arms. In the fifth, the follow-up time differs between the arms
# and one arm has no event, and map_beta() gets the data of the subjects.
#
# Part 2 compares the mean of gamma = P(pi_d > pi_c | data) over simulated
# trials of two settings of Tables 1 and 3 of Brock et al. (2023), one with few
# historical events ("BR") and one with high heterogeneity ("BC"). Each trial is
# analyzed in all steps by bssd with its default settings of the sampler, and
# by blindssd. The tolerance of the means is 0.04, which is about that of these
# settings in reproduce_Brock2023.R. The historical subjects have one year of
# follow-up here, and fit_mixture() of bssd does not constrain the mixture. The
# published means, which are given in the note, belong to other follow-up times
# and to a constrained mixture (see README.md in inst/reproduce), so they are
# not the reference values of this comparison.

if (!requireNamespace("bssd", quietly = TRUE) ||
      utils::packageVersion("bssd") < "0.5.2" ||
      !"stan_bssd" %in% getNamespaceExports("bssd")) {
  stop("The package bssd (version 0.5.2 or later) from CRAN is needed: ",
       "install.packages(\"bssd\").")
}
source("inst/reproduce/judge.R")
explained <- read_explained("inst/validation/explained.csv")

n_chain <- 4
n_core <- min(n_chain, parallel::detectCores())
n_iter <- 4000        # iterations per chain in part 1, half of them warm-up
n_trial <- c(BR = 20, BC = 10)  # trials per setting in part 2
hyper <- c(1 / 3, 1 / 3, 5, 5)  # priors of a and b of the MAP model
version <- paste("bssd", utils::packageVersion("bssd"))

rows <- list()
add <- function(id, quantity, reference, blindssd, tolerance, note = "") {
  rows[[length(rows) + 1L]] <<- data.frame(
    id = id, source = version, quantity = quantity, published = reference,
    reproduced = blindssd, tolerance = tolerance, note = note,
    stringsAsFactors = FALSE)
}

# mean and Monte Carlo standard error of draws (iterations x chains)
mc_mean <- function(x) {
  x <- array(as.numeric(x), c(dim(x)[1:2], 1L))
  m <- rstan::monitor(x, warmup = 0, print = FALSE)
  c(mean = mean(x), se = as.numeric(m[1L, "se_mean"]))
}
draws_of <- function(fit, parameter) {
  rstan::extract(fit$fit, parameter, permuted = FALSE)[, , 1L]
}
# subject-level data from the numbers of events in the arms
subjects <- function(events, n, t = 1) {
  data.frame(y = unlist(Map(function(e, m) rep(1:0, c(e, m - e)), events, n)),
             trial = rep(seq_along(n), n), t = t)
}
# MAP prior with bssd: the fit and the mixture fitted to its draws
bssd_map <- function(h, seed, ...) {
  fit <- bssd::stan_map_patient_data(
    y = h$y, trial = h$trial, time = h$t, a_alpha = hyper[1],
    a_beta = hyper[2], b_alpha = hyper[3], b_beta = hyper[4],
    chains = n_chain, cores = n_core, seed = seed, refresh = 0, ...)
  mix <- unclass(bssd::fit_mixture(fit))
  list(fit = fit, prior = cbind(w = mix["w", ], shape1 = mix["a", ],
                                shape2 = mix["b", ]))
}
bssd_post <- function(y, t, k, prior, seed, ...) {
  bssd::stan_bssd(
    y = y, time = t, prob_arm1 = 1 / (k + 1), w1 = prior[, "w"],
    pi1_alpha = prior[, "shape1"], pi1_beta = prior[, "shape2"], w2 = 1,
    pi2_alpha = 1 / 3, pi2_beta = 1 / 3, chains = n_chain, cores = n_core,
    seed = seed, refresh = 0, ...)
}

# ---- Part 1: five data sets ------------------------------------------------
# events, n and h_time: historical control arms (one year of follow-up without
# h_time); the follow-up times of the subjects of
# the ongoing study are equally spaced between t_range[1] and t_range[2]
cases <- list(
  list(id = "M1", events = c(9, 11, 10), n = c(100, 100, 100), n_new = 200,
       y_new = 30, k = 3, t_range = c(1, 1)),
  list(id = "M2", events = c(1, 0, 1), n = c(40, 40, 40), n_new = 200,
       y_new = 5, k = 3, t_range = c(1, 1)),
  list(id = "M3", events = c(3, 5, 8, 5, 9, 14),
       n = c(50, 50, 50, 100, 100, 100), n_new = 150, y_new = 14, k = 1,
       t_range = c(1, 1)),
  list(id = "M4", events = c(4, 6), n = c(80, 120), n_new = 180, y_new = 16,
       k = 2, t_range = c(0.2, 2)),
  list(id = "M5", events = c(0, 2, 1), n = c(40, 40, 40),
       h_time = c(0.5, 1, 1.5), n_new = 200, y_new = 5, k = 3,
       t_range = c(1, 1)))
for (cs in cases) {
  h <- if (is.null(cs$h_time)) {
    subjects(cs$events, cs$n)
  } else {
    subjects(cs$events, cs$n, rep(cs$h_time, cs$n))
  }
  # events are spread evenly over the subjects of the ongoing study
  y <- integer(cs$n_new)
  y[round(seq(1, cs$n_new, length.out = cs$y_new))] <- 1L
  t <- seq(cs$t_range[1], cs$t_range[2], length.out = cs$n_new)
  label <- sprintf("historical events %s of %s, %d events of %d, k = %d",
                   paste(cs$events, collapse = "/"),
                   paste(cs$n, collapse = "/"), cs$y_new, cs$n_new, cs$k)
  if (!is.null(cs$h_time)) {
    label <- paste0(label, ", historical follow-up ",
                    paste(cs$h_time, collapse = "/"), " years")
  }
  stan <- list(iter = n_iter, control = list(adapt_delta = 0.99))
  map <- do.call(bssd_map, c(list(h = h, seed = 1), stan))
  exact <- if (is.null(cs$h_time)) {
    map_beta(events = cs$events, n = cs$n)
  } else {
    map_beta(y = h$y, t = h$t, study = h$trial)
  }
  pi_star <- draws_of(map$fit, "pi_star")
  s <- mc_mean(pi_star)
  add(sprintf("BS_%s_MAP_MEAN", cs$id), paste("mean of the MAP prior,", label),
      s[["mean"]], attr(exact, "moments")[["mean"]], 4 * s[["se"]],
      sprintf("MCMC SE %.5f", s[["se"]]))
  q <- attr(exact, "moments")[["mean"]]
  s <- mc_mean(pi_star <= q)
  add(sprintf("BS_%s_MAP_CDF", cs$id),
      sprintf("P(pi_c <= %.4f) under the MAP prior, %s", q, label),
      s[["mean"]], sum(exact$w * stats::pbeta(q, exact$shape1, exact$shape2)),
      4 * s[["se"]], sprintf("MCMC SE %.4f", s[["se"]]))
  post <- do.call(bssd_post, c(list(y = y, t = t, k = cs$k,
                                    prior = map$prior, seed = 2), stan))
  fit <- mapbern_post(y, t, k = cs$k, prior_c = map$prior)
  pi_c <- draws_of(post, "pi1")
  pi_d <- draws_of(post, "pi2")
  s <- mc_mean(pi_d > pi_c)
  add(sprintf("BS_%s_PROB", cs$id), paste("P(pi_d > pi_c | data),", label),
      s[["mean"]], fit$prob, 4 * s[["se"]],
      sprintf("MCMC SE %.4f", s[["se"]]))
  s <- mc_mean(pi_c)
  add(sprintf("BS_%s_PIC", cs$id), paste("posterior mean of pi_c,", label),
      s[["mean"]], fit$estimates[["pi_c"]], 4 * s[["se"]],
      sprintf("MCMC SE %.5f", s[["se"]]))
  s <- mc_mean(pi_d)
  add(sprintf("BS_%s_PID", cs$id), paste("posterior mean of pi_d,", label),
      s[["mean"]], fit$estimates[["pi_d"]], 4 * s[["se"]],
      sprintf("MCMC SE %.5f", s[["se"]]))
  cat("data set", cs$id, "done\n")
}

# ---- Part 2: trials of two settings of Brock et al. (2023) -----------------
# setting: row of the design in reproduce_Brock2023_simulation.R; the seed is
# 20231124 + setting
settings <- list(
  list(id = "BR", setting = 53L, n = 200, lambda_c = 0.02, sizes = rep(40, 3),
       multiplier = rep(1, 3), published = 0.57, label = paste(
         "rare events, no heterogeneity, N = 120, n = 200, HR = 1")),
  list(id = "BC", setting = 45L, n = 200, lambda_c = 0.1,
       sizes = rep(c(50, 100, 200), each = 3),
       multiplier = rep(c(0.5, 1, 1.5), 3), published = 0.38, label = paste(
         "common events, high heterogeneity, N = 1050, n = 200, HR = 1")))
for (st in settings) {
  set.seed(20231124L + st$setting)
  # trials with the hazard ratio 1
  trials <- lapply(seq_len(n_trial[[st$id]]), function(s) {
    events <- rbinom(length(st$sizes), st$sizes,
                     1 - exp(-st$lambda_c * st$multiplier))
    # treatment groups, which do not change the event probability here
    rbinom(st$n, 1, 0.75)
    list(events = events,
         y = rbinom(st$n, 1, rep(1 - exp(-st$lambda_c), st$n)))
  })
  gam <- vapply(seq_along(trials), function(s) {
    d <- trials[[s]]
    t <- rep(1, st$n)
    # with few historical events, the default settings give divergent
    # transitions, about which rstan warns
    suppressWarnings({
      map <- bssd_map(subjects(d$events, st$sizes), seed = s)
      post <- bssd_post(d$y, t, 3, map$prior, seed = s)
    })
    exact <- map_beta(events = d$events, n = st$sizes)
    c(bssd = mean(draws_of(post, "pi2") > draws_of(post, "pi1")),
      blindssd = mapbern_post(d$y, t, k = 3, prior_c = exact)$prob)
  }, numeric(2))
  d <- gam["blindssd", ] - gam["bssd", ]
  add(sprintf("BS_%s_MEAN", st$id),
      sprintf("mean of gamma over the first %d trials, %s", length(d),
              st$label),
      mean(gam["bssd", ]), mean(gam["blindssd", ]), 0.04,
      sprintf(paste("mean difference per trial %.3f (SE %.3f), largest",
                    "absolute difference %.3f; published mean %.2f"),
              mean(d), stats::sd(d) / sqrt(length(d)), max(abs(d)),
              st$published))
  cat("setting", st$id, "done\n")
}

tab <- judge(do.call(rbind, rows), explained)
print_counts(tab, "validate_bssd_package")
names(tab)[names(tab) == "published"] <- "reference"
names(tab)[names(tab) == "reproduced"] <- "blindssd"
dir.create("inst/validation/results", showWarnings = FALSE, recursive = TRUE)
utils::write.csv(tab, "inst/validation/results/validate_bssd_package.csv",
                 row.names = FALSE)
# the results are saved first so that a failed self-check can be inspected
names(tab)[names(tab) == "reference"] <- "published"
names(tab)[names(tab) == "blindssd"] <- "reproduced"
self_check(tab)
