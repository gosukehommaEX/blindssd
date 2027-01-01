# Effect of the mixture approximation in the simulation of Table 3 of
#   Brock K, Chen C, Ho S, Fuller G, Woolfolk J, McShea C, Penard N (2023).
#   A Bayesian method for safety signal detection in ongoing blinded
#   randomised controlled trials. Pharmaceutical Statistics 22(2):378-395.
#   doi:10.1002/pst.2278
# for rare events with 120 historical subjects (columns "None" and "High",
# 16 settings), where reproduce_Brock2023_simulation.R does not reproduce most of
# the published means.
#
# Brock et al. approximated the MAP prior by a mixture of beta densities that
# was fitted to MCMC draws with the R package RBesT, version 1.6-1 (Section
# 2.4.4). They do not report the settings of the fit. Since version 1.6-0, RBesT
# constrains the shape parameters of the fitted beta densities to be greater
# than 1 by default (constrain_gt1 = TRUE). With 0 to 2 historical events, the
# first shape parameter of the MAP prior is less than 1, and the constrained
# mixture is much closer to zero than the MAP prior, which increases gamma.
# The MCMC draws matter as well: with the default settings of the sampler, the
# draws of the authors' Stan model contain too few values close to zero.
# This script repeats the trials of reproduce_Brock2023_simulation.R (same
# random numbers) with the MAP prior of map_beta() replaced by the constrained
# mixture that is fitted to draws of the authors' Stan model
# (bssd::stan_map_patient_data(), default settings of the sampler). For
# comparison, the column note gives the means with an unconstrained mixture of
# the same draws, with a constrained mixture of independent draws from the MAP
# prior of map_beta(), and with this MAP prior itself. These settings are
# inferred from the agreement of the results; the article does not state them.
#
# Requirements: the R package bssd (version 0.5.2 or later) from CRAN, which
# installs rstan and RBesT.
# Run from the package root:
#   devtools::load_all()            # or library(blindssd)
#   source("inst/reproduce/reproduce_Brock2023_mixture.R")
# With n_cores > 1 the fits run in parallel. n_cores can be set before sourcing
# this script, for example n_cores <- parallel::detectCores() - 2.
# Output: inst/reproduce/results/reproduce_Brock2023_mixture.csv
# Run time: about 30 minutes on one core, depending on the version of RBesT.
#
# The mixtures are fitted by RBesT::automixfit() with its default settings (one
# to four components, AIC with the penalty 6) to 4000 draws, the number of the
# draws in the paper (four chains of 1000). The tolerance is that of
# reproduce_Brock2023.R.

if (!requireNamespace("bssd", quietly = TRUE) ||
      utils::packageVersion("bssd") < "0.5.2") {
  stop("The package bssd (version 0.5.2 or later) from CRAN is needed: ",
       "install.packages(\"bssd\").")
}
source("inst/reproduce/judge.R")
explained <- read_explained()
if (!exists("n_cores")) n_cores <- 1L
sim_file <- "inst/reproduce/results/Brock2023_simulation.rds"
if (!file.exists(sim_file)) {
  stop("Run inst/reproduce/reproduce_Brock2023_simulation.R first.")
}
sim <- readRDS(sim_file)
design <- sim$design
rows_sel <- which(design$rate == "Rare" & design$N == 120)
sizes <- rep(40, 3)
hist_years <- c(0.5, 1, 1.5)
mult <- list(None = c(1, 1, 1), High = c(0.5, 1, 1.5))
n_draws <- 4000

# published means of Table 3 for N = 120: rows in the order n (50, 100, 200,
# 1000), HR (1, 2); the published standard errors are 0.01
pub <- list(None = c(0.55, 0.65, 0.56, 0.69, 0.57, 0.70, 0.59, 0.73),
            High = c(0.51, 0.62, 0.52, 0.66, 0.53, 0.67, 0.55, 0.70))

# numbers of events of the trials; the calls to the random number generator
# are those of run_setting() in reproduce_Brock2023_simulation.R
trials_of <- function(i) {
  set.seed(20231124L + i)
  lam_h <- 0.02 * mult[[design$het[i]]]
  t(vapply(seq_len(sim$n_rep), function(s) {
    hist_events <- rbinom(length(sizes), sizes, 1 - exp(-lam_h * hist_years))
    drug <- rbinom(design$n[i], 1, 0.75)
    p <- 1 - exp(-ifelse(drug == 1, design$hr[i] * 0.02, 0.02))
    c(hist_events, sum(rbinom(design$n[i], 1, p)))
  }, numeric(length(sizes) + 1L)))
}
trials <- do.call(rbind, lapply(rows_sel, function(i) {
  data.frame(setting = i, n = design$n[i], trials_of(i))
}))
names(trials)[3:6] <- c("e1", "e2", "e3", "y")
trials$history <- paste(trials$e1, trials$e2, trials$e3, sep = "_")
histories <- sort(unique(trials$history))

# gamma for a mixture prior of the control probability by a sum over a grid of
# logit(pi). Some components of the fitted mixtures have shape parameters up to
# 1e200, for which the Gauss-Legendre rule of mapbern_post() is not made; the
# distribution function gives the prior probability of each cell of the grid
# also for them. Components with a sum of the shape parameters above 1e12 are
# taken as points at their means, because pbeta() fails for larger values.
edges <- c(-Inf, seq(-36, -10, by = 0.5), seq(-9.95, 2, by = 0.05),
           seq(2.5, 12, by = 0.5), Inf)
n_cell <- length(edges) - 1L
node <- plogis(c(edges[2L], (edges[2:(n_cell - 1L)] + edges[3:n_cell]) / 2,
                 edges[n_cell]))
cell_prob <- function(w, shape1, shape2) {
  point <- shape1 + shape2 > 1e12
  center <- shape1 / (shape1 + shape2)
  cdf <- vapply(plogis(edges), function(x) {
    p <- as.numeric(x >= center)
    p[!point] <- pbeta(x, shape1[!point], shape2[!point])
    sum(w * p)
  }, numeric(1))
  diff(cdf) / sum(w)
}
prob_d <- cell_prob(1, 1 / 3, 1 / 3)
prob_ae <- outer(node, node, function(pc, pd) 0.25 * pc + 0.75 * pd)
gamma_grid <- function(prob_c, y, n) {
  log_lik <- y * log(prob_ae) + (n - y) * log1p(-prob_ae)
  joint <- exp(log_lik - max(log_lik)) * outer(prob_c, prob_d)
  (sum(joint[upper.tri(joint)]) + sum(diag(joint)) / 2) / sum(joint)
}

# subject-level data of the historical data set j
history_data <- function(j) {
  events <- as.numeric(strsplit(histories[j], "_")[[1L]])
  list(y = unlist(Map(function(e, m) rep(1:0, c(e, m - e)), events, sizes)),
       t = rep(hist_years, sizes), study = rep(seq_along(sizes), sizes))
}

# MAP prior of each historical data set (cell probabilities) and independent
# draws from it
t0 <- proc.time()[["elapsed"]]
map_exact <- vector("list", length(histories))
draws <- vector("list", length(histories))
for (j in seq_along(histories)) {
  h <- history_data(j)
  map <- map_beta(y = h$y, t = h$t, study = h$study,
                  control = list(check = FALSE))
  map_exact[[j]] <- cell_prob(map$w, map$shape1, map$shape2)
  set.seed(20231124L + j)
  comp <- sample.int(nrow(map), n_draws, replace = TRUE, prob = map$w)
  draws[[j]] <- rbeta(n_draws, map$shape1[comp], map$shape2[comp])
}

# draws of the authors' Stan model for the historical data set j. With few
# events, the default settings give divergent transitions, about which rstan
# warns.
stan_draws <- function(j) {
  h <- history_data(j)
  fit <- suppressWarnings(bssd::stan_map_patient_data(
    y = h$y, trial = h$study, time = h$t, a_alpha = 1 / 3, a_beta = 1 / 3,
    b_alpha = 5, b_beta = 5, chains = 4, cores = 1, seed = j, refresh = 0))
  as.numeric(rstan::extract(fit$fit, "pi_star")[["pi_star"]])
}

# gamma for the distinct data sets of the ongoing study with historical data
# set j: the MAP prior, the constrained and the unconstrained mixture of the
# draws of the Stan model, and the constrained mixture of the independent draws
fit_history <- function(j) {
  set.seed(20231124L + j)
  fit <- function(x, gt1) {
    mix <- unclass(suppressWarnings(suppressMessages(
      RBesT::automixfit(x, type = "beta", constrain_gt1 = gt1))))
    cell_prob(mix[1L, ], mix[2L, ], mix[3L, ])
  }
  x <- stan_draws(j)
  prob_c <- list(exact = map_exact[[j]], constrained = fit(x, TRUE),
                 unconstrained = fit(x, FALSE),
                 constrained_map = fit(draws[[j]], TRUE))
  dat <- unique(trials[trials$history == histories[j], c("history", "n", "y")])
  for (prior in names(prob_c)) {
    dat[[prior]] <- mapply(gamma_grid, y = dat$y, n = dat$n,
                           MoreArgs = list(prob_c = prob_c[[prior]]))
  }
  dat
}
gam <- if (n_cores > 1L) {
  cl <- parallel::makeCluster(n_cores)
  parallel::clusterExport(cl, c("trials", "histories", "map_exact", "draws",
                                "edges", "cell_prob", "prob_d", "prob_ae",
                                "gamma_grid", "sizes", "hist_years",
                                "history_data", "stan_draws"))
  res_par <- parallel::parLapplyLB(cl, seq_along(histories), fit_history)
  parallel::stopCluster(cl)
  res_par
} else {
  lapply(seq_along(histories), fit_history)
}
gam <- do.call(rbind, gam)
if (anyNA(gam)) {
  stop("The posterior probability could not be computed for some trials.")
}
cat(sprintf("%d historical data sets done (%.0f s)\n", length(histories),
            proc.time()[["elapsed"]] - t0))
hit <- match(paste(trials$history, trials$n, trials$y),
             paste(gam$history, gam$n, gam$y))
for (prior in c("exact", "constrained", "unconstrained", "constrained_map")) {
  trials[[prior]] <- gam[[prior]][hit]
}
# with the MAP prior, the sum over the grid must give the results of
# mapbern_post() for the same trials
d <- tapply(trials$exact, trials$setting, mean)[as.character(rows_sel)] -
  design$mean_gamma[rows_sel]
cat(sprintf(paste("Largest difference between the grid and mapbern_post() in",
                  "the means with the MAP prior: %.4f\n"), max(abs(d))))
if (max(abs(d)) > 0.002) {
  stop("The grid does not reproduce the results of mapbern_post().")
}

rows <- lapply(rows_sel, function(i) {
  g <- trials[trials$setting == i, ]
  het <- design$het[i]
  j <- which(rows_sel[design$het[rows_sel] == het] == i)
  se <- stats::sd(g$constrained) / sqrt(nrow(g))
  data.frame(
    id = sprintf("B_R_%s_N120_n%d_HR%d_RBEST", substr(het, 1, 1), design$n[i],
                 design$hr[i]),
    source = "Table 3",
    quantity = sprintf(paste("mean gamma with the constrained mixture of",
                             "draws of the authors' Stan model, rare events,",
                             "%s heterogeneity, N = 120, n = %d, HR = %d"),
                       tolower(het), design$n[i], design$hr[i]),
    published = pub[[het]][j], reproduced = mean(g$constrained),
    tolerance = 0.005 + 3 * sqrt(0.01^2 + se^2),
    note = sprintf(paste("unconstrained mixture %.3f; constrained mixture of",
                         "independent draws %.3f; MAP prior of map_beta()",
                         "%.3f; bssd %s, RBesT %s"),
                   mean(g$unconstrained), mean(g$constrained_map),
                   design$mean_gamma[i], utils::packageVersion("bssd"),
                   utils::packageVersion("RBesT")),
    stringsAsFactors = FALSE)
})

tab <- judge(do.call(rbind, rows), explained)
print_counts(tab, "reproduce_Brock2023_mixture")
dir.create("inst/reproduce/results", showWarnings = FALSE, recursive = TRUE)
utils::write.csv(tab, "inst/reproduce/results/reproduce_Brock2023_mixture.csv",
                 row.names = FALSE)
# the results are saved first so that a failed self-check can be inspected
self_check(tab)
