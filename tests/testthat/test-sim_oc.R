test_that("sim_oc returns summaries for each analysis and model", {
  design <- list(n = 60, k = 1, accrual = 0, follow_up = 52,
                 analysis_time = c(26, 52), par_p = -log(0.9) / 52,
                 par_d = -log(0.7) / 52)
  pr <- list(bdribs = list(lambda_hp = -log(0.9) / 52, pt_hp = 2000))
  oc <- sim_oc(10, design, models = c("BDRIBS1", "BDRIBS2", "EXP_BERN"),
               priors = pr, t_star = 52, seed = 1, keep = TRUE)
  s <- oc$summary
  expect_identical(nrow(s), 6L)
  expect_identical(s$model, rep(c("BDRIBS1", "BDRIBS2", "EXP_BERN"), 2))
  expect_identical(s$look, rep(1:2, each = 3))
  expect_true(all(s$n_ok == 10L & s$n_failed == 0L))
  expect_true(all(s$prob_signal >= 0 & s$prob_signal <= 1))
  expect_equal(s$mean_n, rep(60, 6))
  # the observed difference uses the true groups and is the same for all
  # models at an analysis
  r0 <- oc$results
  expect_equal(s$mean_observed_difference[1:3],
               rep(mean(r0$observed_difference[r0$look == 1 &
                                                  r0$model == "BDRIBS1"]), 3))
  expect_true(abs(s$mean_observed_difference[6] - 0.2) < 0.15)
  expect_equal(oc$truth, c(placebo = 0.1, drug = 0.3, difference = 0.2))
  r <- oc$results
  expect_identical(nrow(r), 60L)
  # with the same events, the smaller exposure of BDRIBS2 gives a larger
  # posterior probability of r > 1
  expect_true(all(r$prob[r$model == "BDRIBS2"] >=
                    r$prob[r$model == "BDRIBS1"] - 1e-12))
  oc2 <- sim_oc(10, design, models = c("BDRIBS1", "BDRIBS2", "EXP_BERN"),
                priors = pr, t_star = 52, seed = 1)
  # standard error of a proportion estimated from n_ok trials
  p <- s$prob_signal
  expect_true(any(p > 0 & p < 1))
  expect_equal(s$se, sqrt(p * (1 - p) / 10))
  expect_identical(oc2$summary, oc$summary)
  expect_null(oc2$results)
})

test_that("sim_oc runs LL_BERN and checks its input", {
  design <- list(n = 40, k = 1, accrual = 0, follow_up = 104,
                 dist = "loglogistic", par_p = c(6, 0.8),
                 par_d = c(5.3, 0.8))
  pr <- list(llbern = list(mu_hp = 6, sigma_hp = 0.8, pt_hp = 200))
  oc <- sim_oc(2, design, models = "LL_BERN", priors = pr, t_star = 104,
               seed = 2)
  expect_identical(oc$summary$n_ok, 2L)
  expect_equal(unname(oc$truth["placebo"]), ll_cdf(104, 6, 0.8))
  expect_error(sim_oc(2, design, models = "LL_BERN", priors = pr), "t_star")
  expect_error(sim_oc(2, design, models = "BDRIBS1", priors = pr), "bdribs")
  expect_error(sim_oc(2, design, models = "XYZ", priors = pr), "subset")
  # a prior that cannot be used gives failed fits, with a warning
  bad <- list(bdribs = list(lambda_hp = -0.001, pt_hp = 100))
  expect_warning(sim_oc(2, design, models = "BDRIBS1", priors = bad,
                        seed = 1), "fits failed")
})

test_that("sim_oc runs EXPTIME and MAPBERN", {
  design <- list(n = 60, k = 1, accrual = 0, follow_up = 1,
                 par_p = -log(0.85), par_d = -log(0.7))
  pr <- list(exptime = list(prior_c = c(50, 300), prior_d = c(1, 5)),
             mapbern = list(prior_c = c(15, 85)))
  oc <- sim_oc(3, design, models = c("EXPTIME", "MAPBERN"), priors = pr,
               seed = 3, keep = TRUE)
  expect_identical(oc$summary$model, c("EXPTIME", "MAPBERN"))
  expect_true(all(oc$summary$n_ok == 3L))
  r <- oc$results
  d <- sim_blinded(n = 60, k = 1, accrual = 0, follow_up = 1,
                   par_p = -log(0.85), par_d = -log(0.7))
  expect_true(all(c("event", "follow_up", "time_at_risk") %in% names(d)))
  # the first trial reproduces the direct calls with the same seed
  set.seed(3)
  d1 <- do.call(sim_blinded, design)
  f1 <- exptime_post(d1$event, d1$time_at_risk, k = 1, prior_c = c(50, 300),
                     prior_d = c(1, 5), details = FALSE,
                     control = list(check = FALSE))
  expect_equal(r$prob[r$sim == 1 & r$model == "EXPTIME"], f1$prob,
               tolerance = 1e-12)
  expect_error(sim_oc(2, design, models = "EXPTIME", priors = list()),
               "exptime")
})

test_that("sim_oc runs the models of the pooled count", {
  design <- list(n = 100, k = 2, accrual = 0, follow_up = 52,
                 analysis_time = c(26, 52), par_p = -log(0.9) / 52,
                 par_d = -log(0.8) / 52)
  pr <- list(binbeta = list(prior_c = c(10, 90), prior_d = c(1, 1)),
             canary = list(prior_c = c(10, 90)),
             bppt = list(prior = c(1, 9), crit = 0.1))
  oc <- sim_oc(30, design, models = c("BINBETA", "CANARY", "BPPT"),
               priors = pr, cutoff = 0.8, seed = 7, keep = TRUE)
  expect_identical(oc$summary$model,
                   rep(c("BINBETA", "CANARY", "BPPT"), 2))
  expect_true(all(oc$summary$n_ok == 30L))
  expect_true(all(is.na(oc$summary$mean_ip_difference)))
  # the fits of equal counts are reused within the simulation; each trial
  # agrees with a direct fit to its count
  r <- oc$results
  for (j in which(r$model == "BPPT")[1:5]) {
    expect_equal(r$prob[j], bppt_post(r$n_event[j], n = r$n[j],
                                      prior = c(1, 9), crit = 0.1)$prob)
  }
  for (j in which(r$model == "BINBETA")[1:3]) {
    expect_equal(r$prob[j],
                 binbeta_post(r$n_event[j], r$n[j], k = 2,
                              prior_c = c(10, 90), prior_d = c(1, 1),
                              details = FALSE,
                              control = list(check = FALSE))$prob)
  }
  j <- which(r$model == "CANARY")[1L]
  expect_equal(r$prob[j],
               canary_post(r$n_event[j], r$n[j], k = 2, prior_c = c(10, 90),
                           details = FALSE,
                           control = list(check = FALSE))$prob)
  expect_identical(r$signal, r$prob > 0.8)
  expect_error(sim_oc(2, design, models = "BPPT",
                      priors = list(bppt = list(prior = c(1, 9)))), "crit")
  expect_error(sim_oc(2, design, models = "CANARY", priors = list()),
               "canary")
})

test_that("sim_oc applies the SPRT and the MaxSPRT to the pooled count", {
  design <- list(n = 100, k = 2, accrual = 26, follow_up = 52,
                 analysis_time = c(20, 78), par_p = -log(0.9) / 52,
                 par_d = -log(0.7) / 52)
  pr <- list(bppt = list(prior = c(1, 9), crit = 0.1),
             sprt = list(rate0 = 0.1, rate1 = 0.2, beta = 0.2),
             maxsprt = list(rate0 = 0.1, llr_crit = 2.2, min_events = 3))
  oc <- sim_oc(30, design, models = c("BPPT", "SPRT", "MAXSPRT"),
               priors = pr, seed = 7, keep = TRUE)
  s <- oc$summary
  expect_identical(s$model, rep(c("BPPT", "SPRT", "MAXSPRT"), 2))
  expect_true(all(s$n_ok == 30L & s$n_failed == 0L))
  rule <- s$model != "BPPT"
  expect_identical(is.na(s$mean_prob), rule)
  r <- oc$results
  expect_false(anyNA(r$signal))
  expect_true(all(is.na(r$prob[r$model != "BPPT"])))
  # the numbers of subjects differ between the trials at the first analysis
  x <- r[r$model == "SPRT", ]
  expect_true(length(unique(x$n[x$look == 1])) > 3L)
  llr <- dbinom(x$n_event, x$n, 0.2, log = TRUE) -
    dbinom(x$n_event, x$n, 0.1, log = TRUE)
  expect_identical(x$signal, llr >= log(0.8 / 0.05))
  expect_true(any(x$signal) && !all(x$signal))
  x <- r[r$model == "MAXSPRT", ]
  llr <- dbinom(x$n_event, x$n, x$n_event / x$n, log = TRUE) -
    dbinom(x$n_event, x$n, 0.1, log = TRUE)
  expect_identical(x$signal, x$n_event > 0.1 * x$n & x$n_event >= 3 &
                     llr >= 2.2)
  expect_true(any(x$signal) && !all(x$signal))
  # the results of the other models do not change
  b <- sim_oc(30, design, models = "BPPT", priors = pr, seed = 7,
              keep = TRUE)
  expect_equal(oc$results[r$model == "BPPT", ], b$results,
               ignore_attr = TRUE)
  expect_equal(s[!rule, ], b$summary, ignore_attr = TRUE)
})

test_that("sim_oc checks the settings of the SPRT and the MaxSPRT", {
  design <- list(n = 40, k = 1, accrual = 0, follow_up = 52,
                 par_p = 0.002, par_d = 0.004)
  expect_error(sim_oc(2, design, models = "SPRT", priors = list()), "sprt")
  expect_error(sim_oc(2, design, models = "SPRT",
                      priors = list(sprt = list(rate0 = 0.1))), "rate1")
  expect_error(sim_oc(2, design, models = "MAXSPRT",
                      priors = list(maxsprt = list(rate0 = 0.1))),
               "llr_crit")
  # a rule that cannot be applied is a failed fit, not a missing signal
  bad <- list(sprt = list(rate0 = 0.2, rate1 = 0.1))
  expect_warning(oc <- sim_oc(2, design, models = "SPRT", priors = bad,
                              seed = 1, keep = TRUE), "2 of 2 fits failed")
  expect_identical(oc$summary$n_failed, 2L)
  expect_true(all(is.na(oc$results$signal)))
})

test_that("sim_oc returns an object of class blindssd_sim with its settings", {
  oc <- small_sim(keep = TRUE)
  expect_s3_class(oc, "blindssd_sim")
  expect_identical(names(oc)[1:3], c("summary", "truth", "results"))
  expect_identical(oc$models, c("BDRIBS1", "BDRIBS2"))
  expect_identical(oc$n_sim, 10)
  expect_identical(oc$rr0, 1)
  expect_identical(oc$cutoff, 0.95)
  expect_identical(oc$t_star, 52)
  expect_identical(oc$seed, 1)
  # the settings that are not given are kept as NULL
  design <- list(n = 20, k = 1, accrual = 0, follow_up = 52,
                 par_p = -log(0.9) / 52, par_d = -log(0.9) / 52)
  o2 <- sim_oc(2, design, models = "BDRIBS1",
               priors = list(bdribs = list(lambda_hp = -log(0.9) / 52,
                                           pt_hp = 2000)))
  expect_true(all(c("t_star", "seed") %in% names(o2)))
  expect_null(o2$t_star)
  expect_null(o2$seed)
  expect_null(o2$truth)
})

test_that("sim_oc restores the random number state when a seed is given", {
  design <- list(n = 20, k = 1, accrual = 0, follow_up = 52,
                 analysis_time = 52, par_p = -log(0.9) / 52,
                 par_d = -log(0.8) / 52)
  pr <- list(bdribs = list(lambda_hp = -log(0.9) / 52, pt_hp = 2000))
  set.seed(123)
  before <- get(".Random.seed", envir = globalenv())
  oc1 <- sim_oc(2, design, models = "BDRIBS1", priors = pr, seed = 1)
  expect_identical(get(".Random.seed", envir = globalenv()), before)
  # the seed still determines the results
  oc2 <- sim_oc(2, design, models = "BDRIBS1", priors = pr, seed = 1)
  expect_identical(oc1$summary, oc2$summary)
  # without a seed, the random numbers of the caller are used
  oc3 <- sim_oc(2, design, models = "BDRIBS1", priors = pr)
  expect_false(identical(get(".Random.seed", envir = globalenv()), before))
})

test_that("sim_oc gives a signal only above the cutoff", {
  # no events in two subjects: P(theta > 0.5) = 0.5^3 in every trial
  design <- list(n = 2, accrual = 0, follow_up = 1, par_p = 1e-9,
                 par_d = 1e-9)
  pr <- list(bppt = list(prior = c(1, 1), crit = 0.5))
  at <- function(cutoff) {
    sim_oc(3, design, models = "BPPT", priors = pr, cutoff = cutoff,
           seed = 1)$summary$prob_signal
  }
  p <- bppt_post(0, n = 2, prior = c(1, 1), crit = 0.5)$prob
  expect_equal(p, 0.125)
  expect_identical(at(p), 0)
  expect_identical(at(p - 1e-9), 1)
})

test_that("sim_oc checks n_sim, seed and keep", {
  design <- list(n = 20, accrual = 0, follow_up = 1, par_p = 0.1,
                 par_d = 0.1)
  pr <- list(bppt = list(prior = c(1, 1), crit = 0.5))
  expect_error(sim_oc(0, design, models = "BPPT", priors = pr), "'n_sim'")
  expect_error(sim_oc(2, design, models = "BPPT", priors = pr, seed = "a"),
               "'seed'")
  expect_error(sim_oc(2, design, models = "BPPT", priors = pr, keep = NA),
               "'keep'")
  expect_error(sim_oc(2, design, models = "BPPT"), "'priors'")
})
