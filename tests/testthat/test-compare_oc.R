test_that("compare_oc() applies sim_oc() to each scenario with the same seed", {
  cmp <- small_compare()
  expect_s3_class(cmp, "blindssd_compare")
  expect_identical(cmp$scenarios, c("null", "harm"))
  expect_identical(names(cmp$summary)[1:4],
                   c("scenario", "look", "analysis_time", "model"))
  design <- list(n = 60, k = 1, accrual = 0, follow_up = 52,
                 analysis_time = c(26, 52), dist = "exponential",
                 par_p = -log(0.9) / 52, par_d = -log(0.7) / 52)
  one <- sim_oc(20, design, models = c("BDRIBS1", "BDRIBS2"),
                priors = list(bdribs = list(lambda_hp = -log(0.9) / 52,
                                            pt_hp = 2000)),
                seed = 11, keep = TRUE)
  s <- cmp$summary[cmp$summary$scenario == "harm", ]
  expect_equal(s$prob_signal, one$summary$prob_signal)
  expect_equal(s$mean_prob, one$summary$mean_prob)
  # analysis of the first signal of each trial, from the trial results
  r <- one$results[one$results$model == "BDRIBS1", ]
  first <- tapply(r$signal, r$sim, function(v) {
    if (any(v, na.rm = TRUE)) which(v)[1L] else 0L
  })
  f <- cmp$first[cmp$first$scenario == "harm" &
                   cmp$first$model == "BDRIBS1", ]
  expect_equal(f$prob_first, c(mean(first == 1), mean(first == 2)))
  expect_equal(f$prob_cum[2L], mean(first > 0))
  a <- cmp$any[cmp$any$scenario == "harm" & cmp$any$model == "BDRIBS1", ]
  expect_equal(a$prob_any, mean(first > 0))
  expect_equal(a$se, sqrt(a$prob_any * (1 - a$prob_any) / 20))
})

test_that("compare_oc() compares the rules without a posterior probability", {
  design <- list(n = 100, k = 1, accrual = 0, follow_up = 52,
                 analysis_time = c(26, 52), par_p = -log(0.9) / 52,
                 par_d = -log(0.9) / 52)
  pr <- list(bppt = list(prior = c(1, 9), crit = 0.1),
             sprt = list(rate0 = 0.1, rate1 = 0.2),
             maxsprt = list(rate0 = 0.1, llr_crit = 2.2))
  cmp <- compare_oc(40, design, list(null = list(),
                                     harm = list(par_d = -log(0.7) / 52)),
                    models = c("BPPT", "SPRT", "MAXSPRT"), priors = pr,
                    seed = 5)
  one <- sim_oc(40, utils::modifyList(design, list(par_d = -log(0.7) / 52)),
                models = c("SPRT", "MAXSPRT"), priors = pr, seed = 5,
                keep = TRUE)$results
  for (m in c("SPRT", "MAXSPRT")) {
    r <- one[one$model == m, ]
    p <- mean(tapply(r$signal, r$sim, any))
    expect_true(p > 0 && p < 1)
    expect_equal(cmp$any$prob_any[cmp$any$scenario == "harm" &
                                    cmp$any$model == m], p)
  }
})

test_that("compare_oc() names unnamed scenarios and gives the truth", {
  design <- list(n = 40, k = 1, accrual = 0, follow_up = 52,
                 dist = "exponential", par_p = -log(0.9) / 52,
                 par_d = -log(0.9) / 52)
  cmp <- compare_oc(5, design, list(list(), list(par_d = -log(0.8) / 52)),
                    models = "BDRIBS1",
                    priors = list(bdribs = list(lambda_hp = -log(0.9) / 52,
                                                pt_hp = 2000)),
                    t_star = 52, seed = 3)
  expect_identical(cmp$scenarios, c("scenario1", "scenario2"))
  expect_equal(cmp$truth$placebo, c(0.1, 0.1))
  expect_equal(cmp$truth$drug, c(0.1, 0.2))
  expect_identical(cmp$seed, 3)
})

test_that("compare_oc() checks its arguments", {
  design <- list(n = 40, k = 1, accrual = 0, follow_up = 52,
                 dist = "exponential", par_p = 0.002, par_d = 0.002)
  pr <- list(bdribs = list(lambda_hp = 0.002, pt_hp = 2000))
  expect_error(compare_oc(5, design, list(par_d = 0.003), models = "BDRIBS1",
                          priors = pr), "'scenarios'")
  expect_error(compare_oc(5, design, list(a = list(), a = list()),
                          models = "BDRIBS1", priors = pr), "different")
  expect_error(compare_oc(5, design, list(list()), models = "BDRIBS1",
                          priors = pr, n_cores = 0), "'n_cores'")
  expect_error(compare_oc(5, "design", list(list()), models = "BDRIBS1",
                          priors = pr), "'design'")
})

test_that("compare_oc() counts the first signal of each trial", {
  # with a low cutoff many trials have a signal at both analyses
  design <- list(n = 60, k = 1, accrual = 0, follow_up = 52,
                 analysis_time = c(26, 52), par_p = -log(0.9) / 52,
                 par_d = -log(0.7) / 52)
  pr <- list(bdribs = list(lambda_hp = -log(0.9) / 52, pt_hp = 2000))
  cmp <- compare_oc(40, design, list(harm = list()), models = "BDRIBS1",
                    priors = pr, cutoff = 0.5, seed = 4)
  r <- sim_oc(40, design, models = "BDRIBS1", priors = pr, cutoff = 0.5,
              seed = 4, keep = TRUE)$results
  s1 <- r$signal[r$look == 1]
  s2 <- r$signal[r$look == 2]
  expect_true(sum(s1 & s2) >= 5L)
  expect_true(sum(!s1 & s2) >= 1L)
  expect_equal(cmp$first$prob_first, c(mean(s1), mean(!s1 & s2)))
  expect_equal(cmp$first$prob_cum, c(mean(s1), mean(s1 | s2)))
})

test_that("compare_oc() gives the same results with two workers", {
  design <- list(n = 40, k = 1, accrual = 0, follow_up = 52,
                 par_p = -log(0.9) / 52, par_d = -log(0.9) / 52)
  sc <- list(null = list(), harm = list(par_d = -log(0.7) / 52))
  pr <- list(bdribs = list(lambda_hp = -log(0.9) / 52, pt_hp = 2000))
  run <- function(n_cores) {
    compare_oc(5, design, sc, models = "BDRIBS1", priors = pr, seed = 3,
               n_cores = n_cores)
  }
  # the workers load the installed package: when the tests run on the source
  # code and another version (or none) is installed, compare_oc() stops
  installed <- suppressWarnings(
    utils::packageDescription("blindssd", lib.loc = .libPaths(),
                              fields = "Version"))
  running <- unname(getNamespaceVersion("blindssd"))
  if (identical(as.character(installed), as.character(running))) {
    expect_identical(run(2), run(1))
  } else {
    expect_error(run(2), "same version")
  }
})

test_that("compare_oc() checks each scenario before the simulation", {
  design <- list(n = 40, k = 1, accrual = 0, follow_up = 52,
                 par_p = 0.002, par_d = 0.002)
  pr <- list(bdribs = list(lambda_hp = 0.002, pt_hp = 2000))
  expect_error(compare_oc(5, design, list(a = list(), b = list(par = 0.003)),
                          models = "BDRIBS1", priors = pr),
               "Unknown element\\(s\\) in 'design': par")
  # no random number is drawn before the error, so that the first scenario
  # has not been simulated
  set.seed(1)
  u <- stats::runif(1)
  set.seed(1)
  expect_error(compare_oc(5, design, list(a = list(), b = list(par = 0.003)),
                          models = "BDRIBS1", priors = pr), "Unknown")
  expect_identical(stats::runif(1), u)
  expect_error(compare_oc(5, design, list(a = list()), models = "BDRIBS1"),
               "'priors'")
})
