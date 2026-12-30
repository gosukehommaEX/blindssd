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
