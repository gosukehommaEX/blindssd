test_that("print.blindssd_sim() shows the summary of the simulation", {
  oc <- small_sim()
  out <- capture.output(res <- print(oc))
  expect_identical(res, oc)
  expect_match(out[1L], "10 simulated trials")
  expect_match(out[1L], "posterior probability > 0.95")
  expect_match(out[1L], "seed 1")
  expect_true(any(grepl("prob_signal", out)))
  expect_true(any(grepl("BDRIBS2", out)))
  expect_false(any(grepl("n_failed", out)))
  expect_match(out[length(out)], "True cumulative incidence at t_star = 52")
  expect_match(out[length(out)], "placebo 0.1, study drug 0.3")
})

test_that("print.blindssd_sim() describes the rules without a probability", {
  design <- list(n = 60, k = 1, accrual = 0, follow_up = 52,
                 par_p = -log(0.9) / 52, par_d = -log(0.7) / 52)
  pr <- list(bppt = list(prior = c(1, 9), crit = 0.1),
             sprt = list(rate0 = 0.1, rate1 = 0.2),
             maxsprt = list(rate0 = 0.1, llr_crit = 2.2))
  oc <- sim_oc(5, design, models = c("BPPT", "SPRT", "MAXSPRT"),
               priors = pr, seed = 1)
  out <- capture.output(print(oc))
  expect_match(out[1L], "posterior probability > 0.95")
  expect_identical(out[2L], paste("SPRT and MAXSPRT: signal if the log",
                                  "likelihood ratio is at least its critical",
                                  "value"))
  expect_true(any(grepl("mean_prob", out)))
  oc <- sim_oc(5, design, models = "SPRT", priors = pr, seed = 1)
  out <- capture.output(print(oc))
  expect_match(out[1L], "log likelihood ratio at least its critical value")
  expect_match(out[1L], "seed 1")
  expect_false(any(grepl("posterior|mean_prob", out)))
})
