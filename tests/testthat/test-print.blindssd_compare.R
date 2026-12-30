test_that("print.blindssd_compare() shows the proportions with a signal", {
  cmp <- small_compare()
  out <- capture.output(res <- print(cmp))
  expect_identical(res, cmp)
  expect_match(out[1L], "20 simulated trials")
  expect_match(out[1L], "seed 11")
  expect_true(any(grepl("look1", out)))
  expect_true(any(grepl("harm", out)))
})

test_that("print.blindssd_compare() describes the rules without a probability", {
  design <- list(n = 60, k = 1, accrual = 0, follow_up = 52,
                 par_p = -log(0.9) / 52, par_d = -log(0.7) / 52)
  pr <- list(bppt = list(prior = c(1, 9), crit = 0.1),
             maxsprt = list(rate0 = 0.1, llr_crit = 2.2))
  cmp <- compare_oc(5, design, list(harm = list()),
                    models = c("BPPT", "MAXSPRT"), priors = pr, seed = 1)
  out <- capture.output(print(cmp))
  expect_match(out[1L], "posterior probability > 0.95")
  expect_identical(out[2L], paste("MAXSPRT: signal if the log likelihood",
                                  "ratio is at least its critical value"))
  cmp <- compare_oc(5, design, list(harm = list()), models = "MAXSPRT",
                    priors = pr, seed = 1)
  out <- capture.output(print(cmp))
  expect_match(out[1L], "log likelihood ratio at least its critical value")
  expect_match(out[1L], "seed 1")
  expect_false(any(grepl("posterior", out)))
})
