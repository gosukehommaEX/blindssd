# Expected values: inst/validation/python/ref_sprt.py (cases S1, S3, S4 and
# S5: every count evaluated from 0 upwards with the log probabilities of
# scipy.stats).

test_that("sprt_boundary() matches the counts of ref_sprt.py", {
  b <- sprt_boundary(n = c(256, 426, 837, 1435, 1464), rate0 = 0.0022,
                     rate1 = 0.0044)
  expect_s3_class(b, "blindssd_boundary")
  expect_identical(names(b), c("n", "y_crit", "llr", "llr_below"))
  expect_equal(b$y_crit, c(5, 6, 7, 9, 9))
  expect_identical(attr(b, "method"), "SPRT")
  expect_equal(attr(b, "llr_crit"), log(18))
  b <- sprt_boundary(n = seq(40, 400, by = 40), rate0 = 0.05, rate1 = 0.075)
  expect_equal(b$y_crit, c(10, 12, 15, 17, 20, 22, 24, 27, 29, 32))
  expect_equal(b$llr[c(1, 10)], c(3.2546037, 3.1609685), tolerance = 1e-7)
  b <- sprt_boundary(exposure = seq(10, 300, by = 10), rate0 = 0.0045,
                     rate1 = 0.009)
  expect_identical(names(b)[1L], "exposure")
  expect_equal(b$y_crit, rep(5:7, c(12, 16, 2)))
})

test_that("the log likelihood ratios bracket the critical value", {
  b <- sprt_boundary(n = seq(20, 198, by = 2), rate0 = 0.10, rate1 = 0.14,
                     llr_crit = log(2.7))
  expect_equal(attr(b, "llr_crit"), log(2.7))
  expect_true(all(b$llr >= log(2.7)))
  expect_true(all(b$llr_below < log(2.7)))
  expect_equal(b$llr, dbinom(b$y_crit, b$n, 0.14, log = TRUE) -
                 dbinom(b$y_crit, b$n, 0.10, log = TRUE))
  expect_equal(b$llr_below, dbinom(b$y_crit - 1, b$n, 0.14, log = TRUE) -
                 dbinom(b$y_crit - 1, b$n, 0.10, log = TRUE))
})

test_that("the probability of a signal is at most alpha / (1 - beta)", {
  b <- sprt_boundary(n = 1:300, rate0 = 0.1, rate1 = 0.2, alpha = 0.05,
                     beta = 0.2)
  p <- bppt_oc(b, 0.1, 0.1, allocation = "random")$summary$prob
  expect_true(p > 0.03 && p <= 0.05 / 0.8)
  b <- sprt_boundary(exposure = 1:300, rate0 = 0.1, rate1 = 0.2)
  p <- bppt_oc(b, 0.1, 0.1)$summary$prob
  expect_true(p > 0.03 && p <= 0.05 / 0.9)
})

test_that("sprt_boundary() gives NA when no count gives a signal", {
  b <- sprt_boundary(n = 1:3, rate0 = 0.05, rate1 = 0.21, beta = 0.2)
  expect_equal(b$y_crit, c(NA, 2, 3))
  expect_equal(b$llr[1L], log(0.21 / 0.05))
  expect_true(is.na(b$llr_below[1L]))
})

test_that("a count whose ratio equals the critical value gives a signal", {
  crit <- dbinom(12, 50, 0.2, log = TRUE) - dbinom(12, 50, 0.1, log = TRUE)
  b <- sprt_boundary(n = 50, rate0 = 0.1, rate1 = 0.2, llr_crit = crit)
  expect_identical(b$y_crit, 12)
})

test_that("sprt_boundary() checks its arguments", {
  expect_error(sprt_boundary(rate0 = 0.1, rate1 = 0.2), "exactly one")
  expect_error(sprt_boundary(n = 10, exposure = 10, rate0 = 0.1, rate1 = 0.2),
               "exactly one")
  expect_error(sprt_boundary(n = 2.5, rate0 = 0.1, rate1 = 0.2), "'n'")
  expect_error(sprt_boundary(n = 10, rate0 = 0, rate1 = 0.2), "'rate0'")
  expect_error(sprt_boundary(n = 10, rate0 = 0.2, rate1 = 0.2), "'rate1'")
  expect_error(sprt_boundary(n = 10, rate0 = 0.2, rate1 = 1), "'rate1'")
  expect_error(sprt_boundary(n = 10, rate0 = 0.1, rate1 = 0.2, alpha = 0),
               "'alpha'")
  expect_error(sprt_boundary(n = 10, rate0 = 0.1, rate1 = 0.2, alpha = 0.5,
                             beta = 0.5), "'beta'")
  expect_error(sprt_boundary(n = 10, rate0 = 0.1, rate1 = 0.2, llr_crit = 0),
               "'llr_crit'")
})
