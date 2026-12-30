# Expected values: differences of the log probabilities of scipy.stats
# (inst/validation/python/ref_sprt.py).

test_that("count_llr() gives the log likelihood ratio of two rates", {
  # cases S5 (binomial) and S3 (Poisson)
  expect_equal(count_llr(c(10, 32), c(40, 400), 0.05, 0.075),
               c(3.2546037, 3.1609685), tolerance = 1e-7)
  expect_equal(count_llr(c(5, 7), c(10, 300), 0.0045, 0.009,
                         binomial = FALSE),
               c(3.4207359, 3.5020303), tolerance = 1e-7)
  # difference of the log probabilities
  y <- 0:20
  expect_equal(count_llr(y, 20, 0.1, 0.3),
               dbinom(y, 20, 0.3, log = TRUE) - dbinom(y, 20, 0.1, log = TRUE))
  expect_equal(count_llr(y, 25, 0.2, 0.5, binomial = FALSE),
               dpois(y, 12.5, log = TRUE) - dpois(y, 5, log = TRUE))
})

test_that("count_llr() without rate1 gives the maximized ratio", {
  # cases M3 (binomial) and M8 (Poisson)
  expect_equal(count_llr(c(6, 28), c(40, 360), 0.05),
               c(2.8100019, 2.5189620), tolerance = 1e-7)
  expect_equal(count_llr(c(4, 9), c(50, 350), 0.01, binomial = FALSE),
               c(4.8177662, 3.0001545), tolerance = 1e-7)
  y <- 0:20
  expect_equal(count_llr(y, 20, 0.1),
               ifelse(y > 2, dbinom(y, 20, y / 20, log = TRUE) -
                        dbinom(y, 20, 0.1, log = TRUE), 0))
  expect_equal(count_llr(y, 25, 0.2, binomial = FALSE),
               ifelse(y > 5, dpois(y, y, log = TRUE) -
                        dpois(y, 5, log = TRUE), 0))
})
