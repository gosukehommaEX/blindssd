# Expected values: inst/validation/python/ref_sequential.py (cases C1 to C4,
# scipy.integrate.quad over the control parameter with break points at
# quantiles of its distribution).

test_that("rr_cdf() matches ref_sequential.py", {
  expect_equal(rr_cdf(c(0.5, 1, 2, 4), c(2.5, 5.14), c(52, 348)),
               c(0.022603547298528946, 0.10367105190733435,
                 0.37880417212974538, 0.85646183007204202),
               tolerance = 1e-8)
  expect_equal(rr_cdf(c(0.5, 1, 2, 4), c(13, 87), c(52, 348)),
               c(0.01672703008298566, 0.51971141241897845,
                 0.99588728577487706, 0.99999998625459063),
               tolerance = 1e-8)
  # shape parameters below 1
  expect_equal(rr_cdf(c(1, 3, 10), c(0.5, 0.5), c(0.5, 20)),
               c(0.080475093626263372, 0.14209826904712847,
                 0.28208713091515941),
               tolerance = 1e-8)
  expect_equal(rr_cdf(c(0.5, 1, 2, 4), c(3.03, 10.5), c(59.2, 455.4),
                      likelihood = "poisson"),
               c(0.031334777877653312, 0.15495492627675711,
                 0.50249468757245597, 0.89628516580367634),
               tolerance = 1e-10)
})

test_that("the two tails of rr_cdf() add up to 1", {
  r <- c(0, 0.5, 1, 3)
  lo <- rr_cdf(r, c(2, 5), c(10, 90))
  up <- rr_cdf(r, c(2, 5), c(10, 90), lower.tail = FALSE)
  expect_equal(lo + up, rep(1, 4), tolerance = 1e-9)
  expect_identical(lo[1L], 0)
  # the upper tail keeps its relative accuracy where it is small
  up4 <- rr_cdf(4, c(13, 87), c(52, 348), lower.tail = FALSE)
  expect_equal(up4, 1 - 0.99999998625459063, tolerance = 1e-5)
  r <- c(0.5, 2)
  expect_equal(rr_cdf(r, c(3.03, 10.5), c(59.2, 455.4), "poisson",
                      lower.tail = FALSE),
               pbeta(10.5 * r / (10.5 * r + 455.4), 3.03, 59.2,
                     lower.tail = FALSE))
})

test_that("rr_cdf() checks its arguments", {
  expect_error(rr_cdf(-1, c(1, 1), c(1, 1)), "'r'")
  expect_error(rr_cdf(1, 1, c(1, 1)), "'prior_d'")
  expect_error(rr_cdf(1, c(1, 1), c(1, 1), lower.tail = NA), "lower.tail")
})
