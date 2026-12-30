# Expected values: inst/validation/python/ref_sprt.py (cases M1 to M8: the
# distribution of the largest log likelihood ratio of a trial under rate0,
# without stopping at a signal). M1 is an example of the documentation of
# the R package Sequential, which gives the probability 0.04775995.

test_that("maxsprt_boundary() matches ref_sprt.py for the binomial", {
  b <- maxsprt_boundary(n = seq(5, 25, by = 5), rate0 = 1 / 4.5)
  expect_s3_class(b, "blindssd_boundary")
  expect_identical(names(b), c("n", "y_crit", "llr", "llr_below"))
  expect_identical(attr(b, "method"), "MaxSPRT")
  expect_equal(b$y_crit, c(4, 6, 7, 9, 11))
  expect_equal(attr(b, "llr_crit"), 2.175207564, tolerance = 1e-9)
  expect_equal(attr(b, "prob_null"), 0.04775995282, tolerance = 1e-9)
  b <- maxsprt_boundary(n = seq(40, 400, by = 40), rate0 = 0.05)
  expect_equal(b$y_crit, c(6, 10, 13, 15, 18, 21, 23, 26, 28, 31))
  expect_equal(attr(b, "llr_crit"), 2.518962039, tolerance = 1e-9)
  expect_equal(attr(b, "prob_null"), 0.04797704745, tolerance = 1e-9)
  # a smallest number of events, and analyses without a possible signal
  b <- maxsprt_boundary(n = c(2, 4, 40, 80), rate0 = 0.10, alpha = 0.025,
                        min_events = 5)
  expect_equal(b$y_crit, c(NA, NA, 9, 15))
  expect_equal(attr(b, "llr_crit"), 2.662888193, tolerance = 1e-9)
  expect_equal(attr(b, "prob_null"), 0.02341825330, tolerance = 1e-9)
})

test_that("maxsprt_boundary() matches ref_sprt.py for the Poisson", {
  b <- maxsprt_boundary(exposure = c(12.59, 27.58, 79.68, 213.5, 266.6),
                        rate0 = 0.0045)
  expect_identical(names(b)[1L], "exposure")
  expect_equal(b$y_crit, c(2, 2, 3, 4, 4))
  expect_equal(attr(b, "llr_crit"), 2.016591342, tolerance = 1e-9)
  expect_equal(attr(b, "prob_null"), 0.04032989635, tolerance = 1e-9)
  b <- maxsprt_boundary(exposure = seq(50, 500, by = 50), rate0 = 0.01,
                        min_events = 4)
  expect_equal(b$y_crit, c(4, 4, 5, 6, 7, 8, 9, 10, 11, 11))
  expect_equal(attr(b, "prob_null"), 0.04775124614, tolerance = 1e-9)
})

test_that("the critical value is the smallest one that keeps alpha", {
  cases <- list(list(n = seq(40, 400, by = 40), rate0 = 0.05),
                list(n = 1:100, rate0 = 0.2, alpha = 0.1),
                list(exposure = seq(50, 500, by = 50), rate0 = 0.01,
                     alpha = 0.025))
  for (cs in cases) {
    alpha <- if (is.null(cs$alpha)) 0.05 else cs$alpha
    b <- do.call(maxsprt_boundary, cs)
    crit <- attr(b, "llr_crit")
    s <- !is.na(b$y_crit)
    expect_true(all(b$llr[s] >= crit - 1e-9))
    expect_true(all(b$llr_below[s] < crit))
    expect_true(attr(b, "prob_null") <= alpha)
    # the critical value is attained at an analysis
    expect_lt(min(abs(b$llr[s] - crit)), 1e-9)
    # the next smaller value that a count can attain
    cs$alpha <- NULL
    lower <- do.call(maxsprt_boundary,
                     c(cs, list(llr_crit = max(b$llr_below[s]))))
    expect_true(attr(lower, "prob_null") > alpha)
    # the probability is the one of bppt_oc()
    expect_equal(bppt_oc(b, cs$rate0, cs$rate0,
                         allocation = "random")$summary$prob,
                 attr(b, "prob_null"))
  }
})

test_that("maxsprt_boundary() uses a given critical value", {
  b <- maxsprt_boundary(n = seq(40, 400, by = 40), rate0 = 0.05,
                        llr_crit = 2.4)
  expect_equal(attr(b, "llr_crit"), 2.4)
  expect_true(all(b$llr >= 2.4 & b$llr_below < 2.4))
  # one analysis
  b <- maxsprt_boundary(n = 100, rate0 = 0.05)
  expect_equal(attr(b, "prob_null"),
               pbinom(b$y_crit - 1, 100, 0.05, lower.tail = FALSE))
  expect_true(pbinom(b$y_crit - 2, 100, 0.05, lower.tail = FALSE) > 0.05)
})

test_that("maxsprt_boundary() checks its arguments", {
  expect_error(maxsprt_boundary(rate0 = 0.1), "exactly one")
  expect_error(maxsprt_boundary(n = c(20, 10), rate0 = 0.1), "increasing")
  expect_error(maxsprt_boundary(exposure = c(5, 5), rate0 = 0.1),
               "increasing")
  expect_error(maxsprt_boundary(n = 10, rate0 = 1), "'rate0'")
  expect_error(maxsprt_boundary(n = 10, rate0 = 0.1, alpha = 1), "'alpha'")
  expect_error(maxsprt_boundary(n = 10, rate0 = 0.1, min_events = 0),
               "'min_events'")
  expect_error(maxsprt_boundary(n = 10, rate0 = 0.1, llr_crit = -1),
               "'llr_crit'")
  # no rule keeps alpha: one of one subject has the probability 0.1
  expect_error(maxsprt_boundary(n = 1, rate0 = 0.1), "No critical value")
  expect_error(maxsprt_boundary(n = 5, rate0 = 0.1, min_events = 6),
               "No critical value")
})
