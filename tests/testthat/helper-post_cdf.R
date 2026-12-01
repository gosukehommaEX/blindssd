# Checks of the posterior distribution function post_cdf of a result with
# details = TRUE, which plot.blindssd_post() draws. The expected values follow
# from the definition: the grid contains the critical value and the limits
# of the credible interval ci, where the distribution function is 1 - prob
# and (1 - level) / 2 and (1 + level) / 2; it is nondecreasing, and the grid
# extends beyond the interval. tol is the tolerance at the critical value and
# tol_ci at the limits (the limits of some models are refined on another
# grid).
check_post_cdf <- function(fit, ci, tol = 1e-9, tol_ci = 1e-6) {
  pc <- fit$post_cdf
  expect_s3_class(pc, "data.frame")
  expect_named(pc, c("x", "cdf"))
  expect_true(all(diff(pc$x) > 0))
  expect_true(all(diff(pc$cdf) >= 0))
  at <- function(v) pc$cdf[match(v, pc$x)]
  expect_equal(at(fit$rr0), 1 - fit$prob, tolerance = tol)
  # the comparison is not vacuous: a shifted value fails
  expect_failure(expect_equal(at(fit$rr0), 1 - fit$prob + 1e-4,
                              tolerance = tol))
  expect_equal(at(ci[["lower"]]), (1 - fit$level) / 2, tolerance = tol_ci)
  expect_equal(at(ci[["upper"]]), (1 + fit$level) / 2, tolerance = tol_ci)
  expect_lt(min(pc$x), ci[["lower"]])
  expect_gt(max(pc$x), ci[["upper"]])
  invisible(pc)
}
