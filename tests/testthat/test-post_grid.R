test_that("post_grid() evaluates the distribution function on a grid", {
  # a ratio: 101 equally spaced points from 0 (where the distribution
  # function is 0 and is not evaluated) and the critical value and the
  # limits of the interval
  cdf <- function(x) {
    stopifnot(all(x > 0))
    plnorm(x, 0.3, 0.5)
  }
  q <- qlnorm(c(0.025, 0.975), 0.3, 0.5)
  g <- post_grid(cdf, q[1], q[2], 1)
  w <- q[2] - q[1]
  expect_identical(g$x[1L], 0)
  expect_identical(g$cdf[1L], 0)
  expect_true(all(c(1, q) %in% g$x))
  expect_equal(max(g$x), q[2] + w / 2)
  expect_equal(g$cdf, plnorm(g$x, 0.3, 0.5), tolerance = 1e-12)
  # the points are equally spaced on the original scale
  s <- setdiff(g$x, c(1, q))
  expect_equal(diff(s), rep((q[2] + w / 2) / 100, length(s) - 1L),
               tolerance = 1e-9)
  expect_identical(nrow(g), 104L)
})

test_that("post_grid() keeps the range and reaches the critical value", {
  # a limit of the range reached by the grid: the distribution function is 1
  g <- post_grid(function(x) pbeta(x, 50, 5), qbeta(0.025, 50, 5),
                 qbeta(0.975, 50, 5), 0.8, c(0, 1))
  expect_identical(max(g$x), 1)
  expect_identical(g$cdf[nrow(g)], 1)
  expect_true(all(g$x > 0))
  # the grid extends to the critical value outside the interval
  h <- post_grid(function(x) pnorm(x, 5, 1), 3, 7, 0, c(-Inf, Inf))
  expect_lt(min(h$x), 0)
  expect_true(0 %in% h$x)
  # an interval that reaches a limit of the range gives NULL
  expect_null(post_grid(plnorm, 0, 2, 1))
  expect_null(post_grid(pbeta, 0.2, 1, 0.5, c(0, 1)))
  expect_null(post_grid(plnorm, NA, 2, 1))
})
