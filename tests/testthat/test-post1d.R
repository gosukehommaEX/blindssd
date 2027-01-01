test_that("post1d gives the distribution function and the density", {
  lp <- function(nodes) dgamma(nodes[[1]], 3, 2, log = TRUE)
  g <- post1d(lp, list(lo = 0, hi = 15), 81L)
  expect_equal(sum(g$wq), 1, tolerance = 1e-10)
  expect_equal(g$cdf(c(1, 2)), pgamma(c(1, 2), 3, 2), tolerance = 1e-8)
  expect_equal(g$dens(c(1, 2)), dgamma(c(1, 2), 3, 2), tolerance = 1e-8)
})

test_that("post1d represents a density with a kink by two series", {
  # Laplace distribution with center 1
  lp <- function(nodes) -abs(nodes[[1]] - 1)
  cdf <- function(x) ifelse(x < 1, exp(x - 1) / 2, 1 - exp(1 - x) / 2)
  box <- list(lo = -30, hi = 32)
  x <- c(-2, 0.9, 1, 1.1, 4)
  g <- post1d(lp, box, 61L, split = 1)
  expect_identical(g$edges, c(-30, 1, 32))
  expect_equal(g$cdf(x), cdf(x), tolerance = 1e-9)
  expect_equal(g$dens(x), exp(-abs(x - 1)) / 2, tolerance = 1e-9)
  expect_equal(sum(g$wq), 1, tolerance = 1e-12)
  # less accurate without the split
  g1 <- post1d(lp, box, 121L)
  expect_gt(max(abs(g1$cdf(x) - cdf(x))), 1e-5)
  # a point outside the interval is not used
  expect_identical(post1d(lp, box, 61L, split = 40)$edges, c(-30, 32))
})
