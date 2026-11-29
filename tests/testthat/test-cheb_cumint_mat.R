test_that("cheb_cumint_mat() agrees with cheb_cumint() column by column", {
  set.seed(5)
  n <- 40
  A <- matrix(stats::rnorm(n * 6), n, 6) / (seq_len(n))^1.5
  anti <- cheb_antideriv(A)
  X <- matrix(stats::runif(6 * 3, -1.2, 1.2), 6, 3)
  res <- cheb_cumint_mat(anti, X)
  expect_identical(dim(res), dim(X))
  # cheb_cumint() takes one limit per interpolant (column of anti$B)
  ref <- vapply(seq_len(ncol(X)), function(g) cheb_cumint(anti, X[, g]),
                numeric(nrow(X)))
  expect_equal(res, ref, tolerance = 1e-12)
  # the comparison is not vacuous: a shifted reference fails
  expect_failure(expect_equal(res, ref + 1e-6, tolerance = 1e-12))
  # the integral from -1 to -1 is 0, and limits outside [-1, 1] are moved to
  # the nearest end
  expect_equal(cheb_cumint_mat(anti, matrix(-1, 6, 1))[, 1], rep(0, 6),
               tolerance = 1e-12)
  expect_equal(cheb_cumint_mat(anti, matrix(5, 6, 2)),
               cheb_cumint_mat(anti, matrix(1, 6, 2)))
})

test_that("cheb_cumint_mat() integrates a polynomial exactly", {
  # f(x) = 1 + x^2 on Chebyshev points; its integral from -1 to x is
  # x + 1 + (x^3 + 1) / 3
  n <- 9
  x <- cheb_nodes(n)
  anti <- cheb_antideriv(cheb_coef_matrix(n) %*% cbind(1 + x^2))
  xq <- matrix(c(-0.5, 0, 0.7), 1, 3)
  expect_equal(cheb_cumint_mat(anti, xq)[1, ],
               xq[1, ] + 1 + (xq[1, ]^3 + 1) / 3, tolerance = 1e-12)
})
