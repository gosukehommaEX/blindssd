test_that("trim_pmf() removes the negligible tails", {
  tr <- trim_pmf(c(1e-30, 0.2, 0.5, 0.3, 1e-25))
  expect_equal(tr$p, c(0.2, 0.5, 0.3))
  expect_identical(tr$offset, 1L)
  tr <- trim_pmf(c(0.4, 0.6))
  expect_equal(tr$p, c(0.4, 0.6))
  expect_identical(tr$offset, 0L)
})
