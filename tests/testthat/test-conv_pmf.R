test_that("conv_pmf() gives the distribution of the sum", {
  expect_equal(conv_pmf(dbinom(0:3, 3, 0.2), dbinom(0:5, 5, 0.2)),
               dbinom(0:8, 8, 0.2))
  expect_equal(conv_pmf(dpois(0:2, 1), dbinom(0:1, 1, 0.5)),
               c(dpois(0, 1) / 2, (dpois(0, 1) + dpois(1, 1)) / 2,
                 (dpois(1, 1) + dpois(2, 1)) / 2, dpois(2, 1) / 2))
  expect_equal(conv_pmf(c(0.5, 0.5), 1), c(0.5, 0.5))
  expect_length(conv_pmf(numeric(0), 1), 0)
})
