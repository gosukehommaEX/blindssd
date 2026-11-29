test_that("dbetabinom() gives beta-binomial probabilities", {
  expect_equal(dbetabinom(0:4, 4, 1, 1), rep(0.2, 5))
  x <- 0:6
  expect_equal(dbetabinom(x, 6, 2.5, 4),
               choose(6, x) * beta(2.5 + x, 4 + 6 - x) / beta(2.5, 4))
  expect_equal(sum(dbetabinom(0:50, 50, 0.3, 0.7)), 1)
  expect_equal(dbetabinom(2, 5, 1, 2, log = TRUE),
               log(dbetabinom(2, 5, 1, 2)))
})
