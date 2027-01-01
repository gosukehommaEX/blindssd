test_that("as_mixbeta accepts two parameters or a mixture", {
  expect_equal(as_mixbeta(c(2, 8), "prior_c"),
               data.frame(w = 1, shape1 = 2, shape2 = 8))
  m <- data.frame(w = c(0.7, 0.3), shape1 = c(20, 2), shape2 = c(180, 18))
  expect_equal(as_mixbeta(m, "prior_c"), m)
  expect_equal(as_mixbeta(as.matrix(m), "prior_c"), m)
})

test_that("as_mixbeta warns when the weights are far from the sum 1", {
  m <- data.frame(w = c(1, 3), shape1 = c(1, 2), shape2 = c(9, 8))
  expect_warning(x <- as_mixbeta(m, "prior_c"), "'prior_c' sum to 4")
  expect_equal(x$w, c(0.25, 0.75))
  # rounded weights are divided by their sum without a warning
  m$w <- c(0.333, 0.666)
  expect_warning(x <- as_mixbeta(m, "prior_c"), NA)
  expect_equal(sum(x$w), 1)
  # the limit is a difference of 0.01 from 1
  for (s in c(0.98, 1.02)) {
    m$w <- c(0.25, 0.75) * s
    expect_warning(x <- as_mixbeta(m, "prior_c"), "divided by their sum")
    expect_equal(x$w, c(0.25, 0.75))
  }
  for (s in c(0.992, 1.008)) {
    m$w <- c(0.25, 0.75) * s
    expect_warning(as_mixbeta(m, "prior_c"), NA)
  }
})

test_that("as_mixbeta checks its input", {
  expect_error(as_mixbeta(c(1, -1), "prior_c"), "'prior_c'")
  expect_error(as_mixbeta(1, "prior_c"), "'prior_c'")
  expect_error(as_mixbeta("a", "prior_c"), "must be")
  expect_error(as_mixbeta(data.frame(w = 0, shape1 = 1, shape2 = 1),
                          "prior_c"), "all be zero")
})
