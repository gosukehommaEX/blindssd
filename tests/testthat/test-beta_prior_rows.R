test_that("beta_prior_rows gives one row per study", {
  expect_identical(beta_prior_rows(c(2, 98), "prior_c", 3L),
                   matrix(c(2, 2, 2, 98, 98, 98), 3L, 2L))
  m <- rbind(c(2, 98), c(4, 196))
  expect_identical(beta_prior_rows(m, "prior_c", 2L), m)
})

test_that("beta_prior_rows checks the prior", {
  expect_error(beta_prior_rows(matrix(1, 3, 2), "prior_x", 2L),
               "'prior_x' must be c(a, b) or a matrix with one row per study.",
               fixed = TRUE)
  expect_error(beta_prior_rows(matrix(1, 2, 3), "prior_x", 2L), "one row")
  expect_error(beta_prior_rows(1, "prior_x", 2L), "'prior_x'")
  expect_error(beta_prior_rows(c(0, 1), "prior_x", 2L), "out of range")
  expect_error(beta_prior_rows(rbind(c(1, 1), c(1, -1)), "prior_x", 2L),
               "out of range")
})
