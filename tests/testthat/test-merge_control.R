test_that("merge_control merges settings and rejects unknown names", {
  m <- merge_control(list(b = 3), list(a = 1, b = 2))
  expect_identical(m, list(a = 1, b = 3))
  expect_error(merge_control(list(z = 1), list(a = 1)), "Unknown")
  expect_error(merge_control(1, list(a = 1)), "must be a list")
})

test_that("merge_control checks the values", {
  d <- list(n_a = 20L, max_iter = 5L, eps = 1e-6, check = TRUE)
  expect_identical(merge_control(list(n_a = 8, eps = 1e-8, check = FALSE),
                                 d),
                   list(n_a = 8, max_iter = 5L, eps = 1e-8, check = FALSE))
  expect_error(merge_control(list(8), d), "must be named")
  # an estimate of the error with very few nodes can be too small
  expect_error(merge_control(list(n_a = 7), d), "'control$n_a'", fixed = TRUE)
  expect_error(merge_control(list(n_a = 20.5), d), "'control$n_a'",
               fixed = TRUE)
  expect_error(merge_control(list(max_iter = 0), d), "'control$max_iter'",
               fixed = TRUE)
  expect_error(merge_control(list(eps = 0), d), "'control$eps'", fixed = TRUE)
  expect_error(merge_control(list(eps = 0.01), d), "'control$eps'",
               fixed = TRUE)
  expect_error(merge_control(list(check = NA), d), "'control$check'",
               fixed = TRUE)
})
