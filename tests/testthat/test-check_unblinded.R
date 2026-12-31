test_that("check_unblinded returns the four columns as integers", {
  x <- data.frame(study = c("A", "B"), n_d = c(20, 30), y_d = c(3, 0),
                  n_c = c(10, 15), y_c = c(1, 0))
  expect_identical(check_unblinded(x),
                   data.frame(y_c = c(1, 0), n_c = c(10, 15), y_d = c(3, 0),
                              n_d = c(20, 30)))
  # all rows are kept in order after a selection of studies
  expect_identical(check_unblinded(x[2L, ])$n_d, 30)
})

test_that("check_unblinded checks the data", {
  x <- data.frame(y_c = 1, n_c = 10, y_d = 3, n_d = 20)
  expect_error(check_unblinded(as.matrix(x)), "data frame")
  expect_error(check_unblinded(x[0L, ]), "one row per study")
  expect_error(check_unblinded(x[c("y_c", "n_c", "y_d")]), "n_d")
  expect_error(check_unblinded(transform(x, y_c = -1)), "unblinded\\$y_c")
  expect_error(check_unblinded(transform(x, n_c = 0)), "unblinded\\$n_c")
  expect_error(check_unblinded(transform(x, y_d = 1.5)), "integer valued")
  expect_error(check_unblinded(transform(x, y_d = NA_real_)), "finite")
  expect_error(check_unblinded(transform(x, y_c = 11)), "exceed")
  expect_error(check_unblinded(transform(x, y_d = 21)), "exceed")
})
