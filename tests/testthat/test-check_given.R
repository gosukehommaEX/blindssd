test_that("check_given names the argument that is missing", {
  f <- function(x) check_given(missing(x), "x", "a number")
  expect_invisible(f(1))
  expect_null(f(1))
  expect_error(f(), "'x' (a number) must be given.", fixed = TRUE)
})
