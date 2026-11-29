test_that("plot_values() returns the given values or the defaults", {
  def <- c(a = "black", b = "red")
  expect_identical(plot_values(NULL, def, "colors"), def)
  expect_identical(plot_values(c("blue", "green", "grey"), def, "colors"),
                   c(a = "blue", b = "green"))
  expect_identical(plot_values(c(1, 2), c(a = 16, b = 17), "shapes"),
                   c(a = 1, b = 2))
  expect_error(plot_values("blue", def, "colors"), "at least 2 values")
  expect_error(plot_values(c("blue", NA), def, "colors"), "'colors'")
  expect_error(plot_values(list("a", "b"), def, "colors"), "'colors'")
})

test_that("plot_palette() recycles the Okabe-Ito colors", {
  expect_identical(plot_palette(2), c("#000000", "#E69F00"))
  expect_identical(plot_palette(8)[8], "#000000")
})

test_that("check_dots() warns about arguments that are not used", {
  expect_silent(check_dots())
  expect_warning(check_dots(main = "a", 2), "not used: main, \\(unnamed\\)")
})
