test_that("legend_ncol() fits the entries in a line of about 80 characters", {
  long <- sprintf("control 0.1, study drug %g", c(0.06, 0.1, 0.14, 0.18))
  # 4 entries of up to 28 + 8 characters: 2 columns
  expect_identical(legend_ncol(long, "bottom"), 2L)
  expect_identical(legend_ncol(long, "top"), 2L)
  expect_identical(legend_ncol(c("BDRIBS1", "BDRIBS2"), "bottom"), 2L)
  expect_identical(legend_ncol(strrep("a", 100), "bottom"), 1L)
  expect_null(legend_ncol(long, "right"))
  expect_null(legend_ncol(long, "none"))
})
