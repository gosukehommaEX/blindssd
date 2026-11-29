test_that("plot.bssd_compare() draws the proportions with a signal", {
  cmp <- small_compare()
  pdf(NULL)
  expect_identical(plot(cmp), cmp)
  expect_identical(plot(cmp, which = 2, at = c(1, 1.43),
                        xlab = "Hazard ratio"), cmp)
  expect_error(plot(cmp, which = 3), "no analysis 3")
  expect_error(plot(cmp, at = 1), "'at'")
  dev.off()
})
