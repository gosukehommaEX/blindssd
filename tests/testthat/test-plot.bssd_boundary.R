test_that("plot.bssd_boundary() draws the boundary", {
  b <- bppt_boundary(n = seq(20, 100, by = 10), prior = c(2, 18),
                     crit = 0.10, cutoff = 0.8)
  e <- bppt_boundary(exposure = c(10, 50, 100), prior = c(0.5, 50),
                     crit = 0.01, cutoff = 0.9)
  pdf(NULL)
  expect_identical(plot(b), b)
  expect_identical(plot(b, scale = "proportion", col = 2), b)
  expect_identical(plot(e), e)
  expect_error(plot(b, scale = "rate"))
  dev.off()
})
