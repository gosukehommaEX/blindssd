test_that("plot.bssd_oc() draws the probability of a signal so far", {
  b <- bppt_boundary(n = seq(20, 100, by = 10), prior = c(2, 18),
                     crit = 0.10, cutoff = 0.8)
  oc <- bppt_oc(b, rate_c = 0.1, rate_d = c(0.1, 0.2))
  e <- bppt_boundary(exposure = c(50, 100, 200), prior = c(0.5, 50),
                     crit = 0.01, cutoff = 0.9)
  oe <- bppt_oc(e, rate_c = 0.01, rate_d = 0.03)
  pdf(NULL)
  expect_identical(plot(oc), oc)
  expect_identical(plot(oc, main = "Ball (2011)"), oc)
  expect_identical(plot(oe), oe)
  dev.off()
})
