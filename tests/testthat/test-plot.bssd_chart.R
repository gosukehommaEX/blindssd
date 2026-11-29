test_that("plot.bssd_chart() draws the quantiles divided by n", {
  ch <- count_chart(n = seq(100, 1000, by = 100), prior_c = c(52, 348),
                    prior_d = c(13, 87))
  cp <- count_chart(n = c(100, 500, 1000), prior_c = c(59.2, 455.4),
                    likelihood = "poisson", probs = c(0.5, 0.9, 0.95))
  pdf(NULL)
  expect_identical(plot(ch), ch)
  expect_identical(plot(cp, ylim = c(0, 0.3)), cp)
  dev.off()
})
