test_that("plot.bssd_post() draws the posterior of the tested quantity", {
  fit <- bdribs_post(y = 5, exposure = 500, k = 2, lambda_hp = 18 / 4000,
                     pt_hp = 4000)
  b <- bppt_post(y = 1, n = 256, prior = c(1, 1), crit = 0.0022,
                 cutoff = 0.8)
  d <- data_e1()
  e <- exptime_post(d$y, d$t, k = 2, prior_c = c(30, 1500),
                    prior_d = c(2, 70), rate0 = 0.03)
  cd <- canary_post(y = 12, n = 100, k = 1, prior_c = c(1, 49),
                    metric = "difference", crit = 0.02)
  pdf(NULL)
  expect_identical(plot(fit), fit)
  expect_identical(plot(fit, type = "cdf", main = "BDRIBS"), fit)
  expect_identical(plot(fit, log = "x"), fit)
  expect_identical(plot(b), b)
  expect_identical(plot(e), e)
  expect_identical(plot(e, type = "cdf"), e)
  expect_identical(plot(cd), cd)
  dev.off()
})

test_that("plot.bssd_post() needs the distribution function of details", {
  fit <- bdribs_post(y = 5, exposure = 500, k = 2, lambda_hp = 18 / 4000,
                     pt_hp = 4000, details = FALSE)
  expect_null(fit$post_cdf)
  expect_error(plot(fit), "details = TRUE")
  fit <- bdribs_post(y = 5, exposure = 500, k = 2, lambda_hp = 18 / 4000,
                     pt_hp = 4000)
  expect_error(plot(fit, type = "histogram"))
})
