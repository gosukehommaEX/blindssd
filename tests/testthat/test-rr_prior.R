# Expected values: inst/validation/python/ref_sequential.py (cases I1 to I5
# with scipy.optimize.brentq and R1 to R4 with scipy.optimize.fsolve); the
# control priors are those of Gould (2016, Section 4).

test_that("rr_prior() doubles the interquartile range with the same mean", {
  r <- rr_prior(c(52, 348))
  expect_identical(names(r$prior_d), c("shape1", "shape2"))
  expect_equal(unname(r$prior_d), c(12.849953240255754, 85.995840915557736),
               tolerance = 1e-8)
  expect_equal(r$check[["iqr_d"]], 2 * r$check[["iqr_c"]], tolerance = 1e-10)
  expect_equal(r$check[["mean_d"]], 0.13)
  r <- rr_prior(c(39, 1911))
  expect_equal(unname(r$prior_d), c(9.4868315128661447, 464.85474413044108),
               tolerance = 1e-8)
  r <- rr_prior(c(59.2, 455.4), likelihood = "poisson")
  expect_identical(names(r$prior_d), c("shape", "rate"))
  expect_equal(unname(r$prior_d), c(14.519704398166532, 111.69380714400403),
               tolerance = 1e-8)
  r <- rr_prior(c(39.5, 1975), likelihood = "poisson")
  expect_equal(unname(r$prior_d), c(9.5906990472800082, 479.53495236400039),
               tolerance = 1e-8)
  r <- rr_prior(c(52, 348), iqr_ratio = 0.5)
  expect_equal(unname(r$prior_d), c(208.5851659587467, 1395.9161106469971),
               tolerance = 1e-8)
  r <- rr_prior(c(52, 348), iqr_ratio = 1)
  expect_equal(unname(r$prior_d), c(52, 348))
})

test_that("rr_prior() matches the prior probabilities of the ratio", {
  r <- rr_prior(c(39, 1911), method = "ratio")
  expect_equal(unname(r$prior_d), c(3.0948584690171632, 67.350273606896494),
               tolerance = 1e-6)
  expect_equal(unname(r$check), c(0.5, 0.1), tolerance = 1e-8)
  r <- rr_prior(c(59.2, 455.4), method = "ratio", likelihood = "poisson")
  expect_equal(unname(r$prior_d), c(3.1674895392329407, 10.990154261802907),
               tolerance = 1e-8)
  expect_identical(names(r$check), c("prob_below", "prob_above"))
})

test_that("rr_prior() finds the binomial prior of Event 1 of Gould (2016)", {
  r <- rr_prior(c(52, 348), method = "ratio")
  expect_equal(unname(r$prior_d), c(1.9377867550522603, 4.9563089141777494),
               tolerance = 1e-6)
  expect_equal(rr_cdf(c(2, 4), r$prior_d, c(52, 348)), c(0.5, 0.9),
               tolerance = 1e-8)
})

test_that("rr_prior() stops when there is no solution", {
  expect_error(rr_prior(c(52, 348), iqr_ratio = 1000), "interquartile")
  expect_error(rr_prior(c(52, 348), method = "ratio", q_crit = 0.6,
                        q_max = 0.5), "smaller than 1")
  expect_error(rr_prior(c(52, 348), method = "ratio", r_crit = 4,
                        r_max = 2), "'r_crit'")
  expect_error(rr_prior(c(52, 348), iqr_ratio = 0), "'iqr_ratio'")
})
