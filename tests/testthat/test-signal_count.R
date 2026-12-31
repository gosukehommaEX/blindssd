# Reference values: inst/validation/python/ref_misc.py (posterior
# probabilities of canary_post() at counts 5 and 6, and 16 and 17, by the
# dense rule of ref_canary.py).

test_that("signal_count finds the critical count of Gould and Wang", {
  # Table III: prior Beta(20, 980), R > 1 with probability 0.8, N = 100
  res <- signal_count(n = 100, method = "canary", prior_c = c(20, 980),
                      cutoff = 0.8)
  expect_identical(res$y_crit, 6)
  expect_equal(res$prob, 0.842132592597768, tolerance = 1e-6)
  expect_equal(res$prob_below, 0.7167683667445133, tolerance = 1e-6)
})

test_that("signal_count stops at the first count with a signal", {
  # prior Beta(1, 49), R > 2 with probability 0.8, N = 100: the probability
  # exceeds 0.8 from the count 17, and is below 0.8 again at the count 100
  res <- signal_count(n = 100, method = "canary", prior_c = c(1, 49),
                      crit = 2, cutoff = 0.8)
  expect_identical(res$y_crit, 17)
  expect_equal(res$prob, 0.8143444542663405, tolerance = 1e-6)
  expect_equal(res$prob_below, 0.7781208918194892, tolerance = 1e-6)
})

test_that("signal_count works for binbeta_post and for several sizes", {
  res <- signal_count(n = c(50, 100), method = "binbeta",
                      prior_c = c(31, 271), prior_d = c(1, 1), p0 = 0.15,
                      cutoff = 0.8)
  expect_identical(nrow(res), 2L)
  for (j in 1:2) {
    yc <- res$y_crit[j]
    p1 <- binbeta_post(yc, res$n[j], prior_c = c(31, 271), prior_d = c(1, 1),
                       p0 = 0.15, details = FALSE)$prob
    p0 <- binbeta_post(yc - 1, res$n[j], prior_c = c(31, 271),
                       prior_d = c(1, 1), p0 = 0.15, details = FALSE)$prob
    expect_true(p1 > 0.8 && p0 <= 0.8)
  }
  expect_error(signal_count(100, "canary", prior_c = c(1, 49), y = 3),
               "set by")
  expect_error(signal_count(100, "canary", prior_c = c(1, 49),
                            likelihood = "poisson"), "y_max")
})

test_that("signal_count finds the smallest count above the cutoff", {
  # reference: inst/validation/python/ref_unequal_settings.py (every count
  # from 0 upwards). For 20, 48 and 112 subjects the probability at the
  # critical count is less than 0.003 above the cutoff
  res <- signal_count(n = c(20, 48, 100, 112), method = "canary",
                      prior_c = c(20, 980), cutoff = 0.8)
  expect_equal(res$y_crit, c(3, 4, 6, 6))
  expect_equal(res$prob, c(0.802526920749744, 0.8021222872289261,
                           0.8421325925973533, 0.8016571389740695),
               tolerance = 1e-6)
  expect_equal(res$prob_below, c(0.5943037214929728, 0.6292401193540392,
                                 0.7167683667442966, 0.6687179878906453),
               tolerance = 1e-6)
})

test_that("signal_count checks the length of y_max", {
  expect_error(signal_count(c(50, 100, 150), "canary", prior_c = c(1, 49),
                            y_max = c(10, 20)), "'y_max'")
  one <- signal_count(c(50, 100), "canary", prior_c = c(1, 49), y_max = 20)
  two <- signal_count(c(50, 100), "canary", prior_c = c(1, 49),
                      y_max = c(20, 20))
  expect_identical(one, two)
})
