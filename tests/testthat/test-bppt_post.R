# Expected values: inst/validation/python/ref_sequential.py (cases P1 to P5,
# the Beta and Gamma distributions of scipy.stats).

test_that("bppt_post() gives the Beta posterior of the pooled proportion", {
  f <- bppt_post(y = 1, n = 256, prior = c(1, 1), crit = 0.0022,
                 cutoff = 0.8)
  expect_s3_class(f, "blindssd_post")
  expect_identical(f$model, "BPPT")
  expect_identical(f$rr_label, "theta")
  expect_identical(names(f$rr), c("mean", "median", "lower", "upper"))
  expect_equal(f$prob, 0.88950920108132014, tolerance = 1e-12)
  expect_true(f$signal)
  expect_equal(unname(f$rr),
               c(0.0077519379844961239, 0.0065219218476357211,
                 0.00094384192599159943, 0.021487702490073844),
               tolerance = 1e-10)
  expect_equal(unname(f$posterior), c(2, 256))
  f <- bppt_post(y = 17, n = 2200, prior = c(0.1, 0.1), crit = 0.005)
  expect_equal(f$prob, 0.94755729421115742, tolerance = 1e-12)
  expect_false(f$signal)
  expect_equal(unname(f$rr),
               c(0.0077720207253886026, 0.0076233634228531173,
                 0.0045440288359725137, 0.011844063810101694),
               tolerance = 1e-10)
  f <- bppt_post(y = 30, n = 200, prior = c(2, 18), crit = 0.10)
  expect_equal(f$prob, 0.98083358196245174, tolerance = 1e-12)
  expect_equal(unname(f$rr),
               c(0.14545454545454545, 0.14437941212596947,
                 0.10214110448001647, 0.19486687037410083),
               tolerance = 1e-10)
})

test_that("bppt_post() gives the Gamma posterior of the pooled rate", {
  f <- bppt_post(y = 1, exposure = 12.59, prior = c(0.001, 0.001),
                 crit = 0.0045, cutoff = 0.8)
  expect_identical(f$rr_label, "lambda")
  expect_equal(f$prob, 0.94509767625091179, tolerance = 1e-12)
  expect_equal(unname(f$rr),
               c(0.079501231038043046, 0.05512788985473055,
                 0.0020191563619664649, 0.29314451265359243),
               tolerance = 1e-10)
  expect_equal(unname(f$posterior), c(1.001, 12.591))
  f <- bppt_post(y = 17, exposure = 1660, prior = c(0.001, 0.001),
                 crit = 0.0065)
  expect_equal(f$prob, 0.9514414087517592, tolerance = 1e-12)
  expect_equal(unname(f$rr),
               c(0.010241560095445726, 0.01004147203070275,
                 0.0059661939100012443, 0.015653145209973612),
               tolerance = 1e-10)
})

test_that("bppt_post() gives unnamed results for named priors", {
  f <- bppt_post(y = 3, n = 50, prior = c(shape1 = 1, shape2 = 9),
                 crit = 0.1)
  expect_null(names(f$prob))
  expect_null(names(f$rr0))
  expect_identical(names(f$estimates), "theta")
  expect_equal(f$prob, pbeta(0.1, 4, 56, lower.tail = FALSE))
})

test_that("print() and summary() work for bppt_post()", {
  f <- bppt_post(y = 3, n = 50, prior = c(1, 9), crit = 0.1)
  expect_output(print(f), "Model: BPPT")
  expect_output(print(f), "P\\(theta > 0.1 \\| data\\)")
  expect_output(print(f), "pooled over the arms")
  s <- summary(f)
  expect_equal(s$prob, f$prob)
  expect_identical(s$error, 0)
})

test_that("bppt_post() checks its arguments", {
  expect_error(bppt_post(1, prior = c(1, 1), crit = 0.1), "exactly one")
  expect_error(bppt_post(1, n = 10, exposure = 5, prior = c(1, 1),
                         crit = 0.1), "exactly one")
  expect_error(bppt_post(11, n = 10, prior = c(1, 1), crit = 0.1), "'y'")
  expect_error(bppt_post(1, n = 10, prior = c(1, 1), crit = 1), "'crit'")
  expect_error(bppt_post(1, exposure = 10, prior = c(0, 1), crit = 0.1),
               "'prior'")
  expect_error(bppt_post(1.5, exposure = 10, prior = c(1, 1), crit = 0.1),
               "'y'")
  expect_error(bppt_post(1, n = 10, prior = c(1, 1), crit = 0.1,
                         cutoff = 1), "'cutoff'")
})

test_that("bppt_post() gives the posterior distribution function", {
  # the grid of 101 equally spaced points starts at 0, and crit and the
  # interval limits are added; the expected values are the closed forms
  f <- bppt_post(y = 1, n = 256, prior = c(1, 1), crit = 0.0022,
                 cutoff = 0.8)
  check_post_cdf(f, f$rr, tol = 1e-12, tol_ci = 1e-12)
  expect_identical(nrow(f$post_cdf), 104L)
  expect_identical(f$post_cdf$x[1L], 0)
  expect_equal(f$post_cdf$cdf, pbeta(f$post_cdf$x, 2, 256),
               tolerance = 1e-12)
  g <- bppt_post(y = 1, exposure = 12.59, prior = c(0.001, 0.001),
                 crit = 0.0045, cutoff = 0.8)
  check_post_cdf(g, g$rr, tol = 1e-12, tol_ci = 1e-12)
  expect_identical(nrow(g$post_cdf), 104L)
  expect_equal(g$post_cdf$cdf, pgamma(g$post_cdf$x, 1.001, 12.591),
               tolerance = 1e-12)
})

test_that("bppt_post() gives a signal only above the cutoff", {
  # no event in one subject, uniform prior: P(theta > 0.5) = 0.25
  at <- function(cutoff) {
    bppt_post(0, n = 1, prior = c(1, 1), crit = 0.5, cutoff = cutoff)
  }
  p <- at(0.95)$prob
  expect_equal(p, 0.25)
  expect_false(at(p)$signal)
  expect_true(at(p - 1e-9)$signal)
  expect_error(bppt_post(0, n = 1, crit = 0.5), "'prior'")
  expect_error(bppt_post(0, n = 1, prior = c(1, 1)), "'crit'")
})
