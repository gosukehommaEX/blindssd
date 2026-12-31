# Expected values: inst/validation/python/ref_sequential.py (beta-binomial
# and negative binomial probabilities of scipy.stats on the full support,
# convolved with numpy.convolve); the priors are those of Gould (2016,
# Section 4).

test_that("count_chart() matches ref_sequential.py (binomial)", {
  n <- c(100, 500, 1000, 2000)
  ch <- count_chart(n, prior_c = c(52, 348))
  expect_identical(names(ch), c("n", "mean", "q0.5", "q0.95"))
  expect_equal(ch$n, n)
  expect_equal(ch$mean, c(13, 65, 130, 260))
  expect_equal(ch[["q0.5"]], c(13, 65, 130, 259))
  expect_equal(ch[["q0.95"]], c(19, 81, 157, 307))
  ch <- count_chart(n, prior_c = c(52, 348), prior_d = c(13, 87))
  expect_equal(ch[["q0.5"]], c(13, 64, 129, 258))
  expect_equal(ch[["q0.95"]], c(20, 86, 167, 330))
  ch <- count_chart(n, prior_c = c(52, 348), prior_d = c(2.5, 5.14))
  expect_equal(ch$mean, c(22.86125654450262, 114.30628272251309,
                          228.61256544502618, 457.22513089005236),
               tolerance = 1e-12)
  expect_equal(ch[["q0.5"]], c(22, 110, 221, 442))
  expect_equal(ch[["q0.95"]], c(39, 188, 375, 748))
  ch <- count_chart(n, prior_c = c(39, 1911), prior_d = c(3.2, 70))
  expect_equal(ch[["q0.5"]], c(3, 15, 30, 60))
  expect_equal(ch[["q0.95"]], c(7, 29, 56, 111))
  ch <- count_chart(c(30, 301), k = 2, prior_c = c(5, 45), prior_d = c(1, 4))
  expect_equal(ch$mean, c(5, 50.2), tolerance = 1e-12)
  expect_equal(ch[["q0.5"]], c(4, 42))
  expect_equal(ch[["q0.95"]], c(12, 117))
})

test_that("count_chart() matches ref_sequential.py (Poisson)", {
  n <- c(100, 500, 1000, 2000)
  ch <- count_chart(n, prior_c = c(59.2, 455.4), likelihood = "poisson")
  expect_equal(ch$mean, c(12.999560825647784, 64.997804128238911,
                          129.99560825647782, 259.99121651295565),
               tolerance = 1e-12)
  expect_equal(ch[["q0.5"]], c(13, 65, 129, 259))
  expect_equal(ch[["q0.95"]], c(20, 82, 158, 309))
  ch <- count_chart(n, prior_c = c(59.2, 455.4), prior_d = c(3.03, 10.5),
                    likelihood = "poisson")
  expect_equal(ch[["q0.5"]], c(19, 97, 194, 388))
  expect_equal(ch[["q0.95"]], c(39, 186, 370, 737))
  ch <- count_chart(n, prior_c = c(39.5, 1975), prior_d = c(9.46, 473),
                    likelihood = "poisson")
  expect_equal(ch[["q0.5"]], c(2, 10, 20, 39))
  expect_equal(ch[["q0.95"]], c(5, 16, 30, 57))
})

test_that("count_chart() agrees with a direct sum for few subjects", {
  bb <- function(x, n, a, b) choose(n, x) * beta(a + x, b + n - x) / beta(a, b)
  # four subjects, two on each arm
  joint <- outer(bb(0:2, 2, 2, 3), bb(0:2, 2, 1, 4))
  pmf <- tapply(joint, outer(0:2, 0:2, "+"), sum)
  cdf <- cumsum(pmf)
  p <- c(0.3, 0.6, 0.9)
  ch <- count_chart(4, prior_c = c(1, 4), prior_d = c(2, 3), probs = p)
  expect_identical(names(ch), c("n", "mean", "q0.3", "q0.6", "q0.9"))
  expect_equal(unname(unlist(ch[1L, 3:5])),
               vapply(p, function(pp) which(cdf >= pp)[1L] - 1, numeric(1)))
  expect_equal(ch$mean, 2 * 2 / 5 + 2 * 1 / 5)
})

test_that("count_chart() checks its arguments", {
  expect_error(count_chart(0, prior_c = c(1, 9)), "'n'")
  expect_error(count_chart(10.5, prior_c = c(1, 9)), "'n'")
  expect_error(count_chart(10, prior_c = c(1, 9), probs = 1), "'probs'")
  expect_error(count_chart(10, prior_c = c(1, 9), prior_d = 1), "'prior_d'")
})

test_that("count_chart() uses the exposure of each arm (Poisson, k = 3)", {
  # expected values: inst/validation/python/ref_unequal_settings.py
  ch <- count_chart(c(100, 500), k = 3, prior_c = c(59.2, 455.4),
                    prior_d = c(3.03, 10.5), likelihood = "poisson")
  expect_equal(ch$mean, c(24.892747349269086, 124.46373674634543),
               tolerance = 1e-12)
  expect_equal(ch[["q0.5"]], c(22, 113))
  expect_equal(ch[["q0.95"]], c(50, 245))
})

test_that("count_chart() finds a quantile where the probability is reached", {
  # one subject on the control, uniform prior: P(y = 0) = 0.5 exactly
  ch <- count_chart(1, prior_c = c(1, 1), probs = c(0.5, 0.75))
  expect_identical(c(ch[["q0.5"]], ch[["q0.75"]]), c(0, 1))
  # uniform priors on both arms with 9 subjects each: P(y <= s) for
  # s = 0, ..., 9 is (s + 1) (s + 2) / 200, so that the probability is
  # exactly 0.1, 0.28 and 0.55 at s = 3, 6 and 9
  ch <- count_chart(18, prior_c = c(1, 1), prior_d = c(1, 1),
                    probs = c(0.1, 0.28, 0.55))
  expect_equal(unname(unlist(ch[1L, 3:5])), c(3, 6, 9))
})
