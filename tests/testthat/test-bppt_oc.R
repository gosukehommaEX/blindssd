# Expected values: inst/validation/python/ref_sequential.py (Table 1 of Ball,
# 2011, and the designs OR, OF and OP; the distribution of the count carried
# over the analyses with numpy.convolve), and enumeration of all outcomes.

test_that("bppt_oc() matches ref_sequential.py for Table 1 of Ball (2011)", {
  b <- bppt_boundary(n = seq(20, 198, by = 2), prior = c(2, 18),
                     crit = 0.10, cutoff = 0.8)
  # scenarios 11 and 3 of the table
  oc <- bppt_oc(b, rate_c = c(0.10, 0.12), rate_d = c(0.18, 0.06),
                n_max = 200)
  s <- oc$summary
  expect_identical(names(s), c("rate_c", "rate_d", "rate_pooled", "prob",
                               "expected", "q0.25", "q0.5", "q0.75"))
  expect_equal(s$rate_pooled, c(0.14, 0.09))
  expect_equal(s$prob, c(0.90952916989444588, 0.30937650726743277),
               tolerance = 1e-10)
  expect_equal(s$expected, c(67.828720379142979, 155.57221577495045),
               tolerance = 1e-10)
  expect_equal(s[["q0.25"]], c(20, 90))
  expect_equal(s[["q0.5"]], c(42, 200))
  expect_equal(s[["q0.75"]], c(94, 200))
})

test_that("bppt_oc() matches ref_sequential.py for other designs", {
  b <- bppt_boundary(n = seq(30, 300, by = 30), prior = c(1, 9), crit = 0.1,
                     cutoff = 0.9)
  oc <- bppt_oc(b, rate_c = 0.1, rate_d = c(0.1, 0.2), k = 2,
                allocation = "random")
  expect_equal(oc$summary$prob, c(0.2385338783441559, 0.98882830398854182),
               tolerance = 1e-10)
  expect_equal(oc$summary$expected,
               c(254.57653029012425, 80.784541040557826), tolerance = 1e-10)
  expect_equal(oc$summary[["q0.5"]], c(300, 60))
  oc <- bppt_oc(b, rate_c = 0.1, rate_d = c(0.1, 0.2), k = 2)
  expect_equal(oc$summary$prob, c(0.23853387834415624, 0.98922723130818591),
               tolerance = 1e-10)
  expect_equal(oc$summary$expected,
               c(254.57653029012425, 80.559869581291778), tolerance = 1e-10)
  expect_equal(oc$summary[["q0.75"]], c(300, 120))
  b <- bppt_boundary(exposure = seq(50, 500, by = 50), prior = c(0.5, 50),
                     crit = 0.01, cutoff = 0.9)
  oc <- bppt_oc(b, rate_c = 0.01, rate_d = c(0.01, 0.03))
  expect_identical(names(oc$by_look),
                   c("scenario", "exposure", "prob_first", "prob_cum"))
  expect_equal(oc$summary$prob, c(0.16120485333421236, 0.76846089305673004),
               tolerance = 1e-10)
  expect_equal(oc$summary$expected,
               c(458.22265088510824, 289.50855891655692), tolerance = 1e-10)
  expect_equal(oc$summary[["q0.25"]], c(500, 150))
  expect_equal(oc$summary[["q0.5"]], c(500, 300))
})

test_that("bppt_oc() agrees with the enumeration of all outcomes", {
  b <- data.frame(n = c(2, 4, 6), y_crit = c(2, 2, 3))
  # outcomes of the six subjects in the order of entry
  out <- as.matrix(expand.grid(rep(list(0:1), 6)))
  cnt <- t(apply(out, 1, cumsum))[, c(2, 4, 6)]
  sig <- sweep(cnt, 2, b$y_crit, ">=")
  first <- apply(sig, 1, function(s) if (any(s)) which(s)[1L] else 0L)
  first_prob <- function(pr) {
    w <- apply(out, 1, function(z) prod(ifelse(z == 1, pr, 1 - pr)))
    vapply(1:3, function(j) sum(w[first == j]), numeric(1))
  }
  # random allocation: every subject has the pooled probability
  oc <- bppt_oc(b, rate_c = 0.3, rate_d = 0.3, allocation = "random")
  expect_equal(oc$by_look$prob_first, first_prob(rep(0.3, 6)),
               tolerance = 1e-12)
  # fixed allocation with k = 1: one subject of each arm in each pair
  oc <- bppt_oc(b, rate_c = 0.1, rate_d = 0.4)
  expect_equal(oc$by_look$prob_first, first_prob(rep(c(0.4, 0.1), 3)),
               tolerance = 1e-12)
  expect_equal(oc$by_look$prob_cum, cumsum(first_prob(rep(c(0.4, 0.1), 3))),
               tolerance = 1e-12)
})

test_that("one analysis gives the probability of count_oc()", {
  b <- data.frame(n = 100, y_crit = 6)
  oc <- bppt_oc(b, rate_c = 0.02, rate_d = c(0.02, 0.08))
  expect_equal(oc$summary$prob, count_oc(6, 100, 0.02, c(0.02, 0.08)),
               tolerance = 1e-12)
  oc <- bppt_oc(b, rate_c = 0.02, rate_d = 0.08, k = 2,
                allocation = "random")
  expect_equal(oc$summary$prob,
               count_oc(6, 100, 0.02, 0.08, k = 2, allocation = "random"),
               tolerance = 1e-12)
  b <- data.frame(exposure = 300, y_crit = 9)
  oc <- bppt_oc(b, rate_c = 0.02, rate_d = 0.03)
  expect_equal(oc$summary$prob,
               count_oc(9, 300, 0.02, 0.03, likelihood = "poisson"),
               tolerance = 1e-12)
})

test_that("bppt_oc() handles analyses without a boundary and n_max", {
  b <- data.frame(n = c(10, 20, 30), y_crit = c(NA, 3, 0))
  oc <- bppt_oc(b, rate_c = 0.1, rate_d = 0.1, n_max = 50)
  expect_equal(oc$by_look$prob_first[1L], 0)
  expect_equal(oc$by_look$prob_first[2L], 1 - pbinom(2, 20, 0.1),
               tolerance = 1e-12)
  # a critical count of 0 gives a signal in all remaining trials
  expect_equal(oc$summary$prob, 1)
  expect_equal(oc$summary$expected,
               20 * (1 - pbinom(2, 20, 0.1)) + 30 * pbinom(2, 20, 0.1),
               tolerance = 1e-12)
  b <- data.frame(n = c(10, 20), y_crit = c(NA, 20))
  oc <- bppt_oc(b, rate_c = 0.1, rate_d = 0.1, n_max = 50)
  expect_equal(oc$summary$expected, 50 - 30 * 0.1^20, tolerance = 1e-12)
  expect_equal(oc$summary[["q0.5"]], 50)
})

test_that("bppt_oc() finds a quantile where the probability is reached", {
  # a signal at the first event: the probability up to subject j is
  # 1 - (1 - rate)^j, and the requested probabilities are equal to it
  b <- data.frame(n = 1:5, y_crit = 1)
  # (the computed sums are smaller by a rounding error for some of them)
  probs <- c(0.3, 0.51, 0.657, 0.7599, 0.83193)
  oc <- bppt_oc(b, rate_c = 0.3, rate_d = 0.3, allocation = "random",
                probs = probs)
  expect_equal(unname(unlist(oc$summary[paste0("q", probs)])), 1:5)
})

test_that("bppt_oc() checks its arguments", {
  expect_error(bppt_oc(data.frame(n = c(20, 10), y_crit = c(3, 4)), 0.1,
                       0.1), "increasing")
  expect_error(bppt_oc(data.frame(exposure = 10, y_crit = NA), 0.1, 0.1),
               "NA")
  expect_error(bppt_oc(data.frame(m = 10, y_crit = 3), 0.1, 0.1),
               "boundary")
  expect_error(bppt_oc(data.frame(n = 10, y_crit = 3), 1.2, 0.1),
               "'rate_c'")
  expect_error(bppt_oc(data.frame(n = 10, y_crit = 3), 0.1, 0.1, n_max = 5),
               "'n_max'")
  expect_error(bppt_oc(data.frame(n = 10, y_crit = 1.5), 0.1, 0.1),
               "'y_crit'")
})
