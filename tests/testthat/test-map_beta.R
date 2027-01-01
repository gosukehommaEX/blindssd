# Reference values: inst/validation/python/ref_mapbern.py (dense composite
# Gauss-Legendre grid over (logit a, logit b); for subject-level data, the
# arm likelihoods are integrated with scipy.integrate.quad), and
# ref_map_limits.py (Z1 to Z5 and T1: finite sums of Beta functions with at
# least 50 digits).

# subject-level data of arms with e events among n subjects and the same
# follow-up time t for all subjects of an arm
arm_data <- function(e, n, t) {
  list(y = unlist(Map(function(a, b) rep(c(1, 0), c(a, b - a)), e, n)),
       t = rep(rep_len(t, length(n)), n), study = rep(seq_along(n), n))
}

test_that("map_beta matches the reference MAP prior for summary data", {
  prior <- map_beta(events = c(9, 11, 10), n = c(100, 100, 100))
  expect_s3_class(prior, "data.frame")
  expect_identical(names(prior), c("w", "shape1", "shape2"))
  expect_equal(sum(prior$w), 1, tolerance = 1e-12)
  expect_equal(unname(attr(prior, "moments")),
               c(0.10334757285043465, 0.03403531432783694), tolerance = 1e-6)
  expect_failure(expect_equal(unname(attr(prior, "moments"))[1],
                              0.10334757285043465 * (1 + 1e-4),
                              tolerance = 1e-6))
  expect_equal(pmixbeta(c(0.05, 0.08, 0.1, 0.12, 0.15), prior),
               c(0.03943187847234971, 0.25753992102464807,
                 0.49397605128441335, 0.712316272633485, 0.9082824788540658),
               tolerance = 1e-5)
  expect_equal(unname(attr(prior, "hyper")["b"]), 0.5199936162577368,
               tolerance = 1e-5)
  expect_identical(attr(prior, "n_total"), 300)
  expect_lt(attr(prior, "error"), 1e-5)
})

test_that("map_beta matches the reference for unequal arms", {
  prior <- map_beta(events = c(3, 9, 1, 6), n = c(40, 60, 30, 80))
  expect_equal(unname(attr(prior, "moments")),
               c(0.09143255411408796, 0.038375835893030445),
               tolerance = 1e-6)
})

test_that("map_beta with subject-level data agrees with summary data", {
  ev <- c(9, 11, 10)
  y <- unlist(lapply(ev, function(e) c(rep(1, e), rep(0, 100 - e))))
  study <- rep(1:3, each = 100)
  p1 <- map_beta(events = ev, n = c(100, 100, 100))
  p2 <- map_beta(y = y, t = rep(1, 300), study = study)
  expect_equal(attr(p2, "moments"), attr(p1, "moments"), tolerance = 1e-6)
})

test_that("map_beta matches the reference for subject-level data", {
  # the data of ref_mapbern.py (map_subject_data)
  ref <- c(mean = 0.1403765506737122, sd = 0.055414999422045655)
  dat <- map_subject_data()
  prior <- map_beta(y = dat$y, t = dat$t, study = dat$study)
  expect_equal(attr(prior, "moments"), ref, tolerance = 1e-5)
})

test_that("both forms of the data agree for arms without or with only events", {
  for (cs in list(list(e = c(0, 0, 0), n = c(40, 40, 40)),
                  list(e = c(0, 0, 1), n = c(40, 40, 40)),
                  list(e = c(0, 0), n = c(20, 30)),
                  list(e = c(40, 40, 40), n = c(40, 40, 40)),
                  list(e = c(5, 0, 3), n = c(5, 8, 3)))) {
    d <- arm_data(cs$e, cs$n, 1)
    p1 <- map_beta(events = cs$e, n = cs$n)
    p2 <- map_beta(y = d$y, t = d$t, study = d$study)
    expect_equal(attr(p2, "moments"), attr(p1, "moments"), tolerance = 1e-6)
    x <- c(0.001, 0.01, 0.1, 0.9)
    expect_equal(pmixbeta(x, p2), pmixbeta(x, p1), tolerance = 1e-6)
  }
  # the model is symmetric in the event and its complement
  p1 <- map_beta(events = c(0, 0, 0), n = c(40, 40, 40))
  p2 <- map_beta(events = c(40, 40, 40), n = c(40, 40, 40))
  expect_equal(attr(p2, "moments")[["mean"]],
               1 - attr(p1, "moments")[["mean"]], tolerance = 1e-10)
})

test_that("map_beta matches the reference for arms without or with only events", {
  # with different follow-up times of the arms
  fit <- function(e, n, t) {
    d <- arm_data(e, n, t)
    map_beta(y = d$y, t = d$t, study = d$study)
  }
  z1 <- fit(c(0, 0, 0), c(40, 40, 40), c(0.5, 1, 1.5))
  expect_equal(attr(z1, "moments"), c(mean = 0.003787300586239011, sd = 0.01073534422467895),
               tolerance = 2e-5)
  expect_equal(pmixbeta(c(0.001, 0.01, 0.1), z1),
               c(0.7241226471400598, 0.8866484989081774,
                 0.9988051492255814), tolerance = 1e-5)
  z2 <- fit(c(0, 1, 0), c(40, 40, 40), c(0.5, 1, 1.5))
  expect_equal(attr(z2, "moments"), c(mean = 0.015022543652987268, sd = 0.02105333457315826),
               tolerance = 1e-6)
  z3 <- fit(c(5, 5, 0), c(5, 5, 5), c(0.05, 1, 1.5))
  expect_equal(attr(z3, "moments"), c(mean = 0.961496078054511, sd = 0.12535093973299913),
               tolerance = 1e-6)
  z4 <- fit(c(4, 0, 2), c(5, 5, 5), c(0.25, 2, 1))
  expect_equal(attr(z4, "moments"), c(mean = 0.42230526202187235, sd = 0.25897281822382207),
               tolerance = 1e-6)
})

test_that("map_beta is accurate for a large arm with small ones", {
  # the Beta density of pi is much narrower than the likelihood of an arm
  # with few subjects
  d <- arm_data(c(1, 2, 300), c(20, 40, 3000), 1)
  p1 <- map_beta(events = c(1, 2, 300), n = c(20, 40, 3000))
  p2 <- map_beta(y = d$y, t = d$t, study = d$study)
  x <- c(0.05, 0.09, 0.1, 0.11)
  expect_equal(pmixbeta(x, p2), pmixbeta(x, p1), tolerance = 1e-8)
  d <- arm_data(c(1, 1, 1, 50), c(5, 10, 10, 1000), c(0.5, 1, 1, 1.5))
  z5 <- map_beta(y = d$y, t = d$t, study = d$study)
  expect_equal(attr(z5, "moments"),
               c(mean = 0.040253828378503054, sd = 0.01353298139199309),
               tolerance = 1e-5)
  expect_equal(pmixbeta(c(0.01, 0.1), z5),
               c(0.0018627231414143704, 0.9989184631346839),
               tolerance = 1e-5)
})

test_that("the error of map_beta includes the mass beyond the limits", {
  # T1: 2.9% of the posterior mass has logit(a) < -40
  prior <- map_beta(events = c(0, 0, 0), n = c(40, 40, 40),
                    a_prior = c(0.1, 0.1))
  d <- abs(pmixbeta(c(0.001, 0.01), prior) -
             c(0.9095099465263912, 0.9666586864417099))
  expect_true(all(d < attr(prior, "error")))
  expect_gt(attr(prior, "error"), 0.02945210748049175)
  expect_null(attr(prior, "outside"))
})

test_that("map_beta checks its input", {
  expect_error(map_beta(events = c(5, 200), n = c(100, 100)), "exceed")
  expect_error(map_beta(events = c(5, 2), n = c(100, 100), y = 1), "either")
  expect_error(map_beta(y = c(0, 1), t = c(1, 1)), "study")
})
