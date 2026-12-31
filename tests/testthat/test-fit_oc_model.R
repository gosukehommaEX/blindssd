test_that("fit_oc_model passes the data and priors to the posterior functions", {
  set.seed(4)
  d <- sim_blinded(n = 50, accrual = 0, follow_up = 52, par_p = 0.004,
                   par_d = 0.008)
  pr <- list(bdribs = list(lambda_hp = 0.004, pt_hp = 1000),
             expbern = list(lambda_hp = 0.004, pt_hp = 1000))
  f1 <- fit_oc_model("BDRIBS1", d, 1, pr, 1, 0.95, 52, list())
  expect_equal(f1$prob, bdribs_post(sum(d$event), sum(d$follow_up),
                                    lambda_hp = 0.004, pt_hp = 1000)$prob)
  f2 <- fit_oc_model("BDRIBS2", d, 1, pr, 1, 0.95, 52, list())
  expect_equal(f2$prob, bdribs_post(sum(d$event), sum(d$time_at_risk),
                                    lambda_hp = 0.004, pt_hp = 1000)$prob)
  f3 <- fit_oc_model("EXP_BERN", d, 1, pr, 1, 0.95, 52, list())
  expect_equal(f3$prob, expbern_post(d$event, d$follow_up, lambda_hp = 0.004,
                                     pt_hp = 1000)$prob)
  expect_true(is.na(f3$rr[["median"]]))
})

test_that("fit_oc_model fits the models of the pooled count", {
  set.seed(6)
  d <- sim_blinded(n = 80, k = 2, accrual = 0, follow_up = 52,
                   par_p = 0.002, par_d = 0.004)
  y <- sum(d$event)
  pr <- list(binbeta = list(prior_c = c(5, 95), prior_d = c(1, 1)),
             canary = list(prior_c = c(5, 95)),
             bppt = list(prior = c(1, 19), crit = 0.05))
  f1 <- fit_oc_model("BINBETA", d, 2, pr, 1.2, 0.9, NULL, list())
  expect_equal(f1$prob, binbeta_post(y, 80, k = 2, prior_c = c(5, 95),
                                     prior_d = c(1, 1), rr0 = 1.2,
                                     details = FALSE)$prob)
  # the critical value of CANARY is rr0 when it is not given
  f2 <- fit_oc_model("CANARY", d, 2, pr, 1.2, 0.9, NULL, list())
  expect_equal(f2$prob, canary_post(y, 80, k = 2, prior_c = c(5, 95),
                                    crit = 1.2, details = FALSE)$prob)
  f3 <- fit_oc_model("BPPT", d, 2, pr, 1.2, 0.9, NULL, list())
  expect_equal(f3$prob, bppt_post(y, n = 80, prior = c(1, 19),
                                  crit = 0.05)$prob)
  expect_identical(f3$signal, f3$prob > 0.9)
  # the Poisson likelihoods use the total time at risk
  pp <- list(canary = list(prior_c = c(2, 2000), likelihood = "poisson"),
             bppt = list(prior = c(1, 1000), crit = 0.001,
                         likelihood = "poisson"))
  f4 <- fit_oc_model("CANARY", d, 2, pp, 1, 0.9, NULL, list())
  expect_equal(f4$prob, canary_post(y, sum(d$time_at_risk), k = 2,
                                    prior_c = c(2, 2000),
                                    likelihood = "poisson", crit = 1,
                                    details = FALSE)$prob)
  f5 <- fit_oc_model("BPPT", d, 2, pp, 1, 0.9, NULL, list())
  expect_equal(f5$prob, bppt_post(y, exposure = sum(d$time_at_risk),
                                  prior = c(1, 1000), crit = 0.001)$prob)
  # the difference keeps the default critical value 0 of canary_post()
  pd <- list(canary = list(prior_c = c(5, 95), metric = "difference"))
  f6 <- fit_oc_model("CANARY", d, 2, pd, 1.2, 0.9, NULL, list())
  expect_identical(f6$rr0, 0)
})

test_that("fit_oc_model applies the rules on the pooled count", {
  set.seed(6)
  d <- sim_blinded(n = 80, k = 2, accrual = 0, follow_up = 52,
                   par_p = 0.002, par_d = 0.004)
  y <- sum(d$event)
  e <- sum(d$time_at_risk)
  rule <- function(model, p) {
    pr <- list(p)
    names(pr) <- tolower(model)
    fit_oc_model(model, d, 2, pr, 1.2, 0.9, NULL, list())
  }
  # critical values just below and just above the log likelihood ratio of
  # the count
  l1 <- dbinom(y, 80, 0.10, log = TRUE) - dbinom(y, 80, 0.05, log = TRUE)
  l2 <- dbinom(y, 80, y / 80, log = TRUE) - dbinom(y, 80, 0.05, log = TRUE)
  l3 <- dpois(y, 0.002 * e, log = TRUE) - dpois(y, 0.001 * e, log = TRUE)
  l4 <- dpois(y, y, log = TRUE) - dpois(y, 0.001 * e, log = TRUE)
  expect_true(min(l1, l2, l3, l4) > 0.1)
  for (delta in c(-0.01, 0.01)) {
    signal <- delta < 0
    f <- rule("SPRT", list(rate0 = 0.05, rate1 = 0.10,
                           llr_crit = l1 + delta))
    expect_identical(f$signal, signal)
    expect_true(is.na(f$prob))
    f <- rule("MAXSPRT", list(rate0 = 0.05, llr_crit = l2 + delta))
    expect_identical(f$signal, signal)
    # the Poisson likelihoods use the total time at risk
    f <- rule("SPRT", list(rate0 = 0.001, rate1 = 0.002,
                           llr_crit = l3 + delta, likelihood = "poisson"))
    expect_identical(f$signal, signal)
    f <- rule("MAXSPRT", list(rate0 = 0.001, llr_crit = l4 + delta,
                              likelihood = "poisson"))
    expect_identical(f$signal, signal)
  }
  # a count below min_events, and no count that gives a signal
  f <- rule("MAXSPRT", list(rate0 = 0.05, llr_crit = 0.1,
                            min_events = y + 1))
  expect_identical(f$signal, FALSE)
  f <- rule("SPRT", list(rate0 = 0.05, rate1 = 0.10, llr_crit = 1000))
  expect_identical(f$signal, FALSE)
})

test_that("fit_oc_model gives MAPBERN and LL_BERN the follow-up time", {
  set.seed(8)
  d <- sim_blinded(n = 60, accrual = 0, follow_up = 1, par_p = 0.2,
                   par_d = 0.6)
  # the subjects with the event have a shorter time at risk
  expect_true(sum(d$time_at_risk) < sum(d$follow_up) - 1)
  pr <- list(mapbern = list(prior_c = c(15, 85)),
             llbern = list(mu_hp = 1.2, sigma_hp = 0.8, pt_hp = 100))
  f1 <- fit_oc_model("MAPBERN", d, 1, pr, 1, 0.95, 1, list())
  p1 <- function(t) mapbern_post(d$event, t, prior_c = c(15, 85))$prob
  expect_equal(f1$prob, p1(d$follow_up))
  expect_gt(abs(p1(d$time_at_risk) - f1$prob), 1e-3)
  # one coarse grid is enough here
  ctrl <- list(LL_BERN = list(check = FALSE))
  f2 <- fit_oc_model("LL_BERN", d, 1, pr, 2, 0.95, 1, ctrl)
  p2 <- function(t) {
    llbern_post(d$event, t, mu_hp = 1.2, sigma_hp = 0.8, pt_hp = 100,
                rr0 = 2, t_star = 1, details = FALSE,
                control = list(check = FALSE))$prob
  }
  expect_equal(f2$prob, p2(d$follow_up), tolerance = 1e-8)
  expect_gt(abs(p2(d$time_at_risk) - f2$prob), 1e-2)
})
