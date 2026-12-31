# A call with settings for all models; each test changes one element.
oc_args <- function(...) {
  x <- list(design = list(n = 20, accrual = 0, follow_up = 1, par_p = 0.1,
                          par_d = 0.1),
            models = c("BDRIBS1", "EXP_BERN", "LL_BERN", "EXPTIME",
                       "MAPBERN", "BINBETA", "CANARY", "BPPT", "SPRT",
                       "MAXSPRT"),
            priors = list(bdribs = list(lambda_hp = 0.1, pt_hp = 50),
                          llbern = list(mu_hp = 2, sigma_hp = 1, pt_hp = 50),
                          exptime = list(prior_c = c(5, 50),
                                         prior_d = c(1, 10)),
                          mapbern = list(prior_c = c(5, 50)),
                          binbeta = list(prior_c = c(5, 50),
                                         prior_d = c(1, 1)),
                          canary = list(prior_c = c(5, 50)),
                          bppt = list(prior = c(1, 9), crit = 0.1),
                          sprt = list(rate0 = 0.1, rate1 = 0.2),
                          maxsprt = list(rate0 = 0.1, llr_crit = 2)),
            rr0 = 1, cutoff = 0.95, t_star = 1, control = list())
  new <- list(...)
  x[names(new)] <- new
  x
}
check <- function(...) do.call(check_oc_args, oc_args(...))
with_prior <- function(name, value) {
  pr <- oc_args()$priors
  pr[[name]] <- value
  check(priors = pr)
}

test_that("check_oc_args accepts complete settings and gives the models", {
  all_models <- c("BDRIBS1", "BDRIBS2", "EXP_BERN", "LL_BERN", "EXPTIME",
                  "MAPBERN", "BINBETA", "CANARY", "BPPT", "SPRT", "MAXSPRT")
  expect_identical(check(), all_models)
})

test_that("check_oc_args finds wrong names in the design", {
  d <- oc_args()$design
  # do.call() would complete these names or use them without a message
  expect_error(check(design = c(d, list(analysis = 1))),
               "Unknown element(s) in 'design': analysis", fixed = TRUE)
  expect_error(check(design = c(d, list(2))), "must be named")
  expect_error(check(design = c(d, list(n = 30))), "must be different")
  expect_error(check(design = "x"), "'design' must be a list")
})

test_that("check_oc_args checks the models", {
  expect_error(check(models = "BDRIBS"), "subset of BDRIBS1, BDRIBS2")
  expect_error(check(models = c("BPPT", "BPPT")), "more than once")
  expect_error(check(models = character(0)), "subset")
})

test_that("check_oc_args finds wrong names in the priors", {
  pr <- oc_args()$priors
  names(pr)[names(pr) == "bdribs"] <- "BDRIBS1"
  expect_error(check(priors = pr), "Unknown element(s) in 'priors': BDRIBS1",
               fixed = TRUE)
  expect_error(with_prior("bdribs", list(lambda = 0.1, pt_hp = 50)),
               "Unknown element(s) in 'priors$bdribs': lambda", fixed = TRUE)
  expect_error(with_prior("bdribs", c(0.1, 50)),
               "'priors$bdribs' must be a list", fixed = TRUE)
  expect_error(check(priors = 1), "'priors' must be a list")
})

test_that("check_oc_args finds missing settings", {
  expect_error(with_prior("bdribs", NULL), "must contain: bdribs")
  expect_error(with_prior("bdribs", list(lambda_hp = 0.1)),
               "'priors$bdribs' must contain 'lambda_hp' and 'pt_hp'",
               fixed = TRUE)
  expect_error(with_prior("maxsprt", list(rate0 = 0.1)),
               "maxsprt_boundary", fixed = TRUE)
  # EXP_BERN uses its own settings when they are given
  pr <- list(expbern = list(lambda_hp = 0.1, pt_hp = 50))
  expect_silent(check(models = "EXP_BERN", priors = pr))
  expect_error(check(models = c("EXP_BERN", "BDRIBS1"), priors = pr),
               "must contain: bdribs")
  # a model without settings that is not used needs none
  expect_silent(check(models = "BPPT",
                      priors = list(bppt = list(prior = c(1, 9),
                                                crit = 0.1))))
})

test_that("check_oc_args checks the values that select a method", {
  expect_error(with_prior("canary", list(prior_c = c(1, 9),
                                         likelihood = "pois")),
               "'priors$canary$likelihood'", fixed = TRUE)
  expect_error(with_prior("canary", list(prior_c = c(1, 9),
                                         metric = "diff")),
               "'priors$canary$metric'", fixed = TRUE)
})

test_that("check_oc_args checks the thresholds, t_star and control", {
  expect_error(check(rr0 = 0), "'rr0'")
  expect_error(check(cutoff = 95), "'cutoff'")
  expect_error(check(t_star = -1), "'t_star'")
  a <- oc_args()
  a["t_star"] <- list(NULL)
  expect_error(do.call(check_oc_args, a), "'t_star' must be given")
  expect_error(check(control = list(n_x = 20)),
               "Unknown element(s) in 'control': n_x", fixed = TRUE)
  expect_error(check(control = list(EXPTIME = 20)), "must be a list")
  expect_silent(check(control = list(EXPTIME = list(check = FALSE))))
})
