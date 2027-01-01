# Reference values: inst/validation/python/ref_multibin.py (nested adaptive
# quadrature with scipy.integrate.quad) and ref_multibin_limits.py (K1 to K5).

# first example of Lin et al. (2020)
sti <- data.frame(y_c = c(0, 1, 4), n_c = c(118, 102, 80),
                  y_d = c(8, 3, 16), n_d = c(236, 203, 164))
sti_y <- c(5, 6, 2, 7)
sti_n <- c(307, 582, 68, 307)
sti_k <- c(1, 1, 1, 2)
check_reference <- function(fit, prob, quantiles, log_delta) {
  expect_equal(fit$prob, prob, tolerance = 1e-6)
  expect_failure(expect_equal(fit$prob, prob * (1 + 1e-4), tolerance = 1e-6))
  expect_equal(unname(fit$rr[c("lower", "median", "upper")]), quantiles,
               tolerance = 1e-5)
  expect_equal(fit$estimates[["log_delta"]], log_delta, tolerance = 1e-5)
}

test_that("multibin_post matches the reference values for four studies", {
  fit <- multibin_post(y = c(6, 10, 25, 47), n = c(200, 400, 800, 1600),
                       k = 1, prior_c = c(2, 98))
  expect_s3_class(fit, "blindssd_post")
  expect_identical(fit$model, "MULTIBIN")
  expect_equal(fit$prob, 0.7692121710498092, tolerance = 1e-6)
  expect_failure(expect_equal(fit$prob, 0.7692121710498092 * (1 + 1e-4),
                              tolerance = 1e-6))
  expect_equal(unname(fit$rr[c("lower", "median", "upper")]),
               c(0.172947747423795, 1.6745101788866592, 5.239173113461459),
               tolerance = 1e-5)
  expect_true(is.na(fit$rr[["mean"]]))
  expect_equal(unname(fit$estimates["log_delta"]), 0.369402353108627,
               tolerance = 1e-5)
  expect_lt(fit$integration$error, 1e-5)
})

test_that("multibin_post matches the reference values with study priors", {
  fit <- multibin_post(y = c(3, 9), n = c(150, 300), k = c(1, 2),
                       prior_c = rbind(c(2, 98), c(4, 196)),
                       lrr_prior = c(0, 2), rr0 = 1.5)
  expect_equal(fit$prob, 0.4312016377483243, tolerance = 1e-6)
  expect_equal(unname(fit$rr[c("lower", "median", "upper")]),
               c(0.16691008930051165, 1.3252939461633837,
                 4.826140568787256), tolerance = 1e-5)
  expect_equal(unname(fit$estimates["log_delta"]), 0.18961941043329184,
               tolerance = 1e-5)
})

test_that("multibin_post is accurate in the tails of an informative prior", {
  # prior N(0, 0.1^2) of log(delta); the data move the posterior about five
  # prior standard deviations up (G3) or the probabilities down (G4)
  f3 <- multibin_post(y = c(60, 120), n = c(1000, 2000), k = 1,
                      prior_c = rbind(c(20, 1980), c(40, 3960)),
                      lrr_prior = c(0, 0.1), rr0 = 1.5)
  expect_equal(f3$prob, 0.9105855687058478, tolerance = 1e-6)
  expect_equal(unname(f3$rr[c("lower", "median", "upper")]),
               c(1.4104418483834271, 1.7134029102646928, 2.072925906187109),
               tolerance = 1e-6)
  expect_identical(f3$integration$coordinate, "z")
  f4 <- multibin_post(y = c(2, 3), n = c(1000, 2000), k = 1,
                      prior_c = rbind(c(200, 19800), c(400, 39600)),
                      lrr_prior = c(0, 0.1), rr0 = 0.8)
  expect_equal(f4$prob, 0.8888460854122495, tolerance = 1e-6)
  expect_equal(unname(f4$estimates["log_delta"]), -0.10755336138623892,
               tolerance = 1e-6)
})

test_that("multibin_post checks its input", {
  expect_error(multibin_post(y = c(3, 9), n = c(150), prior_c = c(2, 98)),
               "'y'")
  expect_error(multibin_post(y = c(3, 400), n = c(150, 300),
                             prior_c = c(2, 98)), "exceed")
  expect_error(multibin_post(y = c(3, 9), n = c(150, 300),
                             prior_c = matrix(1, 3, 2)), "one row")
  expect_error(multibin_post(y = c(3, 9), n = c(150, 300),
                             prior_c = c(2, 98), lrr_prior = c(0, 0)),
               "standard deviation")
})

test_that("multibin_post gives the posterior distribution function", {
  fit <- multibin_post(y = c(6, 10, 25, 47), n = c(200, 400, 800, 1600),
                       k = 1, prior_c = c(2, 98))
  check_post_cdf(fit, fit$rr)
  # a point of the grid against the probability of a fit with that critical
  # value
  j <- 70L
  f1 <- multibin_post(y = c(6, 10, 25, 47), n = c(200, 400, 800, 1600),
                      k = 1, prior_c = c(2, 98), rr0 = fit$post_cdf$x[j],
                      details = FALSE)
  expect_equal(fit$post_cdf$cdf[j], 1 - f1$prob, tolerance = 1e-8)
  expect_null(f1$post_cdf)
})

test_that("multibin_post matches the reference values for unblinded studies", {
  # U1: the first study has no event with control
  fit <- multibin_post(unblinded = sti)
  expect_identical(fit$model, "MULTIBIN")
  check_reference(fit, 0.9260651846291696,
                  c(0.8333310010978994, 1.7248356630301884,
                    4.033849365310933), 0.5609907098397743)
  expect_identical(fit$data$unblinded, sti)
  expect_null(fit$data$weight)
  expect_null(fit$prior$prior_c)
  # U5: all subjects with study drug of one study had the event
  fit <- multibin_post(4, 40, k = 1, prior_c = c(2, 18), lrr_prior = c(0, 2),
                       rr0 = 2, weight = 0.8,
                       unblinded = data.frame(y_c = c(2, 0), n_c = c(6, 20),
                                              y_d = c(6, 3), n_d = c(6, 25)))
  check_reference(fit, 0.5456057803109013,
                  c(1.082820106236916, 2.0893501142731385, 5.16992229837872),
                  0.7703153237512953)
  # the error estimate does not include the mass outside the region of the
  # integration (control$eps = 1e-8)
  expect_lt(abs(fit$prob - 0.5456057803109013),
            fit$integration$error + 1e-8)
})

test_that("multibin_post matches the reference values for both kinds of studies", {
  # U2: weight 1
  fit <- multibin_post(sti_y, sti_n, k = sti_k, prior_c = c(7, 493),
                       unblinded = sti)
  check_reference(fit, 0.9359589539932714,
                  c(0.878011647627907, 1.563083434782753,
                    2.7576285341771323), 0.4454806378637862)
  expect_identical(fit$data$weight, 1)
  check_post_cdf(fit, fit$rr)
  # U3: weight 0.5 and another prior for each study
  fit <- multibin_post(sti_y, sti_n, k = sti_k,
                       prior_c = rbind(c(7, 493), c(7, 493), c(3, 97),
                                       c(8, 492)), rr0 = 1.5,
                       unblinded = sti, weight = 0.5,
                       prior_c_unblinded = rbind(c(0.5, 0.5), c(1, 1),
                                                 c(2, 38)))
  check_reference(fit, 0.6887641742596413,
                  c(0.9542317233516248, 1.7478975440615419,
                    3.255340880159108), 0.5605790028945821)
  # U4: event AA of the second example of Lin et al. (2020), weight 0.2
  fit <- multibin_post(c(48, 61, 21), c(453, 399, 178), k = c(1, 2, 1),
                       prior_c = c(57, 789), rr0 = 2, weight = 0.2,
                       unblinded = data.frame(y_c = c(6, 14),
                                              n_c = c(120, 179),
                                              y_d = c(27, 27),
                                              n_d = c(230, 195)))
  check_reference(fit, 0.519829538541285,
                  c(1.3499929612899562, 2.020579923502978,
                    3.0292025928985047), 0.7035977011188133)
})

test_that("multibin_post is accurate when the limit 1 / delta matters", {
  group <- function(y_c, n_c, y_d, n_d) {
    data.frame(y_c = y_c, n_c = n_c, y_d = y_d, n_d = n_d)
  }
  # K1: all subjects of a blinded study had the event
  fit <- multibin_post(12, 12, prior_c = c(1, 1))
  check_reference(fit, 0.45097792492846916,
                  c(0.4595911669647375, 0.9825605494706042,
                    1.659168419559294), -0.06067136447105154)
  expect_lt(abs(fit$prob - 0.45097792492846916), 1e-7)
  # K2 and K3: all subjects with control of an unblinded study
  fit <- multibin_post(unblinded = group(10, 10, 10, 10))
  check_reference(fit, 0.4762077606949769,
                  c(0.7379229941051315, 0.9953639783426643,
                    1.3069399014190832), -0.009074364862830905)
  fit <- multibin_post(unblinded = group(10, 10, 4, 10))
  check_reference(fit, 0.0010565969103767483,
                  c(0.134908517891943, 0.3904582213120709,
                    0.7402055803368459), -0.9955999123069551)
  # K5: the density has an unbounded derivative at delta = 1; the error is
  # larger, and the estimate shows it
  fit <- multibin_post(unblinded = group(10, 10, 10, 10),
                       prior_c_unblinded = c(0.5, 0.5))
  d <- abs(fit$prob - 0.2885004744946355)
  expect_lt(d, 1e-4)
  expect_lt(d, fit$integration$error)
})

test_that("multibin_post is accurate for a small shape parameter", {
  # K4: no events
  fit <- multibin_post(0, 200, prior_c = c(0.05, 5))
  check_reference(fit, 0.4531192736858187,
                  c(4.526935382107319e-05, 0.5769578326415069,
                    6786.223446833739), -0.566240304319179)
})

test_that("multibin_post applies the weight to the blinded studies", {
  part <- function(f) c(f$prob, f$rr[-1L], f$estimates)
  # weight 0: the unblinded studies only
  f0 <- multibin_post(sti_y, sti_n, k = sti_k, prior_c = c(7, 493),
                      unblinded = sti, weight = 0)
  expect_equal(part(f0), part(multibin_post(unblinded = sti)),
               tolerance = 1e-12)
  # a small weight gives nearly the same result
  f <- multibin_post(sti_y, sti_n, k = sti_k, prior_c = c(7, 493),
                     unblinded = sti, weight = 1e-6)
  expect_equal(part(f), part(f0), tolerance = 1e-5)
  # the blinded studies twice with weight 0.5 are the studies once
  f1 <- multibin_post(sti_y, sti_n, k = sti_k, prior_c = c(7, 493),
                      unblinded = sti)
  f2 <- multibin_post(rep(sti_y, 2), rep(sti_n, 2), k = rep(sti_k, 2),
                      prior_c = c(7, 493), unblinded = sti, weight = 0.5)
  expect_equal(part(f2), part(f1), tolerance = 1e-10)
  expect_failure(expect_equal(part(f2), part(f0), tolerance = 1e-3))
  # also without unblinded studies
  g1 <- multibin_post(sti_y, sti_n, k = sti_k, prior_c = c(7, 493))
  g2 <- multibin_post(rep(sti_y, 2), rep(sti_n, 2), k = rep(sti_k, 2),
                      prior_c = c(7, 493), weight = 0.5)
  expect_equal(part(g2), part(g1), tolerance = 1e-10)
})

test_that("multibin_post does not depend on the order of the studies", {
  o <- c(3L, 1L, 2L)
  p <- rbind(c(0.5, 0.5), c(1, 1), c(2, 38))
  f1 <- multibin_post(unblinded = sti, prior_c_unblinded = p)
  f2 <- multibin_post(unblinded = sti[o, ], prior_c_unblinded = p[o, ])
  expect_equal(f2$prob, f1$prob, tolerance = 1e-12)
  expect_equal(f2$rr, f1$rr, tolerance = 1e-12)
})

test_that("multibin_post checks the unblinded studies and the weight", {
  both <- function(...) {
    multibin_post(sti_y, sti_n, k = sti_k, prior_c = c(7, 493), ...)
  }
  expect_error(both(unblinded = sti[1:3]), "'unblinded'")
  expect_error(both(unblinded = sti, weight = 1.2), "'weight'")
  expect_error(both(unblinded = sti, weight = -0.1), "'weight'")
  expect_error(both(weight = 0), "positive without unblinded")
  expect_error(both(unblinded = sti, prior_c_unblinded = matrix(1, 2, 2)),
               "'prior_c_unblinded' must be c(a, b) or a matrix",
               fixed = TRUE)
  expect_error(both(prior_c_unblinded = c(1, 1)), "only with 'unblinded'")
  # arguments of blinded studies without these studies
  expect_error(multibin_post(unblinded = sti, prior_c = c(7, 493)),
               "refer to blinded studies")
  expect_error(multibin_post(unblinded = sti, weight = 0.5),
               "refer to blinded studies")
  expect_error(multibin_post(sti_y, sti_n, unblinded = sti), "'prior_c'")
  # the missing argument is named
  expect_error(multibin_post(y = 5, unblinded = sti), "'n' \\(.* must be given")
  expect_error(multibin_post(n = 100, prior_c = c(2, 98)),
               "'y' \\(.* must be given")
})
