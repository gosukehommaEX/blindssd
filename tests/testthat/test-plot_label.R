test_that("plot_label() converts the labels into plotmath expressions", {
  lab <- function(rr_label, rate_name = NULL) {
    plot_label(list(rr_label = rr_label, rate_name = rate_name))
  }
  expect_identical(lab("r"), quote(r))
  expect_identical(lab("delta"), quote(delta))
  expect_identical(lab("R"), quote(R))
  expect_identical(lab("theta"), quote(theta))
  expect_identical(lab("theta_d", "theta_d"), quote(theta[d]))
  expect_identical(lab("lambda_d", "lambda_d"), quote(lambda[d]))
  expect_identical(lab("pi_d", "pi_d"), quote(pi[d]))
  expect_identical(lab("rr", "theta_d"), quote(theta[d] / theta[c]))
  expect_identical(lab("rr", "pi_d"), quote(pi[d] / pi[c]))
  expect_identical(lab("RR(t_star)"), quote(RR(t^"*")))
  # the labels of the fitted models
  d <- data_e1()
  e <- exptime_post(d$y, d$t, k = 2, prior_c = c(30, 1500),
                    prior_d = c(2, 70), details = FALSE)
  expect_identical(plot_label(e), quote(r))
  dm <- data_m1()
  m <- mapbern_post(dm$y, dm$t, k = 3, prior_c = mix_m1(), details = FALSE)
  expect_identical(plot_label(m), quote(pi[d] / pi[c]))
})
