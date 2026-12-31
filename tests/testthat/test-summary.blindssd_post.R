test_that("summary.blindssd_post returns a one-row data frame", {
  fit <- bdribs_post(y = 5, exposure = 500, k = 2, lambda_hp = 18 / 4000,
                     pt_hp = 4000)
  s <- summary(fit)
  expect_s3_class(s, "data.frame")
  expect_identical(nrow(s), 1L)
  expect_identical(s$model, "BDRIBS")
  expect_equal(s$prob, fit$prob)
  expect_equal(s$rr_median, fit$rr[["median"]])
  expect_true(is.na(s$ip_placebo))
  fit2 <- bdribs_post(y = 5, exposure = 500, k = 2, lambda_hp = 18 / 4000,
                      pt_hp = 4000, t_star = 1)
  expect_equal(summary(fit2)$ip_drug, fit2$incidence[["drug"]])
})

test_that("summary.blindssd_post gives the decision and its settings", {
  cols <- c("model", "quantity", "crit", "prob", "cutoff", "signal",
            "rr_mean", "rr_median", "rr_lower", "rr_upper", "ip_placebo",
            "ip_drug", "ip_difference", "error")
  f1 <- canary_post(y = 12, n = 100, k = 1, prior_c = c(1, 49),
                    metric = "difference", crit = 0.02, cutoff = 0.9)
  f2 <- bppt_post(y = 3, n = 50, prior = c(1, 9), crit = 0.1)
  s <- rbind(summary(f1), summary(f2))
  expect_identical(names(s), cols)
  expect_identical(s$quantity, c("D", "theta"))
  expect_equal(s$crit, c(0.02, 0.1))
  expect_equal(s$cutoff, c(0.9, 0.95))
  expect_identical(s$signal, c(TRUE, FALSE))
  expect_equal(s$error, c(f1$integration$error, f2$integration$error))
})
