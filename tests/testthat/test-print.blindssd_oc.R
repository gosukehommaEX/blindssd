test_that("print.blindssd_oc() shows the summary", {
  b <- bppt_boundary(n = seq(20, 60, by = 20), prior = c(2, 18), crit = 0.10,
                     cutoff = 0.8)
  oc <- bppt_oc(b, rate_c = 0.1, rate_d = c(0.1, 0.2))
  expect_s3_class(oc, "blindssd_oc")
  out <- capture.output(res <- print(oc))
  expect_identical(res, oc)
  expect_match(out[1L], "3 analyses")
  expect_true(any(grepl("rate_pooled", out)))
})
