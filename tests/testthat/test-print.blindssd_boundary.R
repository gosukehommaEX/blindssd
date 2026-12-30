test_that("print.blindssd_boundary() shows the method and the counts", {
  b <- bppt_boundary(n = c(20, 40), prior = c(2, 18), crit = 0.10,
                     cutoff = 0.8)
  expect_s3_class(b, "blindssd_boundary")
  out <- capture.output(res <- print(b))
  expect_identical(res, b)
  expect_identical(out[1L], "Smallest event count with a signal (BPPT)")
  expect_true(any(grepl("y_crit", out)))
  expect_false(any(grepl("attr", out)))
  s <- signal_count(n = 100, method = "canary", prior_c = c(20, 980),
                    cutoff = 0.8)
  expect_s3_class(s, "blindssd_boundary")
  expect_match(capture.output(print(s))[1L], "CANARY")
  # a subset keeps the class but may lose the method
  expect_match(capture.output(print(b[1L, ]))[1L],
               "^Smallest event count with a signal")
})

test_that("print.blindssd_boundary() shows the critical value of the rules", {
  b <- sprt_boundary(n = c(40, 80), rate0 = 0.05, rate1 = 0.075)
  out <- capture.output(print(b))
  expect_identical(out[1L], "Smallest event count with a signal (SPRT)")
  expect_identical(out[2L], "Critical value of the log likelihood ratio: 2.89")
  expect_false(any(grepl("under rate0|attr", out)))
  b <- maxsprt_boundary(n = seq(40, 400, by = 40), rate0 = 0.05)
  out <- capture.output(res <- print(b))
  expect_identical(res, b)
  expect_identical(out[1L], "Smallest event count with a signal (MaxSPRT)")
  expect_identical(out[2L],
                   "Critical value of the log likelihood ratio: 2.519")
  expect_identical(out[3L], paste("Probability of a signal at any planned",
                                  "analysis under rate0: 0.048"))
  expect_length(out, 14L)
  expect_false(any(grepl("attr", out)))
})
