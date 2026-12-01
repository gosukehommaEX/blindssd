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
