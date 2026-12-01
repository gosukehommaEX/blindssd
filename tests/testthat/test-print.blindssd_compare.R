test_that("print.blindssd_compare() shows the proportions with a signal", {
  cmp <- small_compare()
  out <- capture.output(res <- print(cmp))
  expect_identical(res, cmp)
  expect_match(out[1L], "20 simulated trials")
  expect_match(out[1L], "seed 11")
  expect_true(any(grepl("look1", out)))
  expect_true(any(grepl("harm", out)))
})
