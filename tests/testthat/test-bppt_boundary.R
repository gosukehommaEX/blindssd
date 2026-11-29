# Expected values: inst/validation/python/ref_sequential.py (cases B1, B3
# and B4: every count evaluated from 0 upwards).

test_that("bppt_boundary() matches the counts of ref_sequential.py", {
  b <- bppt_boundary(n = seq(20, 198, by = 2), prior = c(2, 18),
                     crit = 0.10, cutoff = 0.8)
  expect_identical(names(b), c("n", "y_crit", "prob", "prob_below"))
  expect_equal(b$y_crit,
               c(4, 5, 5, 5, 5, 6, 6, 6, 6, 7, 7, 7, 7, 7, 8, 8, 8, 8, 9, 9,
                 9, 9, 10, 10, 10, 10, 10, 11, 11, 11, 11, 12, 12, 12, 12,
                 12, 13, 13, 13, 13, 14, 14, 14, 14, 15, 15, 15, 15, 15, 16,
                 16, 16, 16, 16, 17, 17, 17, 17, 18, 18, 18, 18, 18, 19, 19,
                 19, 19, 20, 20, 20, 20, 20, 21, 21, 21, 21, 22, 22, 22, 22,
                 22, 23, 23, 23, 23, 24, 24, 24, 24, 24))
  b <- bppt_boundary(exposure = seq(10, 300, by = 10),
                     prior = c(0.001, 0.001), crit = 0.0045, cutoff = 0.8)
  expect_identical(names(b)[1L], "exposure")
  expect_equal(b$y_crit,
               c(1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 3, 3,
                 3, 3, 3, 3, 3, 3, 3, 3, 3, 3))
})

test_that("the probabilities of bppt_boundary() bracket the cutoff", {
  b <- bppt_boundary(n = c(40, 100, 198), prior = c(4, 36), crit = 0.1,
                     cutoff = 0.9)
  expect_true(all(b$prob > 0.9))
  expect_true(all(b$prob_below <= 0.9))
  expect_equal(b$prob, pbeta(0.1, 4 + b$y_crit, 36 + b$n - b$y_crit,
                             lower.tail = FALSE))
  expect_equal(b$prob_below,
               pbeta(0.1, 3 + b$y_crit, 37 + b$n - b$y_crit,
                     lower.tail = FALSE))
  b <- bppt_boundary(exposure = c(5, 50, 500), prior = c(0.5, 10),
                     crit = 0.02, cutoff = 0.95)
  expect_true(all(b$prob > 0.95))
  expect_true(all(b$prob_below <= 0.95))
  expect_equal(b$prob, pgamma(0.02, 0.5 + b$y_crit, 10 + b$exposure,
                              lower.tail = FALSE))
})

test_that("bppt_boundary() gives NA when no count gives a signal", {
  b <- bppt_boundary(n = c(1, 2, 5, 10, 20), prior = c(1, 1), crit = 0.5,
                     cutoff = 0.99)
  expect_equal(b$y_crit, c(NA, NA, NA, 9, 16))
  expect_equal(b$prob[1L], pbeta(0.5, 2, 1, lower.tail = FALSE))
  expect_true(all(is.na(b$prob_below[1:3])))
})

test_that("a count of 0 can give a signal", {
  b <- bppt_boundary(n = 1, prior = c(1, 1), crit = 0.001, cutoff = 0.5)
  expect_identical(b$y_crit, 0)
  expect_true(is.na(b$prob_below))
  b <- bppt_boundary(exposure = 1, prior = c(5, 1), crit = 0.1, cutoff = 0.5)
  expect_identical(b$y_crit, 0)
})

test_that("bppt_boundary() checks its arguments", {
  expect_error(bppt_boundary(prior = c(1, 1), crit = 0.1), "exactly one")
  expect_error(bppt_boundary(n = 2.5, prior = c(1, 1), crit = 0.1), "'n'")
  expect_error(bppt_boundary(n = 10, prior = c(1, 1), crit = 0.1,
                             cutoff = 1), "'cutoff'")
  expect_error(bppt_boundary(exposure = 10, prior = c(1, 1), crit = -1),
               "'crit'")
})
