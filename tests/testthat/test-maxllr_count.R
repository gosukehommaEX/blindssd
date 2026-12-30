test_that("maxllr_count() gives the smallest count that reaches the value", {
  size <- c(5, 40, 137, 1000)
  for (crit in c(0.01, 1, 2.5, 6)) {
    y <- maxllr_count(crit, size, 0.05)
    # every count from 0 upwards
    direct <- vapply(size, function(s) {
      which(count_llr(0:s, s, 0.05) >= crit)[1L] - 1
    }, numeric(1))
    expect_equal(y, direct)
    e <- maxllr_count(crit, size, 0.05, binomial = FALSE)
    direct <- vapply(size, function(s) {
      which(count_llr(0:1000, s, 0.05, binomial = FALSE) >= crit)[1L] - 1
    }, numeric(1))
    expect_equal(e, direct)
  }
})

test_that("maxllr_count() uses the smallest count of events", {
  expect_equal(maxllr_count(2.5, c(10, 40, 400), 0.05, min_events = 7),
               c(7, 7, 31))
  expect_equal(maxllr_count(2.5, c(4, 7), 0.05, min_events = 7), c(NA, 7))
  # no count reaches the value: 2 of 2 subjects give 2 * log(1 / 0.3)
  expect_equal(maxllr_count(2.5, c(2, 3), 0.3), c(NA, 3))
})

test_that("a critical value equal to an attained value gives its count", {
  for (y in c(6, 10, 25)) {
    expect_equal(maxllr_count(count_llr(y, 100, 0.05), 100, 0.05), y)
    crit <- count_llr(y, 100, 0.05, binomial = FALSE)
    expect_equal(maxllr_count(crit, 100, 0.05, binomial = FALSE), y)
  }
})
