test_that("plot.blindssd_chart() draws the quantiles divided by n", {
  ch <- count_chart(n = seq(100, 1000, by = 100), prior_c = c(52, 348),
                    prior_d = c(13, 87))
  p <- plot(ch)
  expect_true(inherits(p, "ggplot"))
  expect_silent(render_plot(p))
  expect_identical(p$labels$x, "Number of subjects")
  expect_identical(p$labels$y, "Total event count / number of subjects")
  s <- ggplot2::layer_data(p, 1L)
  expect_equal(sort(s$y), sort(c(ch$q0.5, ch$q0.95) / ch$n))
  expect_identical(p$scales$get_scales("colour")$labels,
                   c("50% quantile", "95% quantile"))
})

test_that("plot.blindssd_chart() labels the exposure of the Poisson chart", {
  cp <- count_chart(n = c(100, 500, 1000), prior_c = c(59.2, 455.4),
                    likelihood = "poisson", probs = c(0.5, 0.9, 0.95))
  p <- plot(cp, colors = c("black", "red", "blue"), base_size = 12,
            legend_position = "top")
  expect_silent(render_plot(p))
  expect_identical(p$labels$x, "Exposure")
  expect_identical(p$labels$y, "Total event count / exposure")
  expect_identical(p$theme$text$size, 12)
  s <- ggplot2::layer_data(p, 1L)
  expect_setequal(as.character(s$colour), c("black", "red", "blue"))
  expect_identical(p$scales$get_scales("linetype")$labels,
                   c("50% quantile", "90% quantile", "95% quantile"))
  expect_warning(plot(cp, ylim = c(0, 0.3)), "not used: ylim")
})
