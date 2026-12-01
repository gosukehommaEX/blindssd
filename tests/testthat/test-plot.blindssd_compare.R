test_that("plot.blindssd_compare() draws the proportions with a signal", {
  cmp <- small_compare()
  p <- plot(cmp)
  expect_true(inherits(p, "ggplot"))
  expect_silent(render_plot(p))
  expect_identical(p$labels$x, "Scenario")
  expect_identical(p$labels$y, "Proportion with a signal at any analysis")
  pts <- ggplot2::layer_data(p, 2L)
  key <- paste(match(cmp$any$scenario, cmp$scenarios), cmp$any$prob_any)
  expect_setequal(paste(pts$x, pts$y), key)
  # one color, line type and shape for each model
  expect_setequal(as.character(pts$colour), c("#000000", "#E69F00"))
  expect_setequal(pts$shape, c(16, 17))
  expect_identical(p$scales$get_scales("shape")$labels, cmp$models)
})

test_that("plot.blindssd_compare() draws one analysis against given values", {
  cmp <- small_compare()
  p <- plot(cmp, which = 2, at = c(1, 1.43), xlab = "Hazard ratio",
            colors = c("red", "blue"), shapes = c(1, 2), point_size = 3)
  expect_silent(render_plot(p))
  expect_identical(p$labels$x, "Hazard ratio")
  expect_identical(p$labels$y, "Proportion with a signal at analysis 2")
  pts <- ggplot2::layer_data(p, 2L)
  s2 <- cmp$summary[cmp$summary$look == 2, ]
  expect_setequal(paste(pts$x, pts$y),
                  paste(c(1, 1.43)[match(s2$scenario, cmp$scenarios)],
                        s2$prob_signal))
  expect_setequal(as.character(pts$colour), c("red", "blue"))
  expect_setequal(pts$shape, c(1, 2))
  expect_identical(unique(pts$size), 3)
  expect_error(plot(cmp, which = 3), "no analysis 3")
  expect_error(plot(cmp, at = 1), "'at'")
})
