test_that("plot.blindssd_sim() draws the proportion with a signal by analysis", {
  oc <- small_sim()
  p <- plot(oc)
  expect_true(inherits(p, "ggplot"))
  expect_silent(render_plot(p))
  expect_identical(p$labels$x, "Analysis time")
  expect_identical(p$labels$y, "Proportion of trials with a signal")
  expect_identical(p$theme$legend.position, "bottom")
  # the error bars are plus and minus 1.96 standard errors, cut at 0 and 1
  eb <- ggplot2::layer_data(p, 1L)
  s <- oc$summary
  expect_setequal(paste(eb$ymin, eb$ymax),
                  paste(pmax(s$prob_signal - 1.96 * s$se, 0),
                        pmin(s$prob_signal + 1.96 * s$se, 1)))
  pts <- ggplot2::layer_data(p, 3L)
  expect_setequal(pts$y, s$prob_signal)
  # the models are moved apart by a quarter of 1/20 of the range of the
  # analysis times (26) on each side
  expect_equal(sort(unique(pts$x)), c(26, 26, 52, 52) + c(-1, 1) * 0.325)
  expect_setequal(as.character(pts$colour), c("#000000", "#E69F00"))
})

test_that("plot.blindssd_sim() takes the appearance from its arguments", {
  oc <- small_sim()
  p <- plot(oc, ci = FALSE, title = "BDRIBS", legend_position = "left",
            colors = c("red", "blue"), linetypes = c("solid", "dotted"),
            shapes = c(0, 1), point_size = 1, base_size = 10)
  expect_silent(render_plot(p))
  expect_identical(p$labels$title, "BDRIBS")
  expect_identical(p$theme$legend.position, "left")
  expect_identical(p$theme$text$size, 10)
  # without the error bars, the lines are the first layer
  l <- ggplot2::layer_data(p, 1L)
  pts <- ggplot2::layer_data(p, 2L)
  expect_setequal(as.character(l$linetype), c("solid", "dotted"))
  expect_setequal(as.character(pts$colour), c("red", "blue"))
  expect_setequal(pts$shape, c(0, 1))
  expect_error(plot(oc, ci = "yes"), "'ci'")
  expect_error(plot(oc, shapes = 1), "'shapes'")
})
