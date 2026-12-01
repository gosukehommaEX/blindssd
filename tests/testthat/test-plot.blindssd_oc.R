test_that("plot.blindssd_oc() draws the probability of a signal so far", {
  b <- bppt_boundary(n = seq(20, 100, by = 10), prior = c(2, 18),
                     crit = 0.10, cutoff = 0.8)
  oc <- bppt_oc(b, rate_c = 0.1, rate_d = c(0.1, 0.2))
  p <- plot(oc)
  expect_true(inherits(p, "ggplot"))
  expect_silent(render_plot(p))
  expect_identical(p$labels$x, "Number of subjects")
  expect_identical(p$labels$y, "Probability of a signal so far")
  expect_identical(p$theme$legend.position, "bottom")
  s <- ggplot2::layer_data(p, 1L)
  expect_equal(s$y, oc$by_look$prob_cum)
  # one color and line type for each scenario, labeled by its rates
  expect_identical(as.character(s$colour[s$x == 20]),
                   c("#000000", "#E69F00"))
  expect_identical(as.character(s$linetype[s$x == 20]),
                   c("solid", "dashed"))
  expect_identical(p$scales$get_scales("colour")$labels,
                   c("control 0.1, study drug 0.1",
                     "control 0.1, study drug 0.2"))
})

test_that("plot.blindssd_oc() takes the appearance from its arguments", {
  e <- bppt_boundary(exposure = c(50, 100, 200), prior = c(0.5, 50),
                     crit = 0.01, cutoff = 0.9)
  oe <- bppt_oc(e, rate_c = 0.01, rate_d = c(0.01, 0.03))
  p <- plot(oe, title = "Ball (2011)", legend_position = "right",
            colors = c("red", "blue"), linetypes = c("dotted", "solid"),
            linewidth = 1.2)
  expect_silent(render_plot(p))
  expect_identical(p$labels$x, "Exposure")
  expect_identical(p$labels$title, "Ball (2011)")
  expect_identical(p$theme$legend.position, "right")
  s <- ggplot2::layer_data(p, 1L)
  expect_setequal(as.character(s$colour), c("red", "blue"))
  expect_setequal(as.character(s$linetype), c("dotted", "solid"))
  expect_identical(unique(s$linewidth), 1.2)
  expect_error(plot(oe, colors = "red"), "'colors'")
})
