test_that("plot.blindssd_boundary() draws the boundary with a point per look", {
  b <- bppt_boundary(n = seq(20, 100, by = 10), prior = c(2, 18),
                     crit = 0.10, cutoff = 0.8)
  p <- plot(b)
  expect_true(inherits(p, "ggplot"))
  expect_silent(render_plot(p))
  expect_identical(p$labels$x, "Number of subjects")
  expect_identical(p$labels$y, "Smallest count with a signal")
  # the step function and a point at each number of subjects, also at the
  # last one
  s <- ggplot2::layer_data(p, 1L)
  pts <- ggplot2::layer_data(p, 2L)
  expect_equal(s$x, b$n)
  expect_equal(pts$x, b$n)
  expect_equal(pts$y, b$y_crit)
  expect_identical(unique(as.character(pts$colour)), "#000000")
  expect_identical(unique(pts$shape), 16)
})

test_that("plot.blindssd_boundary() takes the scale and the appearance", {
  b <- bppt_boundary(n = seq(20, 100, by = 10), prior = c(2, 18),
                     crit = 0.10, cutoff = 0.8)
  e <- bppt_boundary(exposure = c(10, 50, 100), prior = c(0.5, 50),
                     crit = 0.01, cutoff = 0.9)
  p <- plot(b, scale = "proportion", colors = "red", linetypes = "dashed",
            linewidth = 1, point_size = 3, shapes = 17, title = "BPPT",
            base_size = 9)
  expect_silent(render_plot(p))
  expect_identical(p$labels$y, "Smallest proportion with a signal")
  expect_identical(p$labels$title, "BPPT")
  expect_identical(p$theme$text$size, 9)
  s <- ggplot2::layer_data(p, 1L)
  pts <- ggplot2::layer_data(p, 2L)
  expect_equal(pts$y, b$y_crit / b$n)
  expect_identical(unique(as.character(s$linetype)), "dashed")
  expect_identical(unique(s$linewidth), 1)
  expect_identical(unique(as.character(pts$colour)), "red")
  expect_identical(unique(pts$shape), 17)
  expect_identical(unique(pts$size), 3)
  q <- plot(e, scale = "proportion")
  expect_silent(render_plot(q))
  expect_identical(q$labels$x, "Exposure")
  expect_identical(q$labels$y, "Smallest rate with a signal")
  expect_error(plot(b, scale = "rate"))
  expect_error(plot(b, point_size = -1), "'point_size'")
  expect_error(plot(b, colors = character(0)), "'colors'")
})
