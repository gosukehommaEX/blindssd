test_that("plot.blindssd_post() draws the posterior density with ggplot2", {
  fit <- bdribs_post(y = 5, exposure = 500, k = 2, lambda_hp = 18 / 4000,
                     pt_hp = 4000)
  p <- plot(fit)
  expect_true(inherits(p, "ggplot"))
  expect_silent(render_plot(p))
  expect_identical(p$labels$x[[1L]], quote(r))
  expect_identical(p$labels$y, "Posterior density")
  expect_null(p$labels$title)
  expect_identical(p$theme$legend.position, "bottom")
  expect_identical(p$theme$legend.box, "vertical")
  # the shaded area above the critical value is the integral of the density
  # from rr0 to the end of the grid
  a <- ggplot2::layer_data(p, 1L)
  pc <- fit$post_cdf
  expect_equal(min(a$x), fit$rr0)
  area <- sum(diff(a$x) * (a$ymax[-1L] + a$ymax[-nrow(a)]) / 2)
  target <- pc$cdf[nrow(pc)] - (1 - fit$prob)
  expect_equal(area, target, tolerance = 1e-3)
  expect_failure(expect_equal(area, target + 0.01, tolerance = 1e-3))
  # the critical value (solid) and the limits of the credible interval
  # (dashed)
  v <- ggplot2::layer_data(p, 3L)
  expect_equal(v$xintercept,
               c(fit$rr0, unname(fit$rr[c("lower", "upper")])))
  expect_identical(as.character(v$colour),
                   c("#D55E00", "#0072B2", "#0072B2"))
  expect_identical(as.character(v$linetype), c("solid", "dashed", "dashed"))
  # the legend writes the probability as an expression
  lab <- p$scales$get_scales("fill")$labels
  expect_true(is.expression(lab))
  expect_identical(lab[[1L]],
                   bquote(P(r > .(format(signif(fit$rr0, 4))) ~ "|" ~ data) ==
                            .(format(signif(fit$prob, 3)))))
})

test_that("plot.blindssd_post() draws the posterior distribution function", {
  fit <- bdribs_post(y = 5, exposure = 500, k = 2, lambda_hp = 18 / 4000,
                     pt_hp = 4000)
  p <- plot(fit, type = "cdf", title = "BDRIBS")
  expect_silent(render_plot(p))
  expect_identical(p$labels$title, "BDRIBS")
  expect_identical(p$labels$y, "Posterior distribution function")
  l <- ggplot2::layer_data(p, 1L)
  expect_true(all(l$y >= 0 & l$y <= 1))
  expect_true(all(diff(l$y) >= -1e-12))
  # the segment from the distribution function at rr0 to 1 is the posterior
  # probability above rr0
  s <- ggplot2::layer_data(p, 3L)
  expect_equal(s$y, 1 - fit$prob, tolerance = 1e-6)
  expect_equal(s$yend, 1)
  expect_identical(as.character(s$colour), "#56B4E9")
  # the critical value, the probability and the interval in one legend
  lab <- p$scales$get_scales("colour")$labels
  expect_length(lab, 3L)
  expect_identical(lab[[1L]], "Critical value 1")
  expect_identical(lab[[3L]], "95% credible interval")
})

test_that("plot.blindssd_post() takes the appearance from its arguments", {
  fit <- bdribs_post(y = 5, exposure = 500, k = 2, lambda_hp = 18 / 4000,
                     pt_hp = 4000)
  p <- plot(fit, fill = FALSE, xlab = "Rate ratio", base_size = 14,
            legend_position = "top",
            colors = c("grey20", "red", "blue", "orange"),
            linetypes = c("solid", "dotted", "longdash"), linewidth = 1)
  expect_silent(render_plot(p))
  expect_identical(p$labels$x, "Rate ratio")
  expect_identical(p$theme$legend.position, "top")
  expect_identical(p$theme$text$size, 14)
  expect_null(p$scales$get_scales("fill"))
  # without the shaded area, the curve is the first layer
  l <- ggplot2::layer_data(p, 1L)
  expect_identical(unique(as.character(l$colour)), "grey20")
  expect_identical(unique(l$linewidth), 1)
  v <- ggplot2::layer_data(p, 2L)
  expect_identical(as.character(v$colour), c("red", "blue", "blue"))
  expect_identical(as.character(v$linetype),
                   c("dotted", "longdash", "longdash"))
  q <- plot(fit, legend_position = "none")
  expect_identical(q$theme$legend.position, "none")
  expect_silent(render_plot(q))
  expect_error(plot(fit, colors = "red"), "'colors'")
  expect_error(plot(fit, legend_position = "middle"))
  expect_error(plot(fit, fill = NA), "'fill'")
  expect_error(plot(fit, base_size = 0), "'base_size'")
  expect_error(plot(fit, type = "histogram"))
  expect_warning(plot(fit, main = "BDRIBS"), "not used: main")
})

test_that("plot.blindssd_post() writes the tested quantity as an expression", {
  d <- data_e1()
  e <- exptime_post(d$y, d$t, k = 2, prior_c = c(30, 1500),
                    prior_d = c(2, 70), rate0 = 0.03)
  bb <- binbeta_post(y = 40, n = 300, k = 1, prior_c = c(31, 271),
                     prior_d = c(1, 1))
  b <- bppt_post(y = 1, n = 256, prior = c(1, 1), crit = 0.0022,
                 cutoff = 0.8)
  cd <- canary_post(y = 12, n = 100, k = 1, prior_c = c(1, 49),
                    metric = "difference", crit = 0.02)
  pe <- plot(e)
  pb <- plot(bb)
  expect_identical(pe$labels$x[[1L]], quote(lambda[d]))
  expect_identical(pb$labels$x[[1L]], quote(theta[d] / theta[c]))
  expect_identical(plot(b)$labels$x[[1L]], quote(theta))
  expect_identical(plot(cd)$labels$x[[1L]], quote(D))
  expect_identical(pb$scales$get_scales("fill")$labels[[1L]],
                   bquote(P(theta[d] / theta[c] > "1" ~ "|" ~ data) ==
                            .(format(signif(bb$prob, 3)))))
  # with rate0, the critical value and the interval of the study drug rate
  v <- ggplot2::layer_data(pe, 3L)
  expect_equal(v$xintercept, c(0.03, unname(e$rate[c("lower", "upper")])))
  for (p in list(pe, plot(e, type = "cdf"), pb, plot(b), plot(cd))) {
    expect_silent(render_plot(p))
  }
})

test_that("plot.blindssd_post() shows a density with a lower limit next to 0", {
  # a posterior with 3% of its mass at 0, as for LL_BERN when the study drug
  # incidence may be 0: the lower limit of the interval is next to 0
  cdf <- function(x) 0.03 + 0.97 * plnorm(x, 0.7, 0.8)
  upper <- qlnorm((0.975 - 0.03) / 0.97, 0.7, 0.8)
  fit <- structure(list(model = "LL_BERN", prob = 1 - cdf(1),
                        rr = c(mean = NA, median = NA, lower = 1e-28,
                               upper = upper),
                        rr_label = "RR(t_star)", rr0 = 1, level = 0.95,
                        post_cdf = post_grid(cdf, 1e-28, upper, 1,
                                             n = 41L)),
                   class = "blindssd_post")
  expect_identical(fit$post_cdf$x[1:2], c(0, 1e-28))
  p <- plot(fit)
  expect_silent(render_plot(p))
  expect_identical(p$labels$x[[1L]], quote(RR(t^"*")))
  # the point 0 is not used, so that the density follows the continuous part
  # (maximum 0.33) instead of the slope 3e26 of the distribution function
  # between 0 and 1e-28
  dens <- ggplot2::layer_data(p, 2L)
  top <- 0.97 * dlnorm(exp(0.7 - 0.8^2), 0.7, 0.8)
  expect_equal(max(dens$y), top, tolerance = 0.05)
  expect_identical(min(dens$x), 1e-28)
  # the distribution function starts at the lower limit with the mass at 0
  l <- ggplot2::layer_data(plot(fit, type = "cdf"), 1L)
  expect_identical(min(l$x), 1e-28)
  expect_equal(l$y[1L], 0.03)
})

test_that("plot.blindssd_post() draws the density from the CDF", {
  # the posterior of bppt_post() is Beta(2, 256): the plotted density is
  # within 1% of the maximum of the closed form; a slightly different
  # density is not
  b <- bppt_post(y = 1, n = 256, prior = c(1, 1), crit = 0.0022,
                 cutoff = 0.8)
  l <- ggplot2::layer_data(plot(b, fill = FALSE), 1L)
  top <- dbeta(1 / 256, 2, 256)
  expect_lt(max(abs(l$y - dbeta(l$x, 2, 256))) / top, 0.01)
  expect_gt(max(abs(l$y - dbeta(l$x, 2, 250))) / top, 0.01)
  # the distribution function is monotone and within 1e-4 of the closed form
  g <- ggplot2::layer_data(plot(b, type = "cdf"), 1L)
  expect_true(all(diff(g$y) >= -1e-12))
  expect_lt(max(abs(g$y - pbeta(g$x, 2, 256))), 1e-4)
})

test_that("plot.blindssd_post() needs the distribution function of details", {
  fit <- bdribs_post(y = 5, exposure = 500, k = 2, lambda_hp = 18 / 4000,
                     pt_hp = 4000, details = FALSE)
  expect_null(fit$post_cdf)
  expect_error(plot(fit), "details = TRUE")
})
