# The likelihood of an arm times a Beta(s1, s2) density, integrated with the
# grid, against closed forms.

arm_integral <- function(g, s1, s2) {
  L <- s1 * g$l1 + s2 * g$l0 + g$lw
  if (!is.null(g$tail)) {
    r <- s2 + g$tail[["t0"]]
    L <- c(L, -r * g$tail[["z"]] - log(r))
  }
  max(L) + log(sum(exp(L - max(L))))
}

test_that("map_arm_grid gives the Beta integral for one unit of follow-up", {
  for (cs in list(c(3, 10), c(1, 40), c(9, 10), c(10, 10))) {
    e <- cs[1L]
    g <- map_arm_grid(rep(c(1, 0), c(e, cs[2L] - e)), rep(1, cs[2L]), 16L,
                      size = 50)
    for (s2 in c(3, 0.2, 0.01)) {
      expect_equal(arm_integral(g, 0.5, s2),
                   lbeta(0.5 + e, s2 + cs[2L] - e), tolerance = 1e-8)
    }
  }
})

test_that("map_arm_grid resolves Beta densities up to the given size", {
  # one event among 20 subjects, and a Beta density with a standard deviation
  # of logit(pi) of about 0.06
  g <- map_arm_grid(rep(c(1, 0), c(1, 19)), rep(1, 20), 16L, size = 3000)
  for (s1 in c(3, 30, 300, 1500)) {
    expect_equal(arm_integral(g, s1, 3000 - s1),
                 lbeta(s1 + 1, 3000 - s1 + 19), tolerance = 1e-10)
  }
})

test_that("map_arm_grid is exact for events with a short follow-up", {
  # one subject with the event after the time t:
  # B(s1, s2) - B(s1, s2 + t)
  for (t in c(1, 0.05, 0.001)) {
    g <- map_arm_grid(1, t, 16L, size = 50)
    for (s2 in c(3, 0.2)) {
      expect_equal(arm_integral(g, 0.5, s2),
                   log(beta(0.5, s2) - beta(0.5, s2 + t)), tolerance = 1e-8)
    }
  }
})
