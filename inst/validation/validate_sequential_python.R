# Validation of the functions for the sequential monitoring of pooled counts
# and for control charts (bppt_post(), bppt_boundary(), bppt_oc(),
# sprt_boundary(), maxsprt_boundary(), count_chart(), rr_cdf(),
# rr_prior()) and of elicit_prior() with a given mean, against a second
# implementation in Python (inst/validation/python/ref_sequential.py and
# ref_sprt.py): the Beta and Gamma
# distributions of scipy.stats, every count evaluated from 0 upwards for the
# boundaries, the distribution of the pooled count carried over the analyses
# with numpy.convolve for the operating characteristics, differences of the
# log probabilities of scipy.stats for the log likelihood ratios, the
# distribution of the largest log likelihood ratio of a trial for the
# critical value of the MaxSPRT, beta-binomial and
# negative binomial probabilities on the full support for the control
# charts, scipy.integrate.quad for the distribution function of the ratio
# and scipy.optimize for the priors. The cases include the four designs and
# the sequential probability ratio test of Ball (2011, Tables 1 to 5), the
# examples of Ye et al. (2020) and the priors of Gould (2016). The
# reference values are in python/ref_sequential.csv and python/ref_sprt.csv.
#
# Run from the package root after devtools::load_all() or library(blindssd):
#   source("inst/validation/validate_sequential_python.R")
# Output: inst/validation/results/validate_sequential_python.csv
# Run time: about a minute.
#
# Tolerances: 1e-10 for probabilities and 1e-10 relative for posterior
# summaries, means and expected sample sizes (closed forms and exact sums);
# 1e-8 for the distribution function of the ratio (numerical integration)
# and for the log likelihood ratios;
# 1e-6 relative for the parameters of rr_prior() and elicit_prior() (root
# finding); 0.5 for counts and sample sizes (equal values). A boundary
# count NA is compared as -1.

source("inst/reproduce/judge.R")
explained <- read_explained("inst/validation/explained.csv")
ref <- do.call(rbind, lapply(
  c("inst/validation/python/ref_sequential.csv",
    "inst/validation/python/ref_sprt.csv"),
  utils::read.csv, stringsAsFactors = FALSE))

rows <- list()
add <- function(id, value, type) {
  r <- ref[ref$id == id, ]
  if (nrow(r) != 1L) {
    stop("Reference value not found: ", id)
  }
  tol <- switch(type,
                prob = 1e-10,
                rel = 1e-10 * max(1, abs(r$reference)),
                cdf = 1e-8,
                llr = 1e-8,
                par = 1e-6 * abs(r$reference),
                count = 0.5)
  rows[[length(rows) + 1L]] <<- data.frame(
    id = id, source = "Python", quantity = r$quantity,
    published = r$reference, reproduced = value, tolerance = tol,
    note = "", stringsAsFactors = FALSE)
}

# bppt_post() ---------------------------------------------------------------
post_cases <- list(
  P1 = list(y = 1, n = 256, prior = c(1, 1), crit = 0.0022),
  P2 = list(y = 17, n = 2200, prior = c(0.1, 0.1), crit = 0.005),
  P3 = list(y = 1, exposure = 12.59, prior = c(0.001, 0.001),
            crit = 0.0045),
  P4 = list(y = 17, exposure = 1660, prior = c(0.001, 0.001),
            crit = 0.0065),
  P5 = list(y = 30, n = 200, prior = c(2, 18), crit = 0.10))
for (id in names(post_cases)) {
  f <- do.call(bppt_post, post_cases[[id]])
  add(sprintf("PY_BPPT_%s_prob", id), f$prob, "prob")
  for (key in c("mean", "median", "lower", "upper")) {
    add(sprintf("PY_BPPT_%s_%s", id, key), f$rr[[key]], "rel")
  }
}

# bppt_boundary() -----------------------------------------------------------
bnd_cases <- list(
  B1 = list(n = seq(20, 198, by = 2), prior = c(2, 18), crit = 0.10,
            cutoff = 0.80),
  B2 = list(n = seq(40, 198, by = 2), prior = c(4, 36), crit = 0.10,
            cutoff = 0.90),
  B3 = list(exposure = seq(10, 300, by = 10), prior = c(0.001, 0.001),
            crit = 0.0045, cutoff = 0.80),
  B4 = list(n = c(1, 2, 5, 10, 20), prior = c(1, 1), crit = 0.5,
            cutoff = 0.99))
for (id in names(bnd_cases)) {
  b <- do.call(bppt_boundary, bnd_cases[[id]])
  for (i in seq_len(nrow(b))) {
    add(sprintf("PY_BPPT_%s_y%g", id, b[[1L]][i]),
        if (is.na(b$y_crit[i])) -1 else b$y_crit[i], "count")
  }
}

# bppt_oc() -------------------------------------------------------------------
add_oc <- function(prefix, oc) {
  s <- oc$summary
  for (i in seq_len(nrow(s))) {
    pre <- sprintf("%s_%d_", prefix, i)
    add(paste0(pre, "prob"), s$prob[i], "prob")
    add(paste0(pre, "expected"), s$expected[i], "rel")
    for (q in c("q0.25", "q0.5", "q0.75")) {
      add(paste0(pre, q), s[[q]][i], "count")
    }
  }
}
scen <- data.frame(rate_c = rep(c(0.08, 0.10, 0.12), 4),
                   rate_d = rep(c(0.06, 0.10, 0.14, 0.18), each = 3))
ball <- data.frame(table = 1:4, m = c(20, 20, 40, 40),
                   cutoff = c(0.8, 0.9, 0.8, 0.9))
for (t in seq_len(nrow(ball))) {
  m <- ball$m[t]
  b <- bppt_boundary(n = seq(m, 198, by = 2), prior = c(0.1, 0.9) * m,
                     crit = 0.10, cutoff = ball$cutoff[t])
  add_oc(sprintf("PY_BPPT_T%d", t),
         bppt_oc(b, scen$rate_c, scen$rate_d, n_max = 200))
}
# Table 5 of Ball (2011): signal if the log likelihood ratio of theta = 0.14
# against 0.10 is at least log(2.7)
b <- sprt_boundary(n = seq(20, 198, by = 2), rate0 = 0.10, rate1 = 0.14,
                   llr_crit = log(2.7))
add_oc("PY_BPPT_T5", bppt_oc(b, scen$rate_c, scen$rate_d, n_max = 200))
b <- bppt_boundary(n = seq(30, 300, by = 30), prior = c(1, 9), crit = 0.10,
                   cutoff = 0.90)
add_oc("PY_BPPT_OR", bppt_oc(b, 0.10, c(0.10, 0.20), k = 2,
                             allocation = "random"))
add_oc("PY_BPPT_OF", bppt_oc(b, 0.10, c(0.10, 0.20), k = 2))
b <- bppt_boundary(exposure = seq(50, 500, by = 50), prior = c(0.5, 50),
                   crit = 0.01, cutoff = 0.90)
add_oc("PY_BPPT_OP", bppt_oc(b, 0.01, c(0.01, 0.03)))

# sprt_boundary() -----------------------------------------------------------
add_boundary <- function(prefix, b) {
  for (i in seq_len(nrow(b))) {
    add(sprintf("%s_y%g", prefix, b[[1L]][i]),
        if (is.na(b$y_crit[i])) -1 else b$y_crit[i], "count")
    add(sprintf("%s_llr%g", prefix, b[[1L]][i]), b$llr[i], "llr")
  }
}
sprt_cases <- list(
  S1 = list(n = c(256, 426, 837, 1435, 1464), rate0 = 0.0022,
            rate1 = 0.0044),
  S2 = list(n = 1:80, rate0 = 0.05, rate1 = 0.21, beta = 0.2),
  S3 = list(exposure = seq(10, 300, by = 10), rate0 = 0.0045,
            rate1 = 0.009),
  S4 = list(n = seq(20, 198, by = 2), rate0 = 0.10, rate1 = 0.14,
            llr_crit = log(2.7)),
  S5 = list(n = seq(40, 400, by = 40), rate0 = 0.05, rate1 = 0.075))
for (id in names(sprt_cases)) {
  add_boundary(paste0("PY_SPRT_", id),
               do.call(sprt_boundary, sprt_cases[[id]]))
}

# maxsprt_boundary() ----------------------------------------------------------
max_cases <- list(
  M1 = list(n = seq(5, 25, by = 5), rate0 = 1 / 4.5),
  M2 = list(n = c(10, 20, 35, 50), rate0 = 1 / 4.5),
  M3 = list(n = seq(40, 400, by = 40), rate0 = 0.05),
  M4 = list(n = seq(10, 100, by = 10), rate0 = 0.02, min_events = 3),
  M5 = list(n = c(2, 4, 40, 80), rate0 = 0.10, alpha = 0.025,
            min_events = 5),
  M6 = list(exposure = c(12.59, 27.58, 79.68, 213.5, 266.6),
            rate0 = 0.0045),
  M7 = list(exposure = seq(50, 500, by = 50), rate0 = 0.01, min_events = 4),
  M8 = list(exposure = seq(50, 500, by = 50), rate0 = 0.01, alpha = 0.025))
for (id in names(max_cases)) {
  cs <- max_cases[[id]]
  b <- do.call(maxsprt_boundary, cs)
  pre <- paste0("PY_MAXSPRT_", id)
  add(paste0(pre, "_crit"), attr(b, "llr_crit"), "llr")
  add(paste0(pre, "_prob"), attr(b, "prob_null"), "prob")
  # the next smaller value that a count of at least min_events can attain
  m <- if (is.null(cs$min_events)) 1 else cs$min_events
  below <- max(b$llr_below[!is.na(b$y_crit) & b$y_crit > m])
  add(paste0(pre, "_below"),
      attr(do.call(maxsprt_boundary, c(cs, list(llr_crit = below))),
           "prob_null"), "prob")
  add_boundary(pre, b)
}

# count_chart() -------------------------------------------------------------
chart_cases <- list(
  E1 = list(lik = "binomial", pc = c(52, 348),
            pd = list(c(52, 348), c(13, 87), c(2.5, 5.14))),
  E2 = list(lik = "binomial", pc = c(39, 1911),
            pd = list(c(39, 1911), c(11, 539), c(3.2, 70))),
  P1 = list(lik = "poisson", pc = c(59.2, 455.4),
            pd = list(c(59.2, 455.4), c(14.55, 111.92), c(3.03, 10.5))),
  P2 = list(lik = "poisson", pc = c(39.5, 1975),
            pd = list(c(39.5, 1975), c(9.46, 473), c(2.95, 67.5))))
for (id in names(chart_cases)) {
  cs <- chart_cases[[id]]
  for (j in seq_along(cs$pd)) {
    ch <- count_chart(c(100, 500, 1000, 2000), prior_c = cs$pc,
                      prior_d = cs$pd[[j]], likelihood = cs$lik)
    for (i in seq_len(nrow(ch))) {
      pre <- sprintf("PY_CHART_%s_A%d_n%d_", id, j, ch$n[i])
      add(paste0(pre, "mean"), ch$mean[i], "rel")
      add(paste0(pre, "q0.5"), ch[["q0.5"]][i], "count")
      add(paste0(pre, "q0.95"), ch[["q0.95"]][i], "count")
    }
  }
}
ch <- count_chart(c(30, 301), k = 2, prior_c = c(5, 45), prior_d = c(1, 4))
for (i in seq_len(nrow(ch))) {
  pre <- sprintf("PY_CHART_K2_n%d_", ch$n[i])
  add(paste0(pre, "mean"), ch$mean[i], "rel")
  add(paste0(pre, "q0.5"), ch[["q0.5"]][i], "count")
  add(paste0(pre, "q0.95"), ch[["q0.95"]][i], "count")
}

# rr_cdf() ------------------------------------------------------------------
cdf_cases <- list(
  C1 = list(pd = c(2.5, 5.14), pc = c(52, 348), lik = "binomial",
            r = c(0.5, 1, 2, 4)),
  C2 = list(pd = c(13, 87), pc = c(52, 348), lik = "binomial",
            r = c(0.5, 1, 2, 4)),
  C3 = list(pd = c(0.5, 0.5), pc = c(0.5, 20), lik = "binomial",
            r = c(1, 3, 10)),
  C4 = list(pd = c(3.03, 10.5), pc = c(59.2, 455.4), lik = "poisson",
            r = c(0.5, 1, 2, 4)))
for (id in names(cdf_cases)) {
  cs <- cdf_cases[[id]]
  v <- rr_cdf(cs$r, cs$pd, cs$pc, cs$lik)
  for (i in seq_along(cs$r)) {
    add(sprintf("PY_RRCDF_%s_r%g", id, cs$r[i]), v[i], "cdf")
  }
}

# rr_prior() -------------------------------------------------------------------
prior_cases <- list(
  I1 = list(prior_c = c(52, 348)),
  I2 = list(prior_c = c(39, 1911)),
  I3 = list(prior_c = c(59.2, 455.4), likelihood = "poisson"),
  I4 = list(prior_c = c(39.5, 1975), likelihood = "poisson"),
  I5 = list(prior_c = c(52, 348), iqr_ratio = 0.5),
  R1 = list(prior_c = c(52, 348), method = "ratio"),
  R2 = list(prior_c = c(39, 1911), method = "ratio"),
  R3 = list(prior_c = c(59.2, 455.4), method = "ratio",
            likelihood = "poisson"),
  R4 = list(prior_c = c(39.5, 1975), method = "ratio",
            likelihood = "poisson"))
for (id in names(prior_cases)) {
  pd <- do.call(rr_prior, prior_cases[[id]])$prior_d
  add(sprintf("PY_RRPRIOR_%s_par1", id), pd[[1L]], "par")
  add(sprintf("PY_RRPRIOR_%s_par2", id), pd[[2L]], "par")
}

# elicit_prior() with a given mean --------------------------------------------
el_cases <- list(
  M1 = list(q = c(0.10, 0.15), p = 0.85, family = "beta", mean = 0.13),
  M2 = list(q = c(0.015, 0.03), p = 0.95, family = "beta", mean = 0.02),
  M3 = list(q = c(0.10, 0.15), p = 0.85, family = "gamma", mean = 0.13),
  M4 = list(q = c(0.015, 0.03), p = 0.95, family = "gamma", mean = 0.02))
for (id in names(el_cases)) {
  pr <- do.call(elicit_prior, el_cases[[id]])
  add(sprintf("PY_ELICIT_%s_par1", id), pr[[1L]], "par")
  add(sprintf("PY_ELICIT_%s_par2", id), pr[[2L]], "par")
}

missing <- setdiff(ref$id, vapply(rows, function(r) r$id, character(1)))
if (length(missing) > 0L) {
  stop("Reference values not compared: ", paste(missing, collapse = ", "))
}
tab <- judge(do.call(rbind, rows), explained)
print_counts(tab, "validate_sequential_python")
out <- tab
names(out)[names(out) == "published"] <- "reference"
names(out)[names(out) == "reproduced"] <- "blindssd"
dir.create("inst/validation/results", showWarnings = FALSE, recursive = TRUE)
utils::write.csv(out, "inst/validation/results/validate_sequential_python.csv",
                 row.names = FALSE)
# the results are saved first so that a failed self-check can be inspected
self_check(tab)
