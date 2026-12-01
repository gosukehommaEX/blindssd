# Reproduction of the results of the Bayesian posterior probability
# threshold (BPPT) method in
#   Ye J, Wen S, Schoenfelder J, Islam S (2020). Quantitative safety
#   monitoring in clinical trials: application of multiple statistical
#   methodologies for infrequent events. Therapeutic Innovation & Regulatory
#   Science 54:1175-1184. doi:10.1007/s43441-020-00142-2
# with bppt_post() of the blindssd package.
#
# Run from the package root after devtools::load_all() or library(blindssd):
#   source("inst/reproduce/reproduce_Ye2020.R")
# Output: inst/reproduce/results/reproduce_Ye2020.csv
# Run time: a few seconds.
#
# Tables 2 and 6 (binomial data): posterior probability that the pooled
# incidence proportion exceeds the background proportion (0.0022 for the
# myocardial infarctions of Table 1, 0.005 for the serious infections of
# Table 5). The footnotes give the prior Beta(0.1, 0.1), which does not
# reproduce the values (items Y_T2_1 to Y_T2_5 and Y_T6_1 to Y_T6_4,
# registered in explained.csv); the uniform prior Beta(1, 1) reproduces them
# within 0.01 (items Y_T2_U1 to Y_T2_U5 and Y_T6_U1 to Y_T6_U4). No Beta
# prior reproduces all nine values within 0.005 (item Y_BIN_GRID: the
# smallest largest difference over a grid of priors), and the table seems
# to round some values and to truncate others (0.788 is published as 0.78),
# so the tolerance is 0.01.
# Tables 3 and 6 (Poisson data): posterior probability that the pooled
# incidence rate exceeds the background rate (0.0045 and 0.0065 per
# patient-year) with the prior Gamma(0.001, 0.001) of the footnotes;
# tolerance 0.005 (two decimals).
# INFO items: the SPRT critical numbers of events of Tables 2 and 6
# (Appendix 2 with alpha = 0.05, beta = 0.1 and the alternative twice the
# background proportion, rounded down) and the MaxSPRT log likelihood
# ratios of Tables 3 and 6 (Methods). They are computed with the formulas of
# the article in this script, because blindssd does not include these
# frequentist methods.

source("inst/reproduce/judge.R")
explained <- read_explained()

rows <- list()
add <- function(id, source, quantity, published, reproduced, tolerance,
                note = "") {
  rows[[length(rows) + 1L]] <<- data.frame(
    id = id, source = source, quantity = quantity, published = published,
    reproduced = reproduced, tolerance = tolerance, note = note,
    stringsAsFactors = FALSE)
}

# Table 1 and Table 2: myocardial infarction
t2 <- data.frame(n = c(256, 426, 837, 1435, 1464), y = 1:5,
                 py = c(12.59, 27.58, 79.68, 213.50, 266.60),
                 bppt = c(0.89, 0.93, 0.88, 0.78, 0.89),
                 sprt = c(4, 5, 6, 8, 8),
                 bppt_rate = c(0.95, 0.99, 0.99, 0.98, 0.99),
                 llr = c(1.93, 3.68, 3.73, 2.67, 3.34))
# Table 5 and Table 6: serious infections, two trials combined
t6 <- data.frame(n = c(1000, 1300, 1800, 2200), y = c(2, 3, 10, 17),
                 py = c(255, 460, 960, 1660),
                 bppt = c(0.13, 0.11, 0.70, 0.97),
                 sprt = c(11, 13, 16, 19),
                 bppt_rate = c(0.51, 0.43, 0.90, 0.95),
                 llr = c(0.03, NA, 0.96, 1.52))
sprt_bound <- function(n, t0, alpha = 0.05, beta = 0.1) {
  t1 <- 2 * t0
  (log((1 - beta) / alpha) + n * log((1 - t0) / (1 - t1))) /
    log(t1 * (1 - t0) / (t0 * (1 - t1)))
}
max_llr <- function(y, mu) mu - y + ifelse(y > 0, y * log(y / mu), 0)

tabs <- list(list(name = "T2", d = t2, p0 = 0.0022, r0 = 0.0045,
                  label = "Table 2", label_rate = "Table 3"),
             list(name = "T6", d = t6, p0 = 0.005, r0 = 0.0065,
                  label = "Table 6", label_rate = "Table 6"))
for (tb in tabs) {
  d <- tb$d
  for (i in seq_len(nrow(d))) {
    lab <- sprintf("%d events among %d subjects", d$y[i], d$n[i])
    f01 <- bppt_post(d$y[i], n = d$n[i], prior = c(0.1, 0.1), crit = tb$p0,
                     cutoff = 0.8)
    add(sprintf("Y_%s_%d", tb$name, i), tb$label,
        sprintf("P(theta > %g), prior Beta(0.1, 0.1), %s", tb$p0, lab),
        d$bppt[i], f01$prob, 0.01)
    f11 <- bppt_post(d$y[i], n = d$n[i], prior = c(1, 1), crit = tb$p0,
                     cutoff = 0.8)
    add(sprintf("Y_%s_U%d", tb$name, i), tb$label,
        sprintf("P(theta > %g), prior Beta(1, 1), %s", tb$p0, lab),
        d$bppt[i], f11$prob, 0.01)
    fr <- bppt_post(d$y[i], exposure = d$py[i], prior = c(0.001, 0.001),
                    crit = tb$r0, cutoff = 0.8)
    add(sprintf("Y_%s_G%d", tb$name, i), tb$label_rate,
        sprintf("P(lambda > %g), prior Gamma(0.001, 0.001), %d events in %g PY",
                tb$r0, d$y[i], d$py[i]),
        d$bppt_rate[i], fr$prob, 0.005)
    add(sprintf("Y_%s_SPRT%d", tb$name, i), tb$label,
        sprintf("SPRT critical number of events, %s", lab), d$sprt[i],
        floor(sprt_bound(d$n[i], tb$p0)), NA,
        sprintf("boundary %.3f (formula of Appendix 2, not in blindssd)",
                sprt_bound(d$n[i], tb$p0)))
    add(sprintf("Y_%s_LLR%d", tb$name, i), tb$label_rate,
        sprintf("MaxSPRT log likelihood ratio, %d events in %g PY", d$y[i],
                d$py[i]),
        d$llr[i], max_llr(d$y[i], tb$r0 * d$py[i]), NA,
        paste0(if (is.na(d$llr[i])) "published as < 0.01; " else "",
               "formula of the Methods, not in blindssd"))
  }
}

# largest difference of the nine binomial values for Beta(a, b) priors on a
# grid, minimized over the grid
bin <- rbind(cbind(t2[, c("n", "y", "bppt")], p0 = 0.0022),
             cbind(t6[, c("n", "y", "bppt")], p0 = 0.005))
grid <- expand.grid(a = exp(seq(log(0.05), log(5), length.out = 120)),
                    b = exp(seq(log(0.05), log(500), length.out = 160)))
worst <- vapply(seq_len(nrow(grid)), function(g) {
  max(abs(pbeta(bin$p0, grid$a[g] + bin$y, grid$b[g] + bin$n - bin$y,
                lower.tail = FALSE) - bin$bppt))
}, numeric(1))
best <- which.min(worst)
add("Y_BIN_GRID", "Tables 2 and 6",
    "smallest largest difference of the nine binomial values over Beta priors",
    NA, worst[best], NA,
    sprintf(paste("grid of 120 x 160 priors with shape1 in (0.05, 5) and",
                  "shape2 in (0.05, 500); best at (%.3g, %.3g)"),
            grid$a[best], grid$b[best]))

tab <- judge(do.call(rbind, rows), explained)
print_counts(tab, "reproduce_Ye2020")
dir.create("inst/reproduce/results", showWarnings = FALSE, recursive = TRUE)
utils::write.csv(tab, "inst/reproduce/results/reproduce_Ye2020.csv",
                 row.names = FALSE)
# the results are saved first so that a failed self-check can be inspected
self_check(tab)
