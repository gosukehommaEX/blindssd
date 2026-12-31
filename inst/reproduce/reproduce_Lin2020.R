# Reproduction of the numerical results of
#   Lin L-A, Yuan SS, Li L, Ball G (2020). Meta-analysis of blinded and
#   unblinded studies for ongoing aggregate safety monitoring and
#   evaluation. Contemporary Clinical Trials 95:106068.
#   doi:10.1016/j.cct.2020.106068
# with multibin_post() of the blindssd package.
#
# Run from the package root after devtools::load_all() or library(blindssd):
#   source("inst/reproduce/reproduce_Lin2020.R")
# Output: inst/reproduce/results/reproduce_Lin2020.csv
# Run time: about two minutes.
#
# First example (Table 2, Figures 1 to 3): three unblinded and four blinded
# studies. Second example (Table 4, Figures 4 and 5): two unblinded and three
# blinded studies, control prior from 846 historical control patients.
#
# Settings that the article does not report, chosen because they reproduce
# the published values (they are inferred, not known):
# - log(delta) ~ N(0, 5^2), the prior of Goren et al. (2020); the article
#   leaves the prior of delta open.
# - The control prior of the blinded studies in Figures 2 and 3 is
#   Beta(7, 493). The article states Beta(8, 492), whose results are shown
#   as the items LI_F2S_*.
# - The weight w is the power of the likelihood of delta of the blinded
#   studies after integration over their control probabilities.
# - The point estimates are posterior means in Figures 1 to 3 and posterior
#   medians in Figures 4 and 5.
# Figure 4 has no printed values; they were read from the figure
# (Lin2020_digitized.csv, about one pixel or 1% accurate). The events BB, CC
# and DD of Figure 5 are not in Table 4 and cannot be computed.
#
# Tolerance: the published values are MCMC estimates and the number of draws
# is not reported. The tolerance is three standard errors of 4000 independent
# draws from the posterior, plus 0.005 for rounding (Figure 4: plus 2% of the
# value for reading the figure).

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

n_draw <- 4000
# Posterior summaries of delta and the standard errors of their MCMC
# estimates. fit_of(...) calls multibin_post() with the data of the row.
# The mean, which multibin_post() does not report, is the integral of
# P(delta > x) over x > 0 (Simpson's rule on log(x)); the standard error of a
# quantile uses the difference of the quantiles at +-0.004.
summaries <- function(fit_of, mean = FALSE) {
  f <- fit_of()
  near <- fit_of(level = 0.95 - 0.008)
  far <- fit_of(level = 0.95 + 0.008)
  mid <- fit_of(level = 0.008)
  se_p <- function(p) sqrt(p * (1 - p) / n_draw)
  slope <- c(lower = near$rr[["lower"]] - far$rr[["lower"]],
             upper = far$rr[["upper"]] - near$rr[["upper"]],
             median = mid$rr[["upper"]] - mid$rr[["lower"]]) / 0.008
  value <- c(f$rr[c("lower", "upper", "median")], prob = f$prob)
  se <- c(slope * c(se_p(0.025), se_p(0.975), se_p(0.5)),
          prob = se_p(f$prob))
  if (mean) {
    t <- seq(log(1e-4), log(500), length.out = 121L)
    s <- vapply(t, function(v) {
      fit_of(rr0 = exp(v), details = FALSE,
             control = list(check = FALSE))$prob
    }, numeric(1))
    w <- (t[2L] - t[1L]) / 3 * c(1, rep(c(4, 2), length.out = 119L), 1)
    m1 <- 1e-4 + sum(w * s * exp(t))
    m2 <- 1e-8 + sum(w * 2 * s * exp(2 * t))
    value <- c(value, mean = m1)
    se <- c(se, mean = sqrt((m2 - m1^2) / n_draw))
  }
  list(value = value, se = se)
}
label <- c(mean = "posterior mean of delta", median = "posterior median of delta",
           lower = "lower 95% limit of delta", upper = "upper 95% limit of delta",
           prob = "P(delta > 1)")
# published: named vector of the published values of one row of a figure
add_row <- function(id, source, what, published, fit_of, read = 0) {
  s <- summaries(fit_of, mean = "mean" %in% names(published))
  for (q in names(published)) {
    add(paste(id, q, sep = "_"), source, paste0(label[[q]], ", ", what),
        published[[q]], s$value[[q]],
        3 * s$se[[q]] + 0.005 + read * published[[q]])
  }
}

# First example (Table 2) ------------------------------------------------
unblinded <- data.frame(y_c = c(0, 1, 4), n_c = c(118, 102, 80),
                        y_d = c(8, 3, 16), n_d = c(236, 203, 164))
y <- c(5, 6, 2, 7)
n <- c(307, 582, 68, 307)
k <- c(1, 1, 1, 2)
v4 <- function(mean, lower, upper, prob = NULL) {
  c(mean = mean, lower = lower, upper = upper, prob = prob)
}

# Figure 1: relative risks of the single studies. They are not posterior
# summaries of the model (the interval of study 1 is (0.48, 141.17)) and the
# article does not state how they were computed. The ratios of the observed
# proportions, with 0.5 added to all counts of study 1, are shown for
# comparison.
crude <- with(unblinded, (y_d / n_d) / (y_c / n_c))
crude[1L] <- (8.5 / 237) / (0.5 / 119)
for (j in 1:3) {
  add(sprintf("LI_F1_S%d", j), "Figure 1",
      sprintf("relative risk of study %d", j), c(8.25, 1.51, 1.86)[j],
      crude[j], NA,
      "The article does not state how the relative risks of the single studies were computed.")
}

# Figure 2: the blinded studies, one by one and together, with the control
# prior stated in the article and with the prior that reproduces the figure
fig2 <- list(S4 = v4(0.89, 0, 4.51), S5 = v4(0.35, 0, 2.24),
             S6 = v4(2.15, 0, 11.19), S7 = v4(1.97, 0.02, 6.06),
             ALL = v4(1.38, 0.22, 3.06, 0.67))
prior_2 <- list(F2 = c(7, 493), F2S = c(8, 492))
for (p in names(prior_2)) {
  for (s in names(fig2)) {
    j <- if (s == "ALL") 1:4 else as.integer(substring(s, 2L)) - 3L
    add_row(paste("LI", p, s, sep = "_"), "Figure 2",
            sprintf("%s, prior Beta(%d, %d)%s",
                    if (s == "ALL") "four blinded studies" else
                      paste("study", substring(s, 2L)),
                    prior_2[[p]][1L], prior_2[[p]][2L],
                    if (p == "F2S") " as stated in the article" else ""),
            fig2[[s]], function(...) {
              multibin_post(y[j], n[j], k = k[j], prior_c = prior_2[[p]], ...)
            })
  }
}

# Figure 3: all studies; the row w = 0 is also the summary of Figure 1
fig3 <- list("0" = v4(1.91, 0.84, 4.04, 0.93),
             "0.2" = v4(1.80, 0.84, 3.53, 0.93),
             "0.5" = v4(1.71, 0.85, 3.12, 0.93),
             "0.8" = v4(1.66, 0.86, 2.88, 0.93),
             "1" = v4(1.63, 0.88, 2.75, 0.94))
for (w in names(fig3)) {
  add_row(paste0("LI_F3_w", w), "Figure 3",
          paste("unblinded and blinded studies, w =", w), fig3[[w]],
          function(...) {
            multibin_post(y, n, k = k, prior_c = c(7, 493),
                          unblinded = unblinded, weight = as.numeric(w), ...)
          })
}

# Second example (Table 4) -----------------------------------------------
# events: historical control; study 1 (study drug, control); study 2 (study
# drug, control); blinded studies 3, 4 and 5
tab4 <- rbind(AA = c(57, 27, 6, 27, 14, 48, 61, 21),
              GG = c(131, 44, 19, 32, 26, 75, 82, 31),
              QQ = c(67, 16, 6, 11, 15, 28, 28, 18),
              TT = c(63, 12, 15, 9, 11, 33, 33, 7),
              XX = c(343, 30, 56, 21, 66, 126, 88, 57))
fit_event <- function(event, w) {
  d <- tab4[event, ]
  function(...) {
    multibin_post(d[6:8], c(453, 399, 178), k = c(1, 2, 1),
                  prior_c = c(d[1L], 846 - d[1L]),
                  unblinded = data.frame(y_c = d[c(3, 5)], n_c = c(120, 179),
                                         y_d = d[c(2, 4)], n_d = c(230, 195)),
                  weight = w, ...)
  }
}
v3 <- function(median, lower, upper) {
  c(median = median, lower = lower, upper = upper)
}

# Figure 4 (w = 0.5), read from the figure; event AA is in Figure 5
dig <- utils::read.csv("inst/reproduce/Lin2020_digitized.csv",
                       stringsAsFactors = FALSE)
for (event in unique(dig$event)) {
  d <- dig[dig$event == event, ]
  g <- function(q) d$value[d$quantity == q]
  add_row(paste0("LI_F4_", event), "Figure 4",
          paste0("event ", event, ", w = 0.5 (read from the figure)"),
          v3(g("point"), g("lower"), g("upper")), fit_event(event, 0.5),
          read = 0.02)
}

# Figure 5, event AA
fig5 <- list("0" = v3(1.80, 1.14, 2.97), "0.2" = v3(2.01, 1.35, 3.02),
             "0.5" = v3(2.19, 1.58, 3.03), "0.8" = v3(2.29, 1.72, 3.00),
             "1" = v3(2.33, 1.79, 2.99))
for (w in names(fig5)) {
  add_row(paste0("LI_F5_w", w), "Figure 5", paste("event AA, w =", w),
          fig5[[w]], fit_event("AA", as.numeric(w)))
}

tab <- judge(do.call(rbind, rows), explained)
print_counts(tab, "reproduce_Lin2020")
dir.create("inst/reproduce/results", showWarnings = FALSE, recursive = TRUE)
utils::write.csv(tab, "inst/reproduce/results/reproduce_Lin2020.csv",
                 row.names = FALSE)
# the results are saved first so that a failed self-check can be inspected
self_check(tab)
