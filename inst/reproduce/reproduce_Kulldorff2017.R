# Reproduction of the critical values, the type I errors and the power of the
# maximized sequential probability ratio test (MaxSPRT) for Poisson data in
#   Kulldorff M, Silva IR (2017). Continuous post-market sequential safety
#   surveillance with minimum events to signal. REVSTAT Statistical Journal
#   15(3):373-394 (PMC8363220).
# with maxsprt_boundary() and bppt_oc() of the blindssd package.
#
# Run from the package root after devtools::load_all() or library(blindssd):
#   source("inst/reproduce/reproduce_Kulldorff2017.R")
# Output: inst/reproduce/results/reproduce_Kulldorff2017.csv
# Run time: less than a minute.
#
# The article monitors continuously: the count is compared with its expected
# value mu under the null hypothesis at every event, until mu reaches the
# upper limit T. A count y gives a signal up to the expected value s_y at
# which its log likelihood ratio is equal to the critical value, so a trial
# has a signal by s_y exactly when its count at s_y is at least y or it had a
# signal before. Continuous monitoring is therefore the same as analyses at
# s_y for y = M, M + 1, ... and at T, and the functions for planned analyses
# give its exact probabilities (rate0 = 1, so that the exposure is mu).
# With a delayed start D, the first analysis is at D.
#
# Items (upper limits T up to 100):
# - Table 1: the critical value for which the probability of a signal under
#   the null hypothesis is 0.05, for a minimum of M events (tolerance 1e-6,
#   one unit of the last published decimal);
# - Table 2: the power for the relative risks 1.5, 2, 3, 4 and 10
#   (tolerance 0.0005, rounding to three decimals);
# - Table 4: the probability of a signal under the null hypothesis with a
#   delayed start, for the critical values below and above the jump of this
#   probability at 0.05 (tolerance 5e-6 plus 1e-6, rounding to five
#   decimals). The jump is at the log likelihood ratio of a count at D, and
#   the published liberal value is this number rounded, which can be slightly
#   above it, so it is lowered by 1e-6.
# The average times to signal of Table 2 are not reproduced, because
# bppt_oc() gives the time of the first signal only at the analyses.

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

# expected value s_y < y at which the log likelihood ratio of y events is
# crit: with x = log(s_y / y), exp(x) - 1 - x = crit / y (Newton's method
# from the left of the solution, where the function is convex)
limit_of <- function(y, crit) {
  x <- -(crit / y + 1)
  for (i in 1:100) {
    x <- x - (exp(x) - 1 - x - crit / y) / (exp(x) - 1)
  }
  # slightly smaller, so that rounding does not move the count to y + 1
  y * exp(x) * (1 - 1e-12)
}

# boundary of continuous monitoring from D to T
continuous <- function(T_max, crit, M = 1, D = 0) {
  s <- limit_of(M:ceiling(T_max + 10 * sqrt(T_max) + 20), crit)
  mu <- c(if (D > 0) D, s[s > D & s < T_max], T_max)
  maxsprt_boundary(exposure = mu, rate0 = 1, min_events = M, llr_crit = crit)
}
alpha_of <- function(...) attr(continuous(...), "prob_null")

# Table 1: rows T, columns M (NA: no critical value gives 0.05)
m_events <- c(1, 2, 3, 4, 6, 8, 10)
table1 <- rbind(
  c(1, 2.853937, 2.366638, 1.774218, NA, NA, NA, NA),
  c(1.5, 2.964971, 2.576390, 2.150707, 1.683209, NA, NA, NA),
  c(2, 3.046977, 2.689354, 2.349679, 2.000158, NA, NA, NA),
  c(2.5, 3.110419, 2.777483, 2.474873, 2.187328, NA, NA, NA),
  c(3, 3.162106, 2.849327, 2.565320, 2.317139, 1.766485, NA, NA),
  c(4, 3.245004, 2.937410, 2.699182, 2.498892, 2.089473, 1.564636, NA),
  c(5, 3.297183, 3.012909, 2.803955, 2.623668, 2.267595, 1.936447, NA),
  c(6, 3.342729, 3.082099, 2.873904, 2.699350, 2.406810, 2.093835, 1.740551),
  c(8, 3.413782, 3.170062, 2.985560, 2.829259, 2.572627, 2.337771, 2.086032),
  c(10, 3.467952, 3.238009, 3.064248, 2.921561, 2.690586, 2.484834,
    2.281441),
  c(12, 3.511749, 3.290551, 3.125253, 2.993106, 2.781435, 2.589388,
    2.415402),
  c(15, 3.562591, 3.353265, 3.199953, 3.075613, 2.877939, 2.711996,
    2.556634),
  c(20, 3.628123, 3.430141, 3.288216, 3.176370, 2.997792, 2.846858,
    2.717137),
  c(25, 3.676320, 3.487961, 3.356677, 3.249634, 3.081051, 2.947270,
    2.827711),
  c(30, 3.715764, 3.534150, 3.406715, 3.307135, 3.147801, 3.019639,
    2.911222),
  c(40, 3.774663, 3.605056, 3.485960, 3.391974, 3.246619, 3.130495,
    3.030735),
  c(50, 3.819903, 3.657142, 3.544826, 3.455521, 3.317955, 3.210428,
    3.117553),
  c(60, 3.855755, 3.698885, 3.590567, 3.505220, 3.374194, 3.271486,
    3.184196),
  c(80, 3.910853, 3.762474, 3.659939, 3.580900, 3.458087, 3.362888,
    3.284030),
  c(100, 3.952321, 3.810141, 3.711993, 3.636508, 3.520081, 3.430065,
    3.355794))
for (i in seq_len(nrow(table1))) {
  T_max <- table1[i, 1L]
  for (j in seq_along(m_events)) {
    crit <- table1[i, j + 1L]
    if (is.na(crit)) {
      next
    }
    root <- stats::uniroot(function(x) {
      alpha_of(T_max, x, M = m_events[j]) - 0.05
    }, crit + c(-0.01, 0.01), tol = 1e-10)$root
    add(sprintf("K_T1_T%g_M%d", T_max, m_events[j]), "Table 1",
        sprintf("critical value, T = %g, M = %d", T_max, m_events[j]), crit,
        root, 1e-6,
        sprintf("probability of a signal with the published value: %.7f",
                alpha_of(T_max, crit, M = m_events[j])))
  }
}

# Table 2: T, M and the power for each relative risk
rr <- c(1.5, 2, 3, 4, 10)
table2 <- rbind(
  c(1, 1, 0.107, 0.185, 0.379, 0.573, 0.987),
  c(1, 3, 0.129, 0.234, 0.466, 0.665, 0.993),
  c(2, 1, 0.130, 0.255, 0.561, 0.799, 1.000),
  c(2, 3, 0.157, 0.315, 0.645, 0.857, 1.000),
  c(5, 1, 0.190, 0.447, 0.876, 0.987, 1.000),
  c(5, 3, 0.224, 0.507, 0.905, 0.991, 1.000),
  c(5, 6, 0.255, 0.559, 0.928, 0.994, 1.000),
  c(10, 1, 0.280, 0.685, 0.989, 1.000, 1.000),
  c(10, 3, 0.321, 0.733, 0.993, 1.000, 1.000),
  c(10, 6, 0.358, 0.770, 0.995, 1.000, 1.000),
  c(10, 10, 0.391, 0.803, 0.996, 1.000, 1.000),
  c(20, 1, 0.450, 0.921, 1.000, 1.000, 1.000),
  c(20, 3, 0.492, 0.936, 1.000, 1.000, 1.000),
  c(20, 6, 0.531, 0.948, 1.000, 1.000, 1.000),
  c(20, 10, 0.562, 0.957, 1.000, 1.000, 1.000),
  c(50, 1, 0.803, 1.000, 1.000, 1.000, 1.000),
  c(50, 3, 0.829, 1.000, 1.000, 1.000, 1.000),
  c(50, 6, 0.847, 1.000, 1.000, 1.000, 1.000),
  c(50, 10, 0.863, 1.000, 1.000, 1.000, 1.000),
  c(100, 1, 0.978, 1.000, 1.000, 1.000, 1.000),
  c(100, 3, 0.982, 1.000, 1.000, 1.000, 1.000),
  c(100, 6, 0.985, 1.000, 1.000, 1.000, 1.000),
  c(100, 10, 0.987, 1.000, 1.000, 1.000, 1.000))
for (i in seq_len(nrow(table2))) {
  T_max <- table2[i, 1L]
  M <- table2[i, 2L]
  crit <- table1[table1[, 1L] == T_max, 1L + which(m_events == M)]
  power <- bppt_oc(continuous(T_max, crit, M), rate_c = rr,
                   rate_d = rr)$summary$prob
  for (j in seq_along(rr)) {
    add(sprintf("K_T2_T%g_M%d_RR%g", T_max, M, rr[j]), "Table 2",
        sprintf("power, T = %g, M = %d, relative risk %g", T_max, M, rr[j]),
        table2[i, j + 2L], power[j], 0.0005)
  }
}

# Table 4: T, D, conservative and liberal critical values and probabilities
table4 <- rbind(
  c(5, 1, 2.545178, 0.04587, 2.545177, 0.05323),
  c(10, 2, 2.591675, 0.04998, 2.591674, 0.05478),
  c(10, 4, 2.298373, 0.04924, 2.298372, 0.05379),
  c(10, 8, 1.834622, 0.04373, 1.834621, 0.05001),
  c(15, 10, 2.020681, 0.04755, 2.020680, 0.05124),
  c(20, 3, 2.846635, 0.04712, 2.846634, 0.05001),
  c(60, 4, 3.162908, 0.04922, 3.162907, 0.05094),
  c(60, 6, 3.051470, 0.04953, 3.051469, 0.05101),
  c(80, 8, 3.090356, 0.04906, 3.090355, 0.05023))
for (i in seq_len(nrow(table4))) {
  for (j in 1:2) {
    crit <- table4[i, 2L * j + 1L]
    used <- if (j == 2) crit - 1e-6 else crit
    add(sprintf("K_T4_T%g_D%g_%s", table4[i, 1L], table4[i, 2L],
                c("cons", "lib")[j]), "Table 4",
        sprintf("probability of a signal, T = %g, D = %g, critical value %.6f",
                table4[i, 1L], table4[i, 2L], crit),
        table4[i, 2L * j + 2L],
        alpha_of(table4[i, 1L], used, D = table4[i, 2L]), 6e-6,
        if (j == 2) "computed with the critical value minus 1e-6" else "")
  }
}

tab <- judge(do.call(rbind, rows), explained)
print_counts(tab, "reproduce_Kulldorff2017")
dir.create("inst/reproduce/results", showWarnings = FALSE, recursive = TRUE)
utils::write.csv(tab, "inst/reproduce/results/reproduce_Kulldorff2017.csv",
                 row.names = FALSE)
# the results are saved first so that a failed self-check can be inspected
self_check(tab)
