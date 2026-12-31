# Validation of maxsprt_boundary() against the R package Sequential of Silva
# and Kulldorff, the reference implementation of the MaxSPRT.
#
# Requirements: the R package Sequential (install.packages("Sequential")).
# Run from the package root after devtools::load_all() or library(blindssd):
#   source("inst/validation/validate_maxsprt_package.R")
# Output: inst/validation/results/validate_maxsprt_package.csv
# Run time: about a minute (at most time_limit seconds for each case).
#
# Sequential::CV.Binomial() counts N events of which the cases are compared
# with the probability 1 / (1 + z); here the N events are the subjects of a
# trial, the cases the subjects with the event, and z = 1 / rate0 - 1. In
# Sequential::CV.Poisson() the group sizes are expected numbers of events
# under the null hypothesis, here the new exposure times rate0.
#
# Every critical value between two log likelihood ratios that a count can
# attain gives the same boundary. blindssd returns the upper end of this
# interval, Sequential a value just above its lower end: CV.Binomial()
# rounds the lower end up to five decimals, and CV.Poisson() adds 1e-6.
#
# Items, for each case:
# - critical value: the largest log likelihood ratio that a count without a
#   signal can attain, from blindssd, against the critical value of
#   Sequential (tolerance 1.1e-5 for CV.Binomial() and 1.1e-6 for
#   CV.Poisson());
# - boundary: the number of analyses at which the smallest count with a
#   signal differs between the two critical values; it must be 0 (tolerance
#   0.5 for an integer);
# - type I error: attr(, "prob_null") against Type_I_Error of CV.Binomial()
#   (tolerance 1e-9; CV.Poisson() does not return it).
#
# The search of CV.Poisson() for the critical value starts at 40 and 38,
# where the type I error is only a rounding error. With some schedules (for
# example exposure = seq(50, 500, by = 50), rate0 = 0.01) the next value is
# then so large that the search does not end. The Poisson cases below are
# schedules for which it ends. As this depends on rounding errors, each call
# is stopped after time_limit seconds, and the case is then
# NO REFERENCE.

if (!requireNamespace("Sequential", quietly = TRUE)) {
  stop("Package 'Sequential' is needed.")
}
source("inst/reproduce/judge.R")
explained <- read_explained("inst/validation/explained.csv")

cases <- list(
  # two examples of the documentation of CV.Binomial()
  B1 = list(n = seq(5, 25, by = 5), rate0 = 1 / 4.5),
  B2 = list(n = c(10, 20, 35, 50), rate0 = 1 / 4.5),
  B3 = list(n = seq(40, 400, by = 40), rate0 = 0.05),
  B4 = list(n = seq(10, 100, by = 10), rate0 = 0.02, min_events = 3),
  B5 = list(n = seq(10, 120, by = 10), rate0 = 0.10, alpha = 0.025),
  B6 = list(n = c(15, 40, 100, 200), rate0 = 0.05, alpha = 0.10,
            min_events = 4),
  P1 = list(exposure = c(255, 460, 960, 1660), rate0 = 0.005),
  P2 = list(exposure = c(100, 250, 500, 800), rate0 = 0.01, min_events = 4),
  P3 = list(exposure = seq(50, 500, by = 50), rate0 = 0.01, alpha = 0.025),
  P4 = list(exposure = 1:20, rate0 = 1))

time_limit <- 120
# value of an expression, or NULL if it takes more than time_limit seconds
limited <- function(expr) {
  start <- proc.time()[["elapsed"]]
  on.exit(setTimeLimit())
  setTimeLimit(elapsed = time_limit, transient = TRUE)
  tryCatch(expr, error = function(e) {
    if (proc.time()[["elapsed"]] - start < time_limit) {
      stop(e)
    }
    NULL
  })
}

rows <- list()
add <- function(id, quantity, reference, blindssd, tolerance, note = "") {
  rows[[length(rows) + 1L]] <<- data.frame(
    id = id, source = "Sequential", quantity = quantity,
    published = reference, reproduced = blindssd, tolerance = tolerance,
    note = note, stringsAsFactors = FALSE)
}

for (id in names(cases)) {
  cs <- cases[[id]]
  alpha <- if (is.null(cs$alpha)) 0.05 else cs$alpha
  min_events <- if (is.null(cs$min_events)) 1 else cs$min_events
  b <- do.call(maxsprt_boundary, cs)
  binomial <- !is.null(cs$n)
  if (binomial) {
    ref <- limited(
      Sequential::CV.Binomial(N = max(cs$n), alpha = alpha, M = min_events,
                              z = 1 / cs$rate0 - 1,
                              GroupSizes = diff(c(0, cs$n))))
    cv <- ref$cv
  } else {
    groups <- diff(c(0, cs$exposure)) * cs$rate0
    cv <- limited(
      Sequential::CV.Poisson(SampleSize = sum(groups), M = min_events,
                             alpha = alpha, GroupSizes = groups))
  }
  # counts below min_events give no signal whatever their ratio is
  lower <- max(b$llr_below[!is.na(b$y_crit) & b$y_crit > min_events])
  if (is.null(cv)) {
    add(paste0("SQ_", id, "_CV"),
        "largest log likelihood ratio without a signal", NA_real_, lower,
        NA_real_, sprintf("Sequential did not finish in %g seconds",
                          time_limit))
    next
  }
  cv <- as.numeric(cv)
  add(paste0("SQ_", id, "_CV"),
      "largest log likelihood ratio without a signal", cv, lower,
      if (binomial) 1.1e-5 else 1.1e-6,
      sprintf("critical value of blindssd: %.6f", attr(b, "llr_crit")))
  other <- do.call(maxsprt_boundary, c(cs, list(llr_crit = cv)))
  same <- mapply(identical, other$y_crit, b$y_crit)
  add(paste0("SQ_", id, "_Y"),
      "analyses with a different smallest count with a signal", 0,
      sum(!same), 0.5, paste("counts:", paste(b$y_crit, collapse = " ")))
  if (binomial) {
    add(paste0("SQ_", id, "_ALPHA"), "type I error", ref$Type_I_Error,
        attr(b, "prob_null"), 1e-9)
  }
}

tab <- judge(do.call(rbind, rows), explained)
print_counts(tab, "validate_maxsprt_package")
out <- tab
names(out)[names(out) == "published"] <- "reference"
names(out)[names(out) == "reproduced"] <- "blindssd"
dir.create("inst/validation/results", showWarnings = FALSE, recursive = TRUE)
utils::write.csv(out, "inst/validation/results/validate_maxsprt_package.csv",
                 row.names = FALSE)
# the results are saved first so that a failed self-check can be inspected
self_check(tab)
