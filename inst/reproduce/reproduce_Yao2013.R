# Reproduction of the boundary of the sequential probability ratio test
# (SPRT) for blinded data (Table 1) of
#   Yao B, Zhu L, Jiang Q, Xia HA (2013). Safety monitoring in clinical
#   trials. Pharmaceutics 5(1):94-106. doi:10.3390/pharmaceutics5010094
# with sprt_boundary() of the blindssd package.
#
# Run from the package root after devtools::load_all() or library(blindssd):
#   source("inst/reproduce/reproduce_Yao2013.R")
# Output: inst/reproduce/results/reproduce_Yao2013.csv
# Run time: a few seconds.
#
# Setting (Section 3.3): a blinded 1:1 trial with at most 120 subjects; the
# event rate of the combined arms is acceptable at 5% and unacceptable at
# 21%; type I error 0.05 and power 80%. Table 1 gives, for 1 to 10 observed
# events, the largest number of subjects for which the boundary is crossed
# ("n.a." for one event, compared as 0). The column of the Bayesian method of
# Thall and Simon is not reproduced, because blindssd has no function for it.

source("inst/reproduce/judge.R")
explained <- read_explained()

published <- c(0, 2, 11, 20, 28, 37, 46, 55, 63, 72)
bound <- sprt_boundary(n = 1:120, rate0 = 0.05, rate1 = 0.21, alpha = 0.05,
                       beta = 0.2)
events <- seq_along(published)
largest_n <- vapply(events, function(y) {
  max(0, bound$n[bound$n >= y & !is.na(bound$y_crit) & bound$y_crit <= y])
}, numeric(1))

rows <- data.frame(
  id = sprintf("Y13_T1_%d", events), source = "Table 1",
  quantity = sprintf(paste("largest number of subjects with a signal of the",
                           "SPRT, %d events"), events),
  published = published, reproduced = largest_n, tolerance = 0.5,
  note = ifelse(events == 1, "published as n.a.", ""),
  stringsAsFactors = FALSE)

tab <- judge(rows, explained)
print_counts(tab, "reproduce_Yao2013")
dir.create("inst/reproduce/results", showWarnings = FALSE, recursive = TRUE)
utils::write.csv(tab, "inst/reproduce/results/reproduce_Yao2013.csv",
                 row.names = FALSE)
# the results are saved first so that a failed self-check can be inspected
self_check(tab)
