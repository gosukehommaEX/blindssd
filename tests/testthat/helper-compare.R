# A small comparison of two models in two scenarios for the tests of
# compare_oc() and its methods (BDRIBS is fast, so this takes about a second).
small_compare <- function() {
  design <- list(n = 60, k = 1, accrual = 0, follow_up = 52,
                 analysis_time = c(26, 52), dist = "exponential",
                 par_p = -log(0.9) / 52, par_d = -log(0.9) / 52)
  scenarios <- list(null = list(par_d = -log(0.9) / 52),
                    harm = list(par_d = -log(0.7) / 52))
  compare_oc(20, design, scenarios, models = c("BDRIBS1", "BDRIBS2"),
             priors = list(bdribs = list(lambda_hp = -log(0.9) / 52,
                                         pt_hp = 2000)),
             seed = 11)
}
