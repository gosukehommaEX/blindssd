# A small simulation with two analyses and two models for the tests of the
# methods of sim_oc() (BDRIBS is fast, so this takes about a second).
small_sim <- function(keep = FALSE) {
  design <- list(n = 60, k = 1, accrual = 0, follow_up = 52,
                 analysis_time = c(26, 52), par_p = -log(0.9) / 52,
                 par_d = -log(0.7) / 52)
  sim_oc(10, design, models = c("BDRIBS1", "BDRIBS2"),
         priors = list(bdribs = list(lambda_hp = -log(0.9) / 52,
                                     pt_hp = 2000)),
         t_star = 52, seed = 1, keep = keep)
}
