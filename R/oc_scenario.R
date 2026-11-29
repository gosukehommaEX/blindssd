#' Simulation of one scenario of compare_oc()
#'
#' @param i Index of the scenario.
#' @param args List with the elements \code{n_sim}, \code{design},
#'   \code{scenarios}, \code{models}, \code{priors}, \code{rr0},
#'   \code{cutoff}, \code{t_star}, \code{control} and \code{seed}.
#'
#' @return The result of \code{sim_oc()} with \code{keep = TRUE} for the
#'   design with the elements of scenario \code{i} replaced.
#' @keywords internal
#' @noRd
oc_scenario <- function(i, args) {
  d <- args$design
  sc <- args$scenarios[[i]]
  d[names(sc)] <- sc
  sim_oc(args$n_sim, d, models = args$models, priors = args$priors,
         rr0 = args$rr0, cutoff = args$cutoff, t_star = args$t_star,
         control = args$control, seed = args$seed, keep = TRUE)
}
