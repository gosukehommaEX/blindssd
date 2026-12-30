#' Print the operating characteristics of the models by simulation
#'
#' Prints, for each analysis and model of \code{\link{sim_oc}}, the
#' proportion of simulated trials with a signal and its Monte Carlo standard
#' error, the mean posterior probability (not shown if all models are
#' \code{"SPRT"} or \code{"MAXSPRT"}, which have none), the mean posterior
#' mean of the difference in cumulative incidence (when it is available), the
#' mean numbers of subjects and events, the number of failed fits (when a fit
#' failed), and the true cumulative incidences at \code{t_star}.
#'
#' @param x An object of class \code{blindssd_sim}.
#' @param digits Number of significant digits.
#' @param ... Not used.
#'
#' @return \code{x}, invisibly.
#'
#' @seealso \code{\link{sim_oc}}, \code{\link{plot.blindssd_sim}}
#'
#' @examples
#' design <- list(n = 100, k = 1, accrual = 0, follow_up = 52,
#'                dist = "exponential", par_p = -log(0.9) / 52,
#'                par_d = -log(0.75) / 52)
#' oc <- sim_oc(n_sim = 20, design = design, models = c("BDRIBS1", "BDRIBS2"),
#'              priors = list(bdribs = list(lambda_hp = -log(0.9) / 52,
#'                                          pt_hp = 2000)),
#'              t_star = 52, seed = 1)
#' print(oc)
#'
#' @export
print.blindssd_sim <- function(x, digits = 3, ...) {
  f <- function(v) format(signif(v, digits))
  s <- x$summary
  # SPRT and MAXSPRT have no posterior probability
  is_rule <- s$model %in% c("SPRT", "MAXSPRT")
  seed <- if (!is.null(x$seed)) paste0("; seed ", x$seed)
  if (all(is_rule)) {
    cat("Operating characteristics from ", x$n_sim, " simulated trials ",
        "(signal: log likelihood ratio at least its critical value", seed,
        ")\n", sep = "")
  } else {
    cat("Operating characteristics from ", x$n_sim, " simulated trials ",
        "(signal: posterior probability > ", format(x$cutoff), "; rr0 = ",
        format(x$rr0), " for the models with a relative risk", seed, ")\n",
        sep = "")
    if (any(is_rule)) {
      cat(paste(unique(s$model[is_rule]), collapse = " and "),
          ": signal if the log likelihood ratio is at least its critical ",
          "value\n", sep = "")
    }
  }
  cols <- c("look", "analysis_time", "model", "prob_signal", "se",
            if (!all(is_rule)) "mean_prob")
  if (!all(is.na(s$mean_ip_difference))) {
    cols <- c(cols, "mean_ip_difference")
  }
  cols <- c(cols, "mean_n", "mean_events")
  if (any(s$n_failed > 0L)) {
    cols <- c(cols, "n_failed")
  }
  print(s[, cols], digits = digits, row.names = FALSE)
  if (!is.null(x$truth)) {
    cat("True cumulative incidence at t_star = ", f(x$t_star), ": placebo ",
        f(x$truth[["placebo"]]), ", study drug ", f(x$truth[["drug"]]),
        ", difference ", f(x$truth[["difference"]]), "\n", sep = "")
  }
  invisible(x)
}
