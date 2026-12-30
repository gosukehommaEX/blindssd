#' Print a comparison of the operating characteristics of the models
#'
#' Prints, for each scenario and model of \code{\link{compare_oc}}, the
#' proportion of simulated trials with a signal at each analysis and at any
#' analysis.
#'
#' @param x An object of class \code{blindssd_compare}.
#' @param digits Number of significant digits.
#' @param ... Not used.
#'
#' @return \code{x}, invisibly.
#'
#' @seealso \code{\link{compare_oc}}, \code{\link{plot.blindssd_compare}}
#'
#' @examples
#' design <- list(n = 100, k = 1, accrual = 0, follow_up = 52,
#'                dist = "exponential", par_p = -log(0.9) / 52,
#'                par_d = -log(0.9) / 52)
#' cmp <- compare_oc(20, design, list(list(par_d = -log(0.8) / 52)),
#'                   models = "BDRIBS1",
#'                   priors = list(bdribs = list(lambda_hp = -log(0.9) / 52,
#'                                               pt_hp = 2000)),
#'                   seed = 1)
#' print(cmp)
#'
#' @export
print.blindssd_compare <- function(x, digits = 3, ...) {
  # SPRT and MAXSPRT have no posterior probability
  is_rule <- x$models %in% c("SPRT", "MAXSPRT")
  if (all(is_rule)) {
    cat("Proportion of ", x$n_sim, " simulated trials per scenario with a ",
        "signal (log likelihood ratio at least its critical value; seed ",
        x$seed, ")\n", sep = "")
  } else {
    cat("Proportion of ", x$n_sim, " simulated trials per scenario with a ",
        "signal (posterior probability > ", format(x$cutoff), "; rr0 = ",
        format(x$rr0), " for the models with a relative risk; seed ", x$seed,
        ")\n", sep = "")
    if (any(is_rule)) {
      cat(paste(x$models[is_rule], collapse = " and "),
          ": signal if the log likelihood ratio is at least its critical ",
          "value\n", sep = "")
    }
  }
  tab <- x$any[, c("scenario", "model")]
  key <- paste(tab$scenario, tab$model, sep = "\t")
  for (l in sort(unique(x$summary$look))) {
    s <- x$summary[x$summary$look == l, ]
    tab[[paste0("look", l)]] <-
      s$prob_signal[match(key, paste(s$scenario, s$model, sep = "\t"))]
  }
  tab$any <- x$any$prob_any
  print(tab, digits = digits, row.names = FALSE)
  invisible(x)
}
