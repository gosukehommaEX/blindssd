#' Plot a comparison of the operating characteristics of the models
#'
#' Draws the proportion of simulated trials with a signal against the
#' scenarios of \code{\link{compare_oc}}, with one line for each model: at
#' any analysis, or at one analysis.
#'
#' @param x An object of class \code{bssd_compare}.
#' @param which \code{"any"} for a signal at any analysis, or the number of
#'   an analysis.
#' @param at Optional numeric values of the scenarios for the horizontal axis
#'   (for example the true rate ratios); by default the scenarios are equally
#'   spaced and labeled with their names.
#' @param ... Further graphical arguments of \code{\link[graphics]{plot}},
#'   which replace the defaults (for example \code{xlab} or \code{main}).
#'
#' @return \code{x}, invisibly.
#'
#' @seealso \code{\link{compare_oc}}, \code{\link{print.bssd_compare}}
#'
#' @examples
#' design <- list(n = 100, k = 1, accrual = 0, follow_up = 52,
#'                dist = "exponential", par_p = -log(0.9) / 52,
#'                par_d = -log(0.9) / 52)
#' rr <- c(1, 1.5, 2)
#' scenarios <- lapply(rr, function(r) list(par_d = -r * log(0.9) / 52))
#' cmp <- compare_oc(20, design, scenarios, models = c("BDRIBS1", "BDRIBS2"),
#'                   priors = list(bdribs = list(lambda_hp = -log(0.9) / 52,
#'                                               pt_hp = 2000)),
#'                   seed = 1)
#' plot(cmp, at = rr, xlab = "True hazard ratio")
#'
#' @export
plot.bssd_compare <- function(x, which = "any", at = NULL, ...) {
  n_scen <- length(x$scenarios)
  default_axis <- is.null(at)
  if (default_axis) {
    at <- seq_len(n_scen)
  } else {
    check_num(at, "at", len = n_scen)
  }
  if (identical(which, "any")) {
    key <- x$any
    p <- key$prob_any
    ylab <- "Proportion with a signal at any analysis"
  } else {
    check_num(which, "which", integer = TRUE)
    key <- x$summary[x$summary$look == which, ]
    if (nrow(key) == 0L) {
      stop("There is no analysis ", which, ".", call. = FALSE)
    }
    p <- key$prob_signal
    ylab <- sprintf("Proportion with a signal at analysis %d", which)
  }
  args <- list(x = range(at), y = c(0, 1), type = "n", xlab = "Scenario",
               ylab = ylab)
  if (default_axis) {
    args$xaxt <- "n"
  }
  dots <- list(...)
  args[names(dots)] <- dots
  do.call(graphics::plot, args)
  if (default_axis) {
    graphics::axis(1, at = at, labels = x$scenarios)
  }
  for (j in seq_along(x$models)) {
    sel <- key$model == x$models[j]
    xx <- at[match(key$scenario[sel], x$scenarios)]
    o <- order(xx)
    graphics::lines(xx[o], p[sel][o], type = "b", lty = j, pch = j, col = j)
  }
  graphics::legend("topleft", legend = x$models,
                   lty = seq_along(x$models), pch = seq_along(x$models),
                   col = seq_along(x$models), bty = "n")
  invisible(x)
}
