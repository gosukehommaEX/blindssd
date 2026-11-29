#' Plot a control chart of the total event count
#'
#' Draws the quantiles of the total event count from
#' \code{\link{count_chart}}, divided by the number of subjects (or the
#' exposure), against the number of subjects: the control charts of Gould
#' (2016, Figure 2). An observed overall event rate above the line of the
#' upper quantile suggests more events than the priors anticipate.
#'
#' @param x An object of class \code{bssd_chart}.
#' @param ... Further graphical arguments of \code{\link[graphics]{plot}},
#'   which replace the defaults (for example \code{ylim} or \code{main}).
#'
#' @return \code{x}, invisibly.
#'
#' @references
#' Gould, A. L. (2016). Control charts for monitoring accumulating adverse
#' event count frequencies from single and multiple blinded trials.
#' \emph{Statistics in Medicine}, 35(30), 5561--5578.
#' \doi{10.1002/sim.7073}
#'
#' @seealso \code{\link{count_chart}}, \code{\link{print.bssd_chart}}
#'
#' @examples
#' plot(count_chart(n = seq(200, 2000, by = 100), prior_c = c(52, 348),
#'                  prior_d = c(13, 87)))
#'
#' @export
plot.bssd_chart <- function(x, ...) {
  q_cols <- grep("^q", names(x), value = TRUE)
  y <- as.matrix(as.data.frame(x)[q_cols]) / x$n
  poisson <- identical(attr(x, "likelihood"), "poisson")
  args <- list(x = range(x$n), y = range(y, na.rm = TRUE), type = "n",
               xlab = if (poisson) "Exposure" else "Number of subjects",
               ylab = if (poisson) "Total event count / exposure" else
                 "Total event count / number of subjects")
  dots <- list(...)
  args[names(dots)] <- dots
  do.call(graphics::plot, args)
  for (j in seq_along(q_cols)) {
    graphics::lines(x$n, y[, j], type = "s", lty = j)
  }
  lab <- paste0(100 * as.numeric(sub("^q", "", q_cols)), "% quantile")
  graphics::legend("topright", legend = lab, lty = seq_along(q_cols),
                   bty = "n")
  invisible(x)
}
