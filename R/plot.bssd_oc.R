#' Plot the operating characteristics of monitoring a pooled count
#'
#' Draws, for each scenario of \code{\link{bppt_oc}}, the probability of a
#' signal at or before each analysis against the number of subjects (or the
#' exposure).
#'
#' @param x An object of class \code{bssd_oc}.
#' @param ... Further graphical arguments of \code{\link[graphics]{plot}},
#'   which replace the defaults (for example \code{xlab} or \code{main}).
#'
#' @return \code{x}, invisibly.
#'
#' @seealso \code{\link{bppt_oc}}, \code{\link{print.bssd_oc}}
#'
#' @examples
#' b <- bppt_boundary(n = seq(20, 198, by = 2), prior = c(2, 18),
#'                    crit = 0.10, cutoff = 0.8)
#' plot(bppt_oc(b, rate_c = 0.10, rate_d = c(0.06, 0.10, 0.14, 0.18)))
#'
#' @export
plot.bssd_oc <- function(x, ...) {
  bl <- x$by_look
  size_name <- names(bl)[2L]
  scen <- unique(bl$scenario)
  args <- list(x = range(bl[[size_name]]), y = c(0, 1), type = "n",
               xlab = if (size_name == "n") "Number of subjects" else
                 "Exposure",
               ylab = "Probability of a signal so far")
  dots <- list(...)
  args[names(dots)] <- dots
  do.call(graphics::plot, args)
  for (i in seq_along(scen)) {
    b <- bl[bl$scenario == scen[i], ]
    graphics::lines(b[[size_name]], b$prob_cum, type = "s", lty = i, col = i)
  }
  lab <- sprintf("control %g, study drug %g", x$summary$rate_c,
                 x$summary$rate_d)
  graphics::legend("topleft", legend = lab, lty = seq_along(scen),
                   col = seq_along(scen), bty = "n")
  invisible(x)
}
