#' Print the operating characteristics of monitoring a pooled count
#'
#' Prints the summary of \code{\link{bppt_oc}}: for each scenario, the
#' probability of a signal at some analysis, the expected number of subjects
#' (or exposure) at the first signal and its quantiles.
#'
#' @param x An object of class \code{blindssd_oc}.
#' @param digits Number of significant digits.
#' @param ... Not used.
#'
#' @return \code{x}, invisibly.
#'
#' @seealso \code{\link{bppt_oc}}, \code{\link{plot.blindssd_oc}}
#'
#' @examples
#' b <- bppt_boundary(n = seq(20, 198, by = 2), prior = c(2, 18),
#'                    crit = 0.10, cutoff = 0.8)
#' print(bppt_oc(b, rate_c = 0.10, rate_d = c(0.10, 0.18), n_max = 200))
#'
#' @export
print.blindssd_oc <- function(x, digits = 4, ...) {
  n_look <- nrow(x$by_look) / nrow(x$summary)
  cat("Operating characteristics of monitoring the pooled count (",
      n_look, " analyses)\n", sep = "")
  print(x$summary, digits = digits, row.names = FALSE)
  invisible(x)
}
