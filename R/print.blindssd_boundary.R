#' Print a boundary of event counts
#'
#' Prints the smallest event count with a signal for each number of subjects
#' (or exposure), as returned by \code{\link{bppt_boundary}},
#' \code{\link{signal_count}}, \code{\link{sprt_boundary}} and
#' \code{\link{maxsprt_boundary}}, for the last two with the critical value of
#' the log likelihood ratio.
#'
#' @param x An object of class \code{blindssd_boundary}.
#' @param ... Further arguments of \code{\link[base]{print.data.frame}}.
#'
#' @return \code{x}, invisibly.
#'
#' @seealso \code{\link{plot.blindssd_boundary}}
#'
#' @examples
#' b <- bppt_boundary(n = seq(20, 100, by = 20), prior = c(2, 18),
#'                    crit = 0.10, cutoff = 0.8)
#' print(b)
#'
#' @export
print.blindssd_boundary <- function(x, ...) {
  method <- attr(x, "method")
  cat("Smallest event count with a signal",
      if (!is.null(method)) paste0(" (", method, ")"), "\n", sep = "")
  llr_crit <- attr(x, "llr_crit")
  if (!is.null(llr_crit)) {
    cat("Critical value of the log likelihood ratio: ",
        format(signif(llr_crit, 4)), "\n", sep = "")
  }
  prob_null <- attr(x, "prob_null")
  if (!is.null(prob_null)) {
    cat("Probability of a signal at any planned analysis under rate0: ",
        format(signif(prob_null, 3)), "\n", sep = "")
  }
  y <- x
  attr(y, "method") <- NULL
  attr(y, "llr_crit") <- NULL
  attr(y, "prob_null") <- NULL
  class(y) <- "data.frame"
  print(y, ...)
  invisible(x)
}
