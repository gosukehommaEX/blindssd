#' Print a boundary of event counts
#'
#' Prints the smallest event count with a signal for each number of subjects
#' (or exposure), as returned by \code{\link{bppt_boundary}} and
#' \code{\link{signal_count}}.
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
  y <- x
  attr(y, "method") <- NULL
  class(y) <- "data.frame"
  print(y, ...)
  invisible(x)
}
