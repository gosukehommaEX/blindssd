#' Print a control chart of the total event count
#'
#' Prints the quantiles of the prior predictive distribution of the total
#' event count from \code{\link{count_chart}}.
#'
#' @param x An object of class \code{blindssd_chart}.
#' @param ... Further arguments of \code{\link[base]{print.data.frame}}.
#'
#' @return \code{x}, invisibly.
#'
#' @seealso \code{\link{count_chart}}, \code{\link{plot.blindssd_chart}}
#'
#' @examples
#' print(count_chart(n = c(200, 1000, 2000), prior_c = c(52, 348)))
#'
#' @export
print.blindssd_chart <- function(x, ...) {
  lik <- attr(x, "likelihood")
  cat("Control chart of the total event count",
      if (!is.null(lik)) paste0(" (", lik, " likelihood)"), "\n", sep = "")
  y <- x
  attr(y, "likelihood") <- NULL
  class(y) <- "data.frame"
  print(y, ...)
  invisible(x)
}
