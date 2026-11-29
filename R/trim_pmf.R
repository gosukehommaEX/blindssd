#' Remove the negligible tails of a probability vector
#'
#' Keeps the elements from the first to the last one that exceed \code{rel}
#' times the largest element.
#'
#' @param p Probabilities of the values 0, 1, 2, ... of a count.
#' @param rel Relative threshold.
#'
#' @return A list with the kept probabilities \code{p} and the value
#'   \code{offset} of the count of their first element.
#' @keywords internal
#' @noRd
trim_pmf <- function(p, rel = 1e-20) {
  keep <- which(p > rel * max(p))
  i1 <- keep[1L]
  i2 <- keep[length(keep)]
  list(p = p[i1:i2], offset = i1 - 1L)
}
