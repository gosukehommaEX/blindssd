#' Convolution of two probability vectors
#'
#' @param a,b Probabilities of the values 0, 1, 2, ... of two independent
#'   counts.
#'
#' @return The probabilities of the values 0, 1, 2, ... of their sum, a
#'   vector of length \code{length(a) + length(b) - 1} (of length 0 if
#'   \code{a} or \code{b} has length 0).
#' @keywords internal
#' @noRd
conv_pmf <- function(a, b) {
  if (length(a) == 0L || length(b) == 0L) {
    return(numeric(0))
  }
  # loop over the shorter vector
  if (length(a) < length(b)) {
    tmp <- a
    a <- b
    b <- tmp
  }
  na <- length(a)
  out <- numeric(na + length(b) - 1L)
  for (i in seq_along(b)) {
    idx <- i:(i + na - 1L)
    out[idx] <- out[idx] + b[i] * a
  }
  out
}
