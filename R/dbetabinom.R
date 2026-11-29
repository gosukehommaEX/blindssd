#' Beta-binomial probabilities
#'
#' @param x Counts between 0 and \code{size}.
#' @param size Number of subjects.
#' @param shape1,shape2 Parameters of the Beta distribution of the event
#'   probability.
#' @param log Logical; if \code{TRUE}, the logarithms of the probabilities
#'   are returned.
#'
#' @return Probabilities (or their logarithms) of the counts \code{x}.
#' @keywords internal
#' @noRd
dbetabinom <- function(x, size, shape1, shape2, log = FALSE) {
  lp <- lchoose(size, x) + lbeta(shape1 + x, shape2 + size - x) -
    lbeta(shape1, shape2)
  if (log) lp else exp(lp)
}
