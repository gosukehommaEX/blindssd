#' Cumulative integrals of Chebyshev interpolants at several limits
#'
#' Evaluates the antiderivatives of \code{cheb_antideriv()} at several upper
#' limits for each interpolant at once. The Chebyshev polynomials are
#' computed by their three-term recurrence instead of
#' \code{cos(k * acos(x))} as in \code{cheb_cumint()}; the results agree up to
#' rounding, and the recurrence avoids the evaluation of the cosine for every
#' degree and limit.
#'
#' @param anti Output of \code{cheb_antideriv}.
#' @param X Matrix of upper limits on \code{[-1, 1]} with one row per column
#'   of \code{anti$B} and one column per set of limits; values outside the
#'   interval are moved to the nearest end.
#'
#' @return Matrix of the integrals from \code{-1} to \code{X}, with the
#'   dimensions of \code{X}.
#' @keywords internal
#' @noRd
cheb_cumint_mat <- function(anti, X) {
  Bt <- t(anti$B)
  X <- pmin(pmax(X, -1), 1)
  # T_0 = 1 and T_1 = X; the coefficients of each row recycle over the
  # columns of X
  t0 <- 1
  t1 <- X
  s <- Bt[, 1L] + Bt[, 2L] * X
  for (j in seq_len(ncol(Bt))[-(1:2)]) {
    t2 <- 2 * X * t1 - t0
    s <- s + Bt[, j] * t2
    t0 <- t1
    t1 <- t2
  }
  s - anti$base
}
