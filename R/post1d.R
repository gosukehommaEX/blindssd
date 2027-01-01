#' One-dimensional posterior integration at Chebyshev points
#'
#' Evaluates the log posterior density at Chebyshev points of an interval,
#' normalizes it with Clenshaw-Curtis weights, and returns the posterior
#' distribution function from the Chebyshev series of the density. A density
#' with a kink is represented by one series on each side of it.
#'
#' @param logpost Function that takes a list with one node vector and returns
#'   the log posterior densities at the nodes.
#' @param box List with elements \code{lo} and \code{hi} (length 1).
#' @param n Number of Chebyshev points of each piece.
#' @param split Points at which the interval is split into pieces, in
#'   increasing order (points outside the interval are not used), or
#'   \code{NULL} for one piece.
#'
#' @return A list with the nodes \code{v}, the weights \code{wq} (quadrature
#'   weights times the normalized density; their sum is 1), the limits
#'   \code{edges} of the pieces and the functions
#'   \code{cdf(vq)} (distribution function) and \code{dens(vq)} (density,
#'   from the Chebyshev series).
#' @keywords internal
#' @noRd
post1d <- function(logpost, box, n, split = NULL) {
  edges <- c(box$lo, split[split > box$lo & split < box$hi], box$hi)
  n_piece <- length(edges) - 1L
  half <- diff(edges) / 2
  mid <- (edges[-1L] + edges[-(n_piece + 1L)]) / 2
  v <- as.vector(outer(cheb_nodes(n), half) + rep(mid, each = n))
  L <- logpost(list(v))
  L[is.na(L)] <- -Inf
  if (!any(is.finite(L))) {
    stop("The posterior density is zero on the whole integration interval.",
         call. = FALSE)
  }
  f <- exp(L - max(L))
  ccw <- as.vector(outer(cc_weights(n), half))
  f <- f / sum(ccw * f)
  coef <- cheb_coef_matrix(n) %*% matrix(f, n)
  anti <- cheb_antideriv(coef)
  # probability of the pieces to the left of each piece
  mass <- colSums(matrix(ccw * f, n))
  below <- cumsum(c(0, mass))[seq_len(n_piece)]
  piece <- function(vq) {
    findInterval(vq, edges[-c(1L, n_piece + 1L)]) + 1L
  }
  list(
    v = v,
    wq = ccw * f,
    edges = edges,
    cdf = function(vq) {
      # one copy of the series per point (cheb_cumint takes one limit per
      # column)
      j <- piece(vq)
      rep_anti <- list(B = anti$B[, j, drop = FALSE], base = anti$base[j])
      pmin(pmax(below[j] + cheb_cumint(rep_anti, (vq - mid[j]) / half[j]) *
                  half[j], 0), 1)
    },
    dens = function(vq) {
      j <- piece(vq)
      x <- pmin(pmax((vq - mid[j]) / half[j], -1), 1)
      colSums(t(cos(outer(acos(x), 0:(n - 1L)))) * coef[, j, drop = FALSE])
    }
  )
}
