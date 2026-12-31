#' Shape parameters of Beta priors, one row per study
#'
#' Checks the Beta prior of the control probabilities of several studies and
#' returns it as a matrix.
#'
#' @param x \code{c(a, b)} for all studies, or a matrix with one row
#'   \code{c(a_s, b_s)} per study.
#' @param name Name of the argument used in the error message.
#' @param n_s Number of studies.
#'
#' @return Matrix with \code{n_s} rows and two columns.
#' @keywords internal
#' @noRd
beta_prior_rows <- function(x, name, n_s) {
  if (is.matrix(x)) {
    if (nrow(x) != n_s || ncol(x) != 2L) {
      stop("'", name, "' must be c(a, b) or a matrix with one row per study.",
           call. = FALSE)
    }
  } else {
    check_num(x, name, len = 2L)
    x <- matrix(x, n_s, 2L, byrow = TRUE)
  }
  check_num(as.vector(x), name, len = NULL, lower = 0, lower_open = TRUE)
  x
}
