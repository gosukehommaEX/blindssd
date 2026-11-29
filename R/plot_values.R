#' Values of an aesthetic of a plot
#'
#' Returns the values given by the user for the elements or the series of a
#' plot (colors, line types or point shapes), or the defaults.
#'
#' @param values Values given by the user, or \code{NULL} for the defaults.
#' @param default Default values, one for each element or series.
#' @param name Name of the argument used in the error message.
#'
#' @return The first \code{length(default)} values of \code{values}, or
#'   \code{default}, with the names of \code{default}.
#' @keywords internal
#' @noRd
plot_values <- function(values, default, name) {
  if (is.null(values)) {
    return(default)
  }
  if (!is.atomic(values) || length(values) < length(default) ||
      anyNA(values)) {
    stop("'", name, "' must have at least ", length(default), " values.",
         call. = FALSE)
  }
  out <- values[seq_along(default)]
  names(out) <- names(default)
  out
}
