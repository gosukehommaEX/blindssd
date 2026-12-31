#' Stop when a required argument is not given
#'
#' @param is_missing Logical; \code{missing()} of the argument in the calling
#'   function.
#' @param name Name of the argument.
#' @param what Description of the argument for the error message.
#'
#' @return \code{NULL}, invisibly.
#' @keywords internal
#' @noRd
check_given <- function(is_missing, name, what) {
  if (is_missing) {
    stop("'", name, "' (", what, ") must be given.", call. = FALSE)
  }
  invisible(NULL)
}
