#' Warn about arguments of a plot method that are not used
#'
#' The plot methods return ggplot objects; the graphical arguments of base
#' R (such as \code{main} or \code{xlim}) are not used.
#'
#' @param ... Arguments passed to the plot method beyond its own.
#'
#' @return \code{NULL}, invisibly.
#' @keywords internal
#' @noRd
check_dots <- function(...) {
  if (...length() > 0L) {
    nm <- names(list(...))
    nm <- if (is.null(nm)) rep("", ...length()) else nm
    nm[nm == ""] <- "(unnamed)"
    warning("Arguments not used: ", paste(nm, collapse = ", "), ". The ",
            "plot is a ggplot object, which can be changed with ggplot2 ",
            "functions (for example + ggplot2::coord_cartesian()).",
            call. = FALSE)
  }
  invisible(NULL)
}
