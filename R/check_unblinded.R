#' Check the data of unblinded studies
#'
#' @param x Data frame with one row per study and the columns \code{y_c},
#'   \code{n_c}, \code{y_d} and \code{n_d} (numbers of subjects with the
#'   event and of subjects in the control and the study drug group). Other
#'   columns, such as a study name, are not used.
#'
#' @return Data frame with these four columns, rounded to integers.
#' @keywords internal
#' @noRd
check_unblinded <- function(x) {
  cols <- c("y_c", "n_c", "y_d", "n_d")
  if (!is.data.frame(x) || nrow(x) == 0L || !all(cols %in% names(x))) {
    stop("'unblinded' must be a data frame with one row per study and the ",
         "columns y_c, n_c, y_d and n_d.", call. = FALSE)
  }
  for (v in cols) {
    check_num(x[[v]], paste0("unblinded$", v), len = NULL,
              lower = if (startsWith(v, "n")) 1 else 0, integer = TRUE)
  }
  if (any(x$y_c > x$n_c) || any(x$y_d > x$n_d)) {
    stop("The numbers of subjects with the event in 'unblinded' must not ",
         "exceed the numbers of subjects.", call. = FALSE)
  }
  out <- as.data.frame(lapply(x[cols], round))
  rownames(out) <- NULL
  out
}
