#' Merge user control settings with defaults
#'
#' Also checks the values of the settings.
#'
#' @param control Named list supplied by the user.
#' @param defaults Named list of default settings.
#'
#' @return The merged list.
#' @keywords internal
#' @noRd
merge_control <- function(control, defaults) {
  if (!is.list(control)) {
    stop("'control' must be a list.", call. = FALSE)
  }
  unknown <- setdiff(names(control), names(defaults))
  if (length(unknown) > 0L) {
    stop("Unknown element(s) in 'control': ",
         paste(unknown, collapse = ", "), call. = FALSE)
  }
  if (length(control) > 0L && is.null(names(control))) {
    stop("The elements of 'control' must be named.", call. = FALSE)
  }
  defaults[names(control)] <- control
  # the numbers of nodes have a lower limit, because the error estimate can
  # be smaller than the error when there are very few nodes
  for (nm in names(control)) {
    x <- control[[nm]]
    name <- paste0("control$", nm)
    if (startsWith(nm, "n_")) {
      check_num(x, name, lower = 8, integer = TRUE)
    } else if (nm == "max_iter") {
      check_num(x, name, lower = 1, integer = TRUE)
    } else if (nm == "eps") {
      check_num(x, name, lower = 0, upper = 1e-3, lower_open = TRUE)
    } else if (nm == "check" && !(isTRUE(x) || isFALSE(x))) {
      stop("'", name, "' must be TRUE or FALSE.", call. = FALSE)
    }
  }
  defaults
}
