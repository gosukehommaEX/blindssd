#' Number of columns of a legend at the bottom or the top
#'
#' A legend of series at the bottom or the top of a plot gets as many
#' columns as fit in a line of about 80 characters, counting each entry as
#' its label and 8 characters for the key and the space, so that long
#' labels (such as the scenarios of \code{plot.blindssd_oc()}) are not cut off
#' at the usual width of a plot; the entries continue on the next rows.
#'
#' @param labels Labels of the legend.
#' @param legend_position Position of the legend.
#'
#' @return The number of columns, or \code{NULL} (the default of ggplot2)
#'   for a legend on the left or the right.
#' @keywords internal
#' @noRd
legend_ncol <- function(labels, legend_position) {
  if (!legend_position %in% c("bottom", "top")) {
    return(NULL)
  }
  width <- max(nchar(as.character(labels))) + 8
  as.integer(max(1, min(length(labels), floor(80 / width))))
}
