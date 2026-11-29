#' Plot a boundary of event counts
#'
#' Draws the smallest event count with a signal (or that count divided by
#' the number of subjects or the exposure) against the number of subjects
#' or the exposure, as a step function: a count on or above the line gives a
#' signal.
#'
#' @param x An object of class \code{bssd_boundary} from
#'   \code{\link{bppt_boundary}} or \code{\link{signal_count}}.
#' @param scale \code{"count"} or \code{"proportion"} (the count divided by
#'   the number of subjects or the exposure).
#' @param ... Further graphical arguments of \code{\link[graphics]{plot}},
#'   which replace the defaults (for example \code{xlab}, \code{ylim} or
#'   \code{col}).
#'
#' @return \code{x}, invisibly.
#'
#' @seealso \code{\link{bppt_boundary}}, \code{\link{signal_count}}
#'
#' @examples
#' b <- bppt_boundary(n = seq(20, 198, by = 2), prior = c(2, 18),
#'                    crit = 0.10, cutoff = 0.8)
#' plot(b)
#' plot(b, scale = "proportion")
#'
#' @export
plot.bssd_boundary <- function(x, scale = c("count", "proportion"), ...) {
  scale <- match.arg(scale)
  size_name <- if ("n" %in% names(x)) "n" else "exposure"
  s <- x[[size_name]]
  y <- x[["y_crit"]]
  ylab <- "Smallest count with a signal"
  if (scale == "proportion") {
    y <- y / s
    ylab <- if (size_name == "n") "Smallest proportion with a signal" else
      "Smallest rate with a signal"
  }
  args <- list(x = s, y = y, type = "s",
               xlab = if (size_name == "n") "Number of subjects" else
                 "Exposure",
               ylab = ylab)
  dots <- list(...)
  args[names(dots)] <- dots
  do.call(graphics::plot, args)
  invisible(x)
}
