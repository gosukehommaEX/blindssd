#' Colors of the series of a plot
#'
#' The colors of the Okabe-Ito palette, which can be told apart with the
#' common forms of color vision deficiency, without the yellow and the grey
#' that are hard to see on white.
#'
#' @param n Number of colors.
#'
#' @return Character vector of \code{n} colors, recycled after seven.
#' @keywords internal
#' @noRd
plot_palette <- function(n) {
  rep_len(c("#000000", "#E69F00", "#56B4E9", "#009E73", "#0072B2",
            "#D55E00", "#CC79A7"), n)
}
