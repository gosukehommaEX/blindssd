#' Plotmath expression of the tested quantity
#'
#' Converts the label \code{rr_label} of a result of class \code{blindssd_post}
#' into an expression for the axis and the legend of
#' \code{\link{plot.blindssd_post}}: a name with an underscore becomes a
#' subscript (\code{theta_d} is \code{theta[d]}, drawn as theta with the
#' subscript d), the ratio \code{rr} of \code{\link{binbeta_post}} and
#' \code{\link{mapbern_post}} the ratio of the study drug and control
#' parameters (\code{theta[d] / theta[c]} or \code{pi[d] / pi[c]}), and
#' \code{RR(t_star)} of \code{\link{llbern_post}} \code{RR(t^"*")}. Greek
#' names such as \code{delta} are drawn as Greek letters.
#'
#' @param x An object of class \code{blindssd_post}.
#'
#' @return A name or a call.
#' @keywords internal
#' @noRd
plot_label <- function(x) {
  lab <- x$rr_label
  subscript <- function(s) {
    m <- regmatches(s, regexec("^([A-Za-z]+)_([A-Za-z]+)$", s))[[1L]]
    if (length(m) == 3L) {
      call("[", as.name(m[2L]), as.name(m[3L]))
    } else {
      as.name(s)
    }
  }
  if (identical(lab, "rr") && !is.null(x$rate_name)) {
    sym <- sub("_d$", "", x$rate_name)
    return(call("/", subscript(paste0(sym, "_d")),
                subscript(paste0(sym, "_c"))))
  }
  if (identical(lab, "RR(t_star)")) {
    return(quote(RR(t^"*")))
  }
  subscript(lab)
}
