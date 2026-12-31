#' Summarize a posterior for safety signal detection as a data frame
#'
#' @param object An object of class \code{blindssd_post}.
#' @param ... Not used.
#'
#' @return A data frame with one row and the columns
#' \describe{
#'   \item{\code{model}}{Name of the model.}
#'   \item{\code{quantity}, \code{crit}, \code{prob}}{The tested quantity,
#'     its critical value, and the posterior probability that the quantity
#'     exceeds the critical value.}
#'   \item{\code{cutoff}, \code{signal}}{The threshold of \code{prob}, and
#'     whether \code{prob} exceeds it.}
#'   \item{\code{rr_mean}, \code{rr_median}, \code{rr_lower},
#'     \code{rr_upper}}{Posterior mean, median and limits of the credible
#'     interval of the ratio of study drug to control (placebo). Two models
#'     have another quantity here: the difference or the odds ratio for
#'     \code{\link{canary_post}} with these metrics, and the pooled
#'     proportion or rate for \code{\link{bppt_post}}. When a critical value
#'     of the study drug parameter is given (\code{rate0} of
#'     \code{\link{exptime_post}} and \code{\link{mapbern_post}}, \code{p0}
#'     of \code{\link{binbeta_post}}), \code{quantity}, \code{crit} and
#'     \code{prob} refer to that parameter, and these four columns still
#'     refer to the ratio.}
#'   \item{\code{ip_placebo}, \code{ip_drug}, \code{ip_difference}}{Posterior
#'     means of the cumulative incidences at \code{t_star} and of their
#'     difference; \code{NA} when \code{t_star} was not given.}
#'   \item{\code{error}}{Estimate of the integration error of \code{prob};
#'     \code{NA} when it was not computed, which is always the case for
#'     \code{\link{bdribs_post}} (adaptive quadrature with a relative
#'     tolerance of \code{1e-10}).}
#' }
#'
#' @seealso \code{\link{bdribs_post}}, \code{\link{binbeta_post}},
#'   \code{\link{multibin_post}}, \code{\link{canary_post}},
#'   \code{\link{expbern_post}}, \code{\link{llbern_post}},
#'   \code{\link{exptime_post}}, \code{\link{mapbern_post}},
#'   \code{\link{bppt_post}}
#'
#' @examples
#' fit <- bdribs_post(y = 5, exposure = 500, k = 2, lambda_hp = 18 / 4000,
#'                    pt_hp = 4000, t_star = 1)
#' summary(fit)
#'
#' @export
summary.blindssd_post <- function(object, ...) {
  inc <- object$incidence
  if (is.null(inc)) {
    inc <- c(placebo = NA_real_, drug = NA_real_, difference = NA_real_)
  }
  data.frame(model = object$model,
             quantity = object$rr_label,
             crit = object$rr0,
             prob = object$prob,
             cutoff = object$cutoff,
             signal = object$signal,
             rr_mean = unname(object$rr["mean"]),
             rr_median = unname(object$rr["median"]),
             rr_lower = unname(object$rr["lower"]),
             rr_upper = unname(object$rr["upper"]),
             ip_placebo = unname(inc["placebo"]),
             ip_drug = unname(inc["drug"]),
             ip_difference = unname(inc["difference"]),
             error = object$integration$error,
             stringsAsFactors = FALSE)
}
