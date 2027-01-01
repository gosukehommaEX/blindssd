#' blindssd: Safety Signal Detection for Blinded Clinical Trial Data
#'
#' @description
#' The package computes the posterior probability of a safety signal from
#' blinded clinical trial data with published Bayesian methods:
#' \itemize{
#'   \item the Poisson-based model BDRIBS of Mukhopadhyay et al. (2018) with
#'     the total exposure time or the total time at risk, as specified by
#'     Duncan (2026) (\code{\link{bdribs_post}}), and the tools of Waterhouse
#'     et al. (2022) for it (\code{\link{bdribs_grid}},
#'     \code{\link{pooled_ratio}});
#'   \item the binomial model of Ball and Schnell (2016)
#'     (\code{\link{binbeta_post}}) and the model of Goren et al. (2020) for
#'     several studies (\code{\link{multibin_post}}), also with completed
#'     studies that have been unblinded (Lin et al., 2020);
#'   \item the method of Gould and Wang (2017) (\code{\link{canary_post}});
#'   \item the exponential Bernoulli and log-logistic Bernoulli mixture models
#'     of Duncan (2026) (\code{\link{expbern_post}},
#'     \code{\link{llbern_post}});
#'   \item the exposure-time Poisson model of Schnell and Ball (2016)
#'     (\code{\link{exptime_post}});
#'   \item the meta-analytic predictive prior and mixture likelihood of Brock
#'     et al. (2023) (\code{\link{map_beta}}, \code{\link{mapbern_post}});
#'   \item the Bayesian posterior probability threshold (BPPT) method for the
#'     pooled event proportion or rate of Ball (2011) and Ye et al. (2020),
#'     with the exact operating characteristics of continuous monitoring
#'     (\code{\link{bppt_post}}, \code{\link{bppt_boundary}},
#'     \code{\link{bppt_oc}});
#'   \item the control charts of the total event count of Gould (2016)
#'     (\code{\link{count_chart}}, \code{\link{rr_prior}},
#'     \code{\link{rr_cdf}}).
#' }
#' All posterior quantities are obtained by numerical integration or in
#' closed form, so no Markov chain Monte Carlo sampling is needed.
#'
#' For comparison, two frequentist rules for the pooled event count are
#' included: the sequential probability ratio test (SPRT), applied to blinded
#' data by Yao et al. (2013) and Ye et al. (2020)
#' (\code{\link{sprt_boundary}}), and the maximized SPRT of Kulldorff et al.
#' (2011) (\code{\link{maxsprt_boundary}}).
#'
#' @section Names of the arguments:
#' The arguments follow the notation of the articles, so the same role can
#' have different names:
#' \itemize{
#'   \item the critical value of the tested quantity is \code{rr0} for a
#'     ratio, \code{rate0} (\code{exptime_post()}, \code{mapbern_post()}) or
#'     \code{p0} (\code{binbeta_post()}) for the parameter of the study drug,
#'     and \code{crit} for the metric of \code{canary_post()} and for the
#'     pooled proportion or rate of the \code{bppt_*()} functions. In
#'     \code{sprt_boundary()} and \code{maxsprt_boundary()}, \code{rate0} is
#'     the pooled proportion or rate under the null hypothesis;
#'   \item \code{cutoff} is always the threshold of the posterior
#'     probability;
#'   \item the discount factor of the historical data is \code{df} in
#'     \code{bdribs_post()} and \code{expbern_post()}, and \code{df_p} in
#'     \code{llbern_post()};
#'   \item the group without the study drug is called placebo in the models
#'     of Duncan (2026) and control elsewhere;
#'   \item \code{rr_cdf()} has the prior of the study drug before that of the
#'     control. The other functions have \code{prior_c} first. Use the names
#'     of the arguments when both are given.
#' }
#'
#' @references
#' Duncan, B. (2026). Robust safety monitoring and signal detection using
#' alternatives to the standard Poisson distribution. \emph{Journal of
#' Biopharmaceutical Statistics}, 36(2), 227--244.
#' \doi{10.1080/10543406.2024.2395532}
#'
#' Kulldorff, M., Davis, R. L., Kolczak, M., Lewis, E., Lieu, T. and Platt,
#' R. (2011). A maximized sequential probability ratio test for drug and
#' vaccine safety surveillance. \emph{Sequential Analysis}, 30(1), 58--78.
#' \doi{10.1080/07474946.2011.539924}
#'
#' Mukhopadhyay, S., Waterhouse, B., and Hartford, A. (2018). Bayesian
#' detection of potential risk using inference on blinded safety data.
#' \emph{Pharmaceutical Statistics}, 17(6), 823--834. \doi{10.1002/pst.1898}
#'
#' Yao, B., Zhu, L., Jiang, Q. and Xia, H. A. (2013). Safety monitoring in
#' clinical trials. \emph{Pharmaceutics}, 5(1), 94--106.
#' \doi{10.3390/pharmaceutics5010094}
#'
#' @keywords internal
#' @useDynLib blindssd, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom ggplot2 .data
#' @importFrom stats dbinom dnorm integrate optimize pbeta pbinom pgamma
#' @importFrom stats plnorm plogis pnorm ppois qbeta qgamma qlogis qnorm
#' @importFrom stats approx rexp runif uniroot dnbinom dpois qnbinom
"_PACKAGE"
