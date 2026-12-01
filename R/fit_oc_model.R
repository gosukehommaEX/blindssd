#' Fit one model to one simulated blinded data set
#'
#' @param model One of \code{"BDRIBS1"}, \code{"BDRIBS2"}, \code{"EXP_BERN"},
#'   \code{"LL_BERN"}, \code{"EXPTIME"}, \code{"MAPBERN"}, \code{"BINBETA"},
#'   \code{"CANARY"} and \code{"BPPT"}.
#' @param d Data frame of one analysis from \code{sim_blinded}.
#' @param k Randomization ratio.
#' @param priors List of prior settings (see \code{sim_oc}).
#' @param rr0,cutoff,t_star Settings passed to the posterior function.
#' @param control List of \code{control} arguments for \code{"EXP_BERN"},
#'   \code{"LL_BERN"}, \code{"EXPTIME"}, \code{"MAPBERN"}, \code{"BINBETA"}
#'   and \code{"CANARY"}.
#'
#' @return An object of class \code{blindssd_post}.
#' @keywords internal
#' @noRd
fit_oc_model <- function(model, d, k, priors, rr0, cutoff, t_star, control) {
  common <- list(k = k, rr0 = rr0, cutoff = cutoff, t_star = t_star,
                 details = FALSE)
  ctrl_of <- function(m) if (is.null(control[[m]])) list() else control[[m]]
  # exptime_post() and mapbern_post() have no t_star
  common2 <- common[names(common) != "t_star"]
  switch(model,
         BDRIBS1 = do.call(bdribs_post,
                           c(list(y = sum(d$event),
                                  exposure = sum(d$follow_up)),
                             common, priors$bdribs)),
         BDRIBS2 = do.call(bdribs_post,
                           c(list(y = sum(d$event),
                                  exposure = sum(d$time_at_risk)),
                             common, priors$bdribs)),
         EXP_BERN = do.call(expbern_post,
                            c(list(y = d$event, t = d$follow_up), common,
                              list(control = ctrl_of("EXP_BERN")),
                              priors$expbern)),
         LL_BERN = do.call(llbern_post,
                           c(list(y = d$event, t = d$follow_up), common,
                             list(control = ctrl_of("LL_BERN")),
                             priors$llbern)),
         EXPTIME = do.call(exptime_post,
                           c(list(y = d$event, t = d$time_at_risk), common2,
                             list(control = ctrl_of("EXPTIME")),
                             priors$exptime)),
         MAPBERN = do.call(mapbern_post,
                           c(list(y = d$event, t = d$follow_up), common2,
                             list(control = ctrl_of("MAPBERN")),
                             priors$mapbern)),
         # the models of the pooled count: the number of subjects with the
         # event among the enrolled subjects (or in the total time at risk
         # for a Poisson likelihood)
         BINBETA = do.call(binbeta_post,
                           c(list(y = sum(d$event), n = nrow(d)), common2,
                             list(control = ctrl_of("BINBETA")),
                             priors$binbeta)),
         CANARY = {
           pc <- priors$canary
           pois <- identical(pc$likelihood, "poisson")
           # crit is rr0 unless it is given, or the default of canary_post()
           # for the difference
           if (is.null(pc$crit) && !identical(pc$metric, "difference")) {
             pc$crit <- rr0
           }
           do.call(canary_post,
                   c(list(y = sum(d$event),
                          n = if (pois) sum(d$time_at_risk) else nrow(d)),
                     common[c("k", "cutoff", "details")],
                     list(control = ctrl_of("CANARY")), pc))
         },
         BPPT = {
           pb <- priors$bppt
           pois <- identical(pb$likelihood, "poisson")
           pb$likelihood <- NULL
           size <- if (pois) {
             list(exposure = sum(d$time_at_risk))
           } else {
             list(n = nrow(d))
           }
           do.call(bppt_post, c(list(y = sum(d$event)), size,
                                list(cutoff = cutoff), pb))
         })
}
