#' Compare the operating characteristics of the models by simulation
#'
#' Simulates blinded trials of one design under several scenarios of the
#' true event distributions and applies several models to the same
#' simulated trials (\code{\link{sim_oc}}), to compare, when a trial is
#' planned, how often each model declares a signal: the false positive rate
#' under a scenario without an effect and the power under scenarios with an
#' increased risk, at each analysis and at any analysis, and the analysis of
#' the first signal.
#'
#' @details
#' For each scenario, the elements of \code{design} named in the scenario are
#' replaced (for example \code{par_d}, or \code{par_p} for a misspecified
#' placebo rate), and \code{\link{sim_oc}} is called with \code{keep = TRUE}
#' and the same \code{seed}. All models are therefore applied to the same
#' simulated trials, and the scenarios use the same random numbers, which
#' makes the differences between models and between scenarios more precise
#' than with independent simulations. The analysis of the first signal of a
#' trial is the first analysis at which its posterior probability exceeds
#' \code{cutoff}, or at which the log likelihood ratio reaches its critical
#' value for the frequentist rules \code{"SPRT"} and \code{"MAXSPRT"}; a
#' failed fit counts as no signal. The models of the pooled count
#' (\code{"BINBETA"}, \code{"CANARY"} and \code{"BPPT"}) and these two
#' rules are compared with the models of subject-level data in the same way;
#' for a design with one analysis at which all subjects have been followed up
#' for the same time, their exact probabilities of a signal are given by
#' \code{\link{count_oc}} and \code{\link{bppt_oc}}.
#'
#' With \code{n_cores > 1}, the scenarios are simulated in parallel with
#' \code{\link[parallel]{parLapply}}. The workers load the installed package
#' from the library paths of the session, and the function stops if they do
#' not find the version that is running in the session (when working with
#' the source, run \code{devtools::install()} first). The results do not
#' depend on \code{n_cores}.
#'
#' @param n_sim Number of simulated trials per scenario.
#' @param design List of arguments of \code{\link{sim_blinded}} shared by the
#'   scenarios.
#' @param scenarios Named list of scenarios, each a list of arguments of
#'   \code{\link{sim_blinded}} that replace those of \code{design}. Unnamed
#'   scenarios are called \code{scenario1}, \code{scenario2}, ...
#' @param models,priors,rr0,cutoff,t_star,control Arguments of
#'   \code{\link{sim_oc}}.
#' @param seed Seed of the random numbers, the same for all scenarios; drawn
#'   at random if \code{NULL}.
#' @param n_cores Number of parallel workers.
#'
#' @return An object of class \code{blindssd_compare}: a list with elements
#' \describe{
#'   \item{\code{summary}}{the summaries of \code{\link{sim_oc}} of all
#'     scenarios, with the column \code{scenario} first (one row per
#'     scenario, analysis and model);}
#'   \item{\code{first}}{one row per scenario, model and analysis with the
#'     proportion \code{prob_first} of trials whose first signal is at the
#'     analysis and the proportion \code{prob_cum} with a signal at or before
#'     it;}
#'   \item{\code{any}}{one row per scenario and model with the proportion
#'     \code{prob_any} of trials with a signal at some analysis and its Monte
#'     Carlo standard error \code{se};}
#'   \item{\code{truth}}{the true cumulative incidences at \code{t_star} of
#'     each scenario (\code{NULL} without \code{t_star});}
#'   \item{\code{scenarios}, \code{models}, \code{n_sim}, \code{seed},
#'     \code{rr0}, \code{cutoff}}{the settings.}
#' }
#'
#' @seealso \code{\link{sim_oc}}, \code{\link{print.blindssd_compare}},
#'   \code{\link{plot.blindssd_compare}}, and \code{\link{bppt_oc}} and
#'   \code{\link{count_oc}} for the exact operating characteristics of rules
#'   on the pooled count.
#'
#' @examples
#' design <- list(n = 100, k = 1, accrual = 0, follow_up = 52,
#'                analysis_time = c(26, 52), dist = "exponential",
#'                par_p = -log(0.9) / 52, par_d = -log(0.9) / 52)
#' scenarios <- list(null = list(par_d = -log(0.9) / 52),
#'                   doubled = list(par_d = -log(0.8) / 52))
#' cmp <- compare_oc(20, design, scenarios, models = c("BDRIBS1", "BDRIBS2"),
#'                   priors = list(bdribs = list(lambda_hp = -log(0.9) / 52,
#'                                               pt_hp = 2000)),
#'                   seed = 1)
#' cmp
#'
#' @export
compare_oc <- function(n_sim, design, scenarios,
                       models = c("BDRIBS1", "BDRIBS2", "EXP_BERN", "LL_BERN"),
                       priors, rr0 = 1, cutoff = 0.95, t_star = NULL,
                       control = list(), seed = NULL, n_cores = 1L) {
  check_num(n_sim, "n_sim", lower = 1, integer = TRUE)
  check_num(n_cores, "n_cores", lower = 1, integer = TRUE)
  check_given(missing(priors), "priors",
              "a list with the prior settings of the models")
  if (!is.list(design)) {
    stop("'design' must be a list of arguments of sim_blinded().",
         call. = FALSE)
  }
  if (!is.list(scenarios) || length(scenarios) == 0L ||
        !all(vapply(scenarios, is.list, logical(1)))) {
    stop("'scenarios' must be a list of lists of arguments of ",
         "sim_blinded().", call. = FALSE)
  }
  nm <- names(scenarios)
  if (is.null(nm)) {
    nm <- rep("", length(scenarios))
  }
  nm[nm == ""] <- paste0("scenario", seq_along(scenarios))[nm == ""]
  if (anyDuplicated(nm) > 0L) {
    stop("The names of 'scenarios' must be different.", call. = FALSE)
  }
  # sim_oc() checks the same arguments, but only after the workers start
  for (sc in scenarios) {
    d <- design
    d[names(sc)] <- sc
    check_oc_args(d, models, priors, rr0, cutoff, t_star, control)
  }
  if (is.null(seed)) {
    seed <- sample.int(.Machine$integer.max, 1L)
  }
  check_num(seed, "seed", integer = TRUE)

  args <- list(n_sim = n_sim, design = design, scenarios = scenarios,
               models = models, priors = priors, rr0 = rr0, cutoff = cutoff,
               t_star = t_star, control = control, seed = seed)
  out <- if (n_cores > 1L) {
    cl <- parallel::makeCluster(min(n_cores, length(scenarios)))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    # the workers use the library paths of this session, and the installed
    # package has to be of the version that is running here; a function of
    # this namespace would load the package before the paths are set
    version <- unname(getNamespaceVersion("blindssd"))
    ready <- function(paths, version) {
      .libPaths(paths)
      requireNamespace("blindssd", quietly = TRUE) &&
        identical(unname(getNamespaceVersion("blindssd")), version)
    }
    environment(ready) <- globalenv()
    ok <- parallel::clusterCall(cl, ready, .libPaths(), version)
    if (!all(unlist(ok))) {
      stop("The workers cannot load an installed blindssd of the same ",
           "version (", version, "). Install the package, or use ",
           "n_cores = 1.", call. = FALSE)
    }
    parallel::parLapply(cl, seq_along(scenarios), oc_scenario, args = args)
  } else {
    lapply(seq_along(scenarios), oc_scenario, args = args)
  }

  summ <- do.call(rbind, lapply(seq_along(out), function(i) {
    data.frame(scenario = nm[i], out[[i]]$summary, stringsAsFactors = FALSE)
  }))
  # analysis of the first signal of each trial
  first <- do.call(rbind, lapply(seq_along(out), function(i) {
    r <- out[[i]]$results
    looks <- sort(unique(r$look))
    do.call(rbind, lapply(models, function(m) {
      x <- r[r$model == m, ]
      sig <- !is.na(x$signal) & x$signal
      first_look <- vapply(split(seq_len(nrow(x)), x$sim), function(j) {
        hit <- which(sig[j])
        if (length(hit) == 0L) 0 else x$look[j][hit[1L]]
      }, numeric(1))
      pf <- vapply(looks, function(l) mean(first_look == l), numeric(1))
      data.frame(scenario = nm[i], model = m, look = looks,
                 prob_first = pf, prob_cum = cumsum(pf),
                 stringsAsFactors = FALSE)
    }))
  }))
  rownames(summ) <- NULL
  rownames(first) <- NULL
  last <- first[first$look == max(first$look), ]
  any_signal <- data.frame(scenario = last$scenario, model = last$model,
                           prob_any = last$prob_cum,
                           se = sqrt(last$prob_cum * (1 - last$prob_cum) /
                                       n_sim),
                           stringsAsFactors = FALSE)
  rownames(any_signal) <- NULL
  truth <- NULL
  if (!is.null(t_star)) {
    truth <- do.call(rbind, lapply(seq_along(out), function(i) {
      data.frame(scenario = nm[i], t(out[[i]]$truth),
                 stringsAsFactors = FALSE)
    }))
  }
  res <- list(summary = summ, first = first, any = any_signal, truth = truth,
              scenarios = nm, models = models, n_sim = n_sim, seed = seed,
              rr0 = rr0, cutoff = cutoff)
  class(res) <- "blindssd_compare"
  res
}
