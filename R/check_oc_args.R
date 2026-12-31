#' Check the arguments shared by sim_oc() and compare_oc()
#'
#' The settings are passed on with \code{do.call()}, so a wrong name of an
#' element would be ignored, or completed by partial matching, without a
#' message. All names are therefore compared with the known ones before the
#' simulation starts.
#'
#' @param design,models,priors,rr0,cutoff,t_star,control Arguments of
#'   \code{sim_oc}.
#'
#' @return Character vector of all available models, in their order.
#' @keywords internal
#' @noRd
check_oc_args <- function(design, models, priors, rr0, cutoff, t_star,
                          control) {
  check_names <- function(x, known, name) {
    nm <- names(x)
    if (length(x) > 0L && (is.null(nm) || any(is.na(nm) | nm == ""))) {
      stop("All elements of '", name, "' must be named. The elements are: ",
           paste(known, collapse = ", "), ".", call. = FALSE)
    }
    unknown <- setdiff(nm, known)
    if (length(unknown) > 0L) {
      stop("Unknown element(s) in '", name, "': ",
           paste(unknown, collapse = ", "), ". The elements are: ",
           paste(known, collapse = ", "), ".", call. = FALSE)
    }
    if (anyDuplicated(nm) > 0L) {
      stop("The names of the elements of '", name, "' must be different.",
           call. = FALSE)
    }
  }

  if (!is.list(design)) {
    stop("'design' must be a list of arguments of sim_blinded().",
         call. = FALSE)
  }
  check_names(design, names(formals(sim_blinded)), "design")

  # element of 'priors' for each model
  element <- c(BDRIBS1 = "bdribs", BDRIBS2 = "bdribs", EXP_BERN = "expbern",
               LL_BERN = "llbern", EXPTIME = "exptime", MAPBERN = "mapbern",
               BINBETA = "binbeta", CANARY = "canary", BPPT = "bppt",
               SPRT = "sprt", MAXSPRT = "maxsprt")
  all_models <- names(element)
  if (!is.character(models) || length(models) == 0L ||
        any(!models %in% all_models)) {
    stop("'models' must be a subset of ",
         paste(all_models, collapse = ", "), ".", call. = FALSE)
  }
  if (anyDuplicated(models) > 0L) {
    stop("'models' must not contain a model more than once.", call. = FALSE)
  }

  # settings of each element; the first ones are required
  known <- list(bdribs = c("lambda_hp", "pt_hp", "df", "p_prior"),
                expbern = c("lambda_hp", "pt_hp", "df", "p_prior"),
                llbern = c("mu_hp", "sigma_hp", "pt_hp", "df_p", "mu_d_prior",
                           "sigma_d_prior"),
                exptime = c("prior_c", "prior_d", "rate0"),
                mapbern = c("prior_c", "prior_d", "rate0"),
                binbeta = c("prior_c", "prior_d", "p0"),
                canary = c("prior_c", "metric", "metric_prior", "likelihood",
                           "crit"),
                bppt = c("prior", "crit", "likelihood"),
                sprt = c("rate0", "rate1", "alpha", "beta", "llr_crit",
                         "likelihood"),
                maxsprt = c("rate0", "llr_crit", "min_events", "likelihood"))
  n_required <- c(bdribs = 2L, expbern = 2L, llbern = 3L, exptime = 2L,
                  mapbern = 1L, binbeta = 2L, canary = 1L, bppt = 2L,
                  sprt = 2L, maxsprt = 2L)
  if (!is.list(priors)) {
    stop("'priors' must be a list.", call. = FALSE)
  }
  check_names(priors, names(known), "priors")
  for (p in names(priors)) {
    x <- priors[[p]]
    name <- paste0("priors$", p)
    if (is.null(x)) {
      next
    }
    if (!is.list(x)) {
      stop("'", name, "' must be a list.", call. = FALSE)
    }
    check_names(x, known[[p]], name)
    # partial matching of these values would not be seen by sim_oc()
    if (!is.null(x[["likelihood"]]) &&
          !(identical(x[["likelihood"]], "binomial") ||
              identical(x[["likelihood"]], "poisson"))) {
      stop("'", name, "$likelihood' must be \"binomial\" or \"poisson\".",
           call. = FALSE)
    }
    if (!is.null(x[["metric"]]) &&
          !(identical(x[["metric"]], "ratio") ||
              identical(x[["metric"]], "difference") ||
              identical(x[["metric"]], "odds"))) {
      stop("'", name, "$metric' must be \"ratio\", \"difference\" or ",
           "\"odds\".", call. = FALSE)
    }
  }
  # EXP_BERN uses the settings of BDRIBS when it has none
  given <- names(priors)[!vapply(priors, is.null, logical(1))]
  need <- element[models]
  if (!"expbern" %in% given) {
    need[need == "expbern"] <- "bdribs"
  }
  need <- unique(unname(need))
  missing_prior <- setdiff(need, given)
  if (length(missing_prior) > 0L) {
    stop("'priors' must contain: ", paste(missing_prior, collapse = ", "),
         ".", call. = FALSE)
  }
  for (p in need) {
    required <- known[[p]][seq_len(n_required[[p]])]
    if (!all(required %in% names(priors[[p]]))) {
      stop("'priors$", p, "' must contain ",
           paste0("'", required, "'", collapse = " and "),
           if (p == "maxsprt") {
             paste(" ('llr_crit' is computed with maxsprt_boundary() for the",
                   "planned analyses)")
           }, ".", call. = FALSE)
    }
  }

  check_num(rr0, "rr0", lower = 0, lower_open = TRUE)
  check_num(cutoff, "cutoff", lower = 0, upper = 1, lower_open = TRUE,
            upper_open = TRUE)
  if (!is.null(t_star)) {
    check_num(t_star, "t_star", lower = 0, lower_open = TRUE)
  } else if ("LL_BERN" %in% models) {
    stop("'t_star' must be given for LL_BERN.", call. = FALSE)
  }

  if (!is.list(control)) {
    stop("'control' must be a list.", call. = FALSE)
  }
  check_names(control, c("EXP_BERN", "LL_BERN", "EXPTIME", "MAPBERN",
                         "BINBETA", "CANARY"), "control")
  if (!all(vapply(control, is.list, logical(1)))) {
    stop("Each element of 'control' must be a list.", call. = FALSE)
  }
  all_models
}
