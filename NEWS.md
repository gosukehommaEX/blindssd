# blindssd 0.2.0.9000

* Two frequentist rules for the pooled event count are included for
  comparison with the Bayesian methods. Both functions return class
  `blindssd_boundary`, so that `bppt_oc()` gives the exact operating
  characteristics:
  * `sprt_boundary()`: the smallest count with a signal of the sequential
    probability ratio test (SPRT), as Yao et al. (2013) and Ye et al. (2020)
    apply it to blinded data, for the binomial or the Poisson likelihood.
  * `maxsprt_boundary()`: the same for the maximized SPRT (MaxSPRT) of
    Kulldorff et al. (2011), with a critical value for which the probability
    of a signal at any of the planned analyses is at most `alpha` under the
    background rate, and with an optional smallest number of events.
* `sim_oc()` and `compare_oc()` also run these rules, as the models `"SPRT"`
  and `"MAXSPRT"` with the settings in `priors$sprt` and `priors$maxsprt`. The
  results of the other models are unchanged.
* `vignette("sprt")` describes the two rules and compares them with the
  Bayesian posterior probability threshold (BPPT) method.
* `multibin_post()` has the new arguments `unblinded`, `prior_c_unblinded` and
  `weight` for the meta-analysis of blinded and unblinded studies of Lin et
  al. (2020): completed studies that have been unblinded are included with
  their event counts by group, and the blinded studies can be given less
  weight. The model without these arguments is unchanged.
  `vignette("binbeta")` has a new section about it, `inst/reproduce`
  reproduces Figures 2 to 5 of the article, and `inst/validation` compares the
  function with Python and with MCMC.
* Bug fixes, which change results of blindssd 0.2.0:
  * `map_beta()` with subject-level data (`y`, `t` and `study`) gave a wrong
    prior when a historical arm had no event: the prior was too far from
    zero, without a message. In examples with three arms of 40 subjects
    without events, the posterior probability of `mapbern_post()` was too
    small by up to about 0.2. The prior was also wrong when all subjects of an
    arm had the event, and it was inaccurate when a large arm was combined with
    a small arm with few events (in an example with 300 of 3000, 2 of 40 and
    1 of 20 subjects, the error of the posterior probability was about 0.04).
    Results with the numbers of events (`events` and `n`) were right.
  * `map_beta()` with `events` and `n` stopped with an error when all subjects
    of the arms had the event.
  * `multibin_post()` was inaccurate without a sufficiently large error
    estimate when the first shape parameter of `prior_c` was close to 0 and
    a study had no event (with Beta(0.05, 5) and no event in 200 subjects, the
    posterior probability was 0.49 instead of 0.45). It was also inaccurate, by
    up to about 0.01, when all or most subjects of a study had the event.
  * The error estimate of `map_beta()` (the attribute `error`) includes the
    posterior mass outside the range of the integration, which is not
    negligible for shape parameters in `a_prior` far below 1/3.
* `vignette("bdribs1")`, `vignette("expbern")` and the help pages of
  `bdribs_post()` and `expbern_post()` show how `lambda_hp` and `pt_hp` follow
  from a proportion, a rate or a number of events in historical data.
* `inst/reproduce` also reproduces the SPRT boundary of Yao et al. (2013) and
  the exact critical values, powers and type I errors of the MaxSPRT of
  Kulldorff and Silva (2017), and judges the critical numbers of the SPRT of
  Ye et al. (2020), which were not judged before.
  `inst/validation` compares the new functions with a second implementation in
  Python and with the R package Sequential.
* Changes of the interface:
  * `bdribs_grid()` has the order of arguments of `bdribs_post()` (`k` before
    `lambda_hp`). Calls that give `lambda_hp` or `k` by position have to be
    changed; calls with names are not affected.
  * `summary()` of a `blindssd_post` object has the new columns `quantity`,
    `crit` and `cutoff`, which show the tested quantity and the rule.
  * `sim_oc()` and `compare_oc()` stop when `design`, `priors` or an element of
    `priors` contains a name that is not used, instead of ignoring it, and
    when a model is given twice. They check the names, `rr0`, `cutoff`,
    `t_star`, `seed` and `keep` before the first simulation, `compare_oc()`
    for all scenarios.
  * `compare_oc()` with `n_cores > 1` stops when the workers load another
    version of blindssd than the session.
  * `count_oc()` stops when an argument has length 0, and `signal_count()` when
    the length of `y_max` is neither 1 nor that of `n`.
  * The functions name the missing argument and its meaning when a required
    prior is not given, and check the values of `control`. `sim_blinded()`
    needs increasing values of `analysis_time` and stops when all subjects
    would be in one group. A mixture prior whose weights do not sum to 1 gives a
    warning.
* `print()` of a `blindssd_post` object shows the estimate of the integration
  error, with a note when the posterior probability is so close to the
  threshold that the error could change the signal.
* `count_chart()` returned a quantile that was too large by one when the
  distribution function equals the probability exactly (for example the median
  for one subject); the quantiles of the sample size in `bppt_oc()` have the
  same correction.
* `compare_oc()` with `n_cores > 1` works when blindssd is installed in a
  library that has been added to the library paths of the session. A library
  that is given only in `library(blindssd, lib.loc = )` is not found by the
  workers.
* The help page of `llbern_post()` and `vignette("llbern")` state that `pt_hp`
  is in patient-years and show how other units change the result.
* The help page of `maxsprt_boundary()` and `vignette("sprt")` explain that a
  critical value that is used at other analyses than planned does not keep the
  type I error, and how to check it.
* The README and `vignette("blindssd")` define the exposure time, the time at
  risk and the follow-up time, state what blinded data cannot show, and give
  guidance on the choice of the model.
* The results of `inst/reproduce` and `inst/validation` have the new
  categories NOT JUDGED (a published value that cannot be judged, because the
  article does not report the settings) and NO REFERENCE (no published value)
  instead of INFO. The README lists the published values that are not
  reproduced.
* `inst/reproduce` reproduces the simulation of Brock et al. (2023): the
  historical subjects now have the follow-up times of the test data of the
  authors' package bssd (0.5, 1 and 1.5 years) instead of one year. The
  remaining differences in 15 settings with few historical events have the
  direction and the size of the effect of two approximations: MCMC draws of the
  prior with the default settings of the sampler, and a mixture with the
  default constraint of RBesT. The article reports neither the follow-up times
  nor these settings; they are inferred from the agreement of the results.
* `inst/validation/validate_bssd_package.R` compares `map_beta()` and
  `mapbern_post()` with the package bssd of the authors of Brock et al. (2023).
* The title of the package is now "Safety Signal Detection for Blinded
  Clinical Trial Data". Md Nazir Uddin is added as a contributor.
* The help page of `multibin_post()` and `vignette("binbeta")` state that the
  formula and the text of Lin et al. (2020) define the weight of the blinded
  studies differently and that two other readings reproduce the published
  results.
* The README gives the installation from CRAN and shows badges with the
  version on CRAN and the numbers of downloads.
* The pkgdown site has a cheat sheet, a single page with the models, the
  common arguments and examples of the functions, reached by "Cheat Sheet" in
  the navigation bar and from the README. `pkgdown/cheatsheet_figures.R` runs
  its code, draws its figures, and checks its version, functions and links.

# blindssd 0.2.0

* The package was renamed from bssd to blindssd before its first release on
  CRAN, at the request of CRAN, because another package with the old name
  was under review. The classes (`blindssd_post` and the others) and the
  overview vignette (`vignette("blindssd")`) were renamed with it.
* New functions for other published methods for blinded safety data, all
  computed by numerical integration and returning class `blindssd_post`:
  * `exptime_post()`: the exposure-time Poisson model of Schnell and
    Ball (2016) with subject-level event counts and follow-up times.
  * `binbeta_post()`: the binomial model of Ball and Schnell (2016) with the
    numbers of enrolled subjects and of subjects with the event.
  * `canary_post()`: the method of Gould and Wang (2017) for the total event
    count, with the ratio, the difference or the odds ratio as the metric
    and a binomial or Poisson likelihood.
  * `mapbern_post()` and `map_beta()`: the meta-analytic predictive prior
    from historical control arms and the mixture likelihood of Brock et al.
    (2023).
  * `multibin_post()`: the meta-analysis of several blinded studies of Goren
    et al. (2020) with a common rate ratio.
* `bdribs_grid()` and `pooled_ratio()`: the contour plots and the pooled
  randomization ratio of Waterhouse et al. (2022) for BDRIBS.
* `signal_count()` gives the smallest event count with a signal for a number
  of subjects (`canary_post()` or `binbeta_post()`), `count_oc()` the exact
  probability that the event count reaches it, and `elicit_prior()` the
  parameters of a Gamma, Beta or lognormal prior from two quantiles.
* Methods that monitor the pooled count of the blinded arms:
  * `bppt_post()`: the Bayesian posterior probability threshold (BPPT)
    method of Ball (2011) and Ye et al. (2020) for the pooled event
    proportion (Beta prior) or rate (Gamma prior), in closed form.
  * `bppt_boundary()`: the smallest pooled count with a BPPT signal for each
    number of subjects or exposure.
  * `bppt_oc()`: the exact probability of a signal at some analysis and the
    distribution of the sample size at the first signal when the pooled
    count is monitored with a boundary, which Ball (2011) estimated by
    simulation.
  * `count_chart()`: the control charts of Gould (2016), the quantiles of
    the prior predictive distribution of the total event count.
  * `rr_prior()` and `rr_cdf()`: the study drug priors of approaches 2 and 3
    of Gould (2016) and the distribution function of the ratio of the study
    drug and control parameters.
* `compare_oc()` compares the operating characteristics of several models
  under several scenarios of the true event distributions, with the models
  applied to the same simulated trials and the same random numbers in all
  scenarios: the probability of a signal at each analysis and at any
  analysis, and the analysis of the first signal, with `print()` and
  `plot()` methods.
* `plot()` method for the results of the posterior functions (class
  `blindssd_post`): the posterior density or distribution function of the
  tested quantity, with the critical value, the posterior probability above
  it and the credible interval. With `details = TRUE`, the results contain
  this distribution function on a grid (element `post_cdf`). The vignettes
  show the results of the `print()` and `plot()` methods.
* `bppt_boundary()` and `signal_count()` return objects of class
  `blindssd_boundary`, `bppt_oc()` of class `blindssd_oc` and `count_chart()` of
  class `blindssd_chart`, with `print()` and `plot()` methods (the boundary, the
  probability of a signal so far, and the control chart).
* `sim_oc()` with `seed` restores the random number state of the caller when
  it returns, so that it does not change the random numbers of later code.
* `sim_oc()` returns an object of class `blindssd_sim`, which also contains the
  settings of the simulation, with `print()` and `plot()` methods (the
  proportion of trials with a signal at each analysis, with error bars of
  plus and minus 1.96 Monte Carlo standard errors).
* The `plot()` methods use ggplot2 (a new dependency, which replaces
  graphics) and return ggplot objects, which can be changed with ggplot2
  functions. Their arguments set the title, the axis labels, the base font
  size, the position of the legend (at the bottom by default), the colors
  (by default from the Okabe-Ito palette), the line types, the line width,
  and the size and shape of the points. The axis label and the legend of
  the posterior plots write the tested quantity as a mathematical
  expression. The distribution function `post_cdf` is evaluated at points
  equally spaced on the original scale, also for ratios.
* `elicit_prior()` also finds Beta and Gamma priors with a given mean and a
  given probability of an interval (the control priors of Gould, 2016).
* `sim_oc()` and `compare_oc()` also run the models `"EXPTIME"` and
  `"MAPBERN"`, and the models of the pooled count `"BINBETA"`, `"CANARY"`
  and `"BPPT"` with the number of subjects with the event and the number of
  enrolled subjects at each analysis (each count is fitted once in a
  simulation). `inst/validation/validate_sim_oc_exact.R` compares their
  simulated probabilities of a signal with the exact probabilities of
  `count_oc()`.
* The two-dimensional integrals of `exptime_post()`, `binbeta_post()`,
  `mapbern_post()` and `canary_post()` (binomial likelihood) locate, for
  each node of the control parameter, the interval of the second coordinate
  that holds the conditional posterior mass, and `multibin_post()` locates
  the posterior of the log rate ratio on its standardized scale. The results
  stay accurate when the data conflict with an informative prior of the
  study drug parameter, and, in `canary_post()`, when the event
  probabilities are large (all subjects with the event, for example).
* `expbern_post()` integrates in the same way: for each Gauss-Legendre node
  of the log placebo rate, the interval of the second coordinate is located
  separately, and each row is interpolated in the prior distribution
  function of `p` or in its normal quantile, whichever gives the faster
  decay of the Chebyshev coefficients of its density. Before, one interval
  on the prior distribution function scale of `p` was used for all nodes,
  which lost accuracy when the data conflicted with an informative prior of
  `p` (cases X1 to X3 of `inst/validation/validate_methods_python.R`).
* `mapbern_post()` integrates over the normal quantile of an envelope of
  the prior of `pi_c` when the prior has components with a shape parameter
  below 1 (total weight above `control$eps`), as the MAP prior from few
  historical events has. Before, the integration over the logit of `pi_c`
  missed the posterior when the logit densities of such components were nearly
  flat over a wide range, and `prob` could be wrong with a small error
  estimate (cases MS1 to MS7 of `inst/validation/validate_methods_python.R`).
  `binbeta_post()` and `exptime_post()` integrate over the normal quantile
  of the prior of the control parameter when its shape parameter is below 1.
  The coordinate is shown in `integration$coordinate`; with other priors
  the results are unchanged.
* `canary_post()` with the binomial likelihood also integrates over the
  normal quantile of the prior of `p_c` when a shape parameter of the prior
  is below 1. Before, the integration over the logit of `p_c`, limited to
  [-40, 40], left out the part of the posterior in the far tail of such a
  prior when there were no or few events (cases CS1 to CS3 of
  `inst/validation/validate_methods_python.R`). With other priors the
  results are unchanged.
* The posterior mean of the ratio of `exptime_post()`, `binbeta_post()` and
  `mapbern_post()` is `Inf` when the shape parameter of the control prior
  (the smallest `shape1` of a mixture) is at most 1, because the posterior
  density of the control parameter near 0 is then proportional to that of
  the prior.
* The documentation of `llbern_post()` says that `control$n_outer` limits
  the accuracy when there are many events, and that the error estimate
  refers to `prob`.
* Faster computation with the same results up to rounding errors: the
  likelihoods of `expbern_post()` and `llbern_post()` are computed once for
  each group of subjects with the same event indicator and follow-up time
  (as in `exptime_post()` and `mapbern_post()`), and the C++ code of
  `llbern_post()` accumulates the product over the subjects in four parts.
  The coarse grid that locates the integration region of `expbern_post()`,
  `exptime_post()`, `binbeta_post()` and `mapbern_post()` computes the
  second coordinate once per column, the summaries of `llbern_post()`
  compute the cumulative incidence of the study drug once for each pair of
  its parameters, and the normal quantile coordinate of `mapbern_post()` and
  `binbeta_post()` needs fewer Newton steps. On Windows, where the
  exponential functions of the C library are slow, the C++ likelihoods use
  their own exp and expm1 (errors of about two units in the last place); on
  other systems they use those of the C library.
* `print()` shows the tested quantity of the new models and, for
  `exptime_post()`, `binbeta_post()` and `mapbern_post()`, the posterior of
  the study drug rate or proportion. Summaries that are not available, such
  as the posterior mean of `multibin_post()`, are not shown.
* The README, `vignette("blindssd")`, the reference index and the articles of
  the website list all models together.
* Vignettes `vignette("exptime")`, `vignette("binbeta")`,
  `vignette("canary")`, `vignette("mapbern")`,
  `vignette("bdribs-monitoring")`, `vignette("sequential")` and
  `vignette("mcmc")` (why MCMC is not needed); `vignette("blindssd")` lists the
  methods, and
  `vignette("llbern")` explains that the lower limit of the credible
  interval of the relative risk can be unstable.
* `inst/reproduce` reproduces results of Schnell and Ball (2016), Gould and
  Wang (2017), Brock et al. (2023), Goren et al. (2020), Waterhouse et al.
  (2022), Ball (2011), Ye et al. (2020) and Gould (2016), and
  `inst/validation` compares the new functions with independent Python
  computations and with MCMC in JAGS.
* The reproduction of Example 3 of Waterhouse et al. (2022) uses the Gamma
  prior of the background rate shown in Figure 9 of the article instead of
  the fixed rate of Example 1, and the prior probability in Table 2 of
  Schnell and Ball (2016) is explained as a Monte Carlo error. The items of
  Brock et al. (2023) that are not reproduced are described in
  `inst/reproduce/README.md`.

# blindssd 0.1.0

* First version.
* `bdribs_post()` computes the posterior distribution of the rate ratio under
  the BDRIBS model of Mukhopadhyay et al. (2018) as specified by Duncan
  (2026), with the total exposure time (BDRIBS(1)) or the total time at risk
  (BDRIBS(2)) as `exposure`. The background rate has a Gamma prior from
  historical placebo data (`lambda_hp`, `pt_hp`, `df`), or it is known when
  `pt_hp = Inf` (the screening analysis of Mukhopadhyay et al., 2018).
* `expbern_post()` and `llbern_post()` compute the posterior distributions
  under the exponential Bernoulli (EXP_BERN) and the log-logistic Bernoulli
  (LL_BERN) mixture models of Duncan (2026) from subject-level data (`y`,
  `t`). For LL_BERN, the relative risk is the ratio of the cumulative
  incidences at `t_star`, and the priors of the study drug parameters can be
  set with `mu_d_prior` and `sigma_d_prior`.
* All posterior quantities are computed by numerical integration instead of
  Markov chain Monte Carlo sampling. `expbern_post()` and `llbern_post()`
  repeat the computation on a finer grid and report an estimate of the
  integration error when `control$check` is `TRUE` (the default).
* `time_at_risk()` computes the total exposure time and the total time at
  risk from subject-level data. `ll_cdf()` and `ll_mu()` give the cumulative
  incidence and the location parameter of the log-logistic distribution.
* `sim_blinded()` simulates blinded trial data with exponential or
  log-logistic times to the event, and `sim_oc()` estimates the operating
  characteristics of the models by simulation.
* `print()` and `summary()` methods for the results (class `blindssd_post`).
* Vignettes: an overview (`vignette("blindssd")`) and one article for each model
  (`vignette("bdribs1")`, `vignette("bdribs2")`, `vignette("expbern")` and
  `vignette("llbern")`) with examples, the accuracy of the numerical
  integration and the comparison with MCMC.
* The folder `inst/reproduce` reproduces the numerical results of
  Mukhopadhyay et al. (2018) and Duncan (2026), and `inst/validation`
  compares the package with the bdribs package, with MCMC in JAGS and with
  independent Python implementations.
