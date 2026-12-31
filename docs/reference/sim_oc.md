# Operating characteristics of the signal detection models by simulation

Simulates blinded trials with
[`sim_blinded`](https://gosukehommaex.github.io/blindssd/reference/sim_blinded.md),
applies the selected models at each analysis, and summarizes the
probability of declaring a signal (power, or the false positive rate
when the study drug and placebo have the same distribution) and the
posterior mean of the difference in cumulative incidence.

## Usage

``` r
sim_oc(
  n_sim,
  design,
  models = c("BDRIBS1", "BDRIBS2", "EXP_BERN", "LL_BERN"),
  priors,
  rr0 = 1,
  cutoff = 0.95,
  t_star = NULL,
  control = list(),
  seed = NULL,
  keep = FALSE
)
```

## Arguments

- n_sim:

  Number of simulated trials.

- design:

  List of arguments of
  [`sim_blinded`](https://gosukehommaex.github.io/blindssd/reference/sim_blinded.md),
  with their full names.

- models:

  Character vector of models to apply.

- priors:

  List with the prior settings of the selected models. Each element is a
  list of arguments of the posterior function. The names must be exactly
  those given here; other names are an error.

  `bdribs`

  :   `lambda_hp`, `pt_hp` and optionally `df` and `p_prior` of
      [`bdribs_post`](https://gosukehommaex.github.io/blindssd/reference/bdribs_post.md),
      for `"BDRIBS1"` and `"BDRIBS2"`.

  `expbern`

  :   The same arguments of
      [`expbern_post`](https://gosukehommaex.github.io/blindssd/reference/expbern_post.md).
      When this element is not given, `bdribs` is used.

  `llbern`

  :   `mu_hp`, `sigma_hp`, `pt_hp` (in patient-years) and optionally
      `df_p`, `mu_d_prior` and `sigma_d_prior` of
      [`llbern_post`](https://gosukehommaex.github.io/blindssd/reference/llbern_post.md).

  `exptime`

  :   `prior_c`, `prior_d` and optionally `rate0` of
      [`exptime_post`](https://gosukehommaex.github.io/blindssd/reference/exptime_post.md).

  `mapbern`

  :   `prior_c` and optionally `prior_d` and `rate0` of
      [`mapbern_post`](https://gosukehommaex.github.io/blindssd/reference/mapbern_post.md).

  `binbeta`

  :   `prior_c`, `prior_d` and optionally `p0` of
      [`binbeta_post`](https://gosukehommaex.github.io/blindssd/reference/binbeta_post.md).

  `canary`

  :   `prior_c` and optionally `metric`, `metric_prior`, `likelihood`
      and `crit` of
      [`canary_post`](https://gosukehommaex.github.io/blindssd/reference/canary_post.md).
      `crit` is `rr0` by default, and 0 for the difference.

  `bppt`

  :   `prior` and `crit` of
      [`bppt_post`](https://gosukehommaex.github.io/blindssd/reference/bppt_post.md),
      and optionally `likelihood` (`"binomial"`, the default, or
      `"poisson"`).

  `sprt`

  :   `rate0`, `rate1` and optionally `alpha`, `beta` or `llr_crit` of
      [`sprt_boundary`](https://gosukehommaex.github.io/blindssd/reference/sprt_boundary.md),
      and `likelihood`.

  `maxsprt`

  :   `rate0`, `llr_crit` and optionally `min_events` of
      [`maxsprt_boundary`](https://gosukehommaex.github.io/blindssd/reference/maxsprt_boundary.md),
      and `likelihood`.

- rr0:

  Critical value of the relative risk (not used by `"BPPT"`, whose
  critical value is `priors$bppt$crit`, and by `"SPRT"` and
  `"MAXSPRT"`).

- cutoff:

  Posterior probability threshold for a signal (not used by `"SPRT"` and
  `"MAXSPRT"`).

- t_star:

  Time at which the relative risk of `"LL_BERN"` and the cumulative
  incidences are evaluated. Required for `"LL_BERN"`.

- control:

  List with elements `EXP_BERN`, `LL_BERN`, `EXPTIME`, `MAPBERN`,
  `BINBETA` and `CANARY`, the `control` arguments of
  [`expbern_post`](https://gosukehommaex.github.io/blindssd/reference/expbern_post.md),
  [`llbern_post`](https://gosukehommaex.github.io/blindssd/reference/llbern_post.md),
  [`exptime_post`](https://gosukehommaex.github.io/blindssd/reference/exptime_post.md),
  [`mapbern_post`](https://gosukehommaex.github.io/blindssd/reference/mapbern_post.md),
  [`binbeta_post`](https://gosukehommaex.github.io/blindssd/reference/binbeta_post.md)
  and
  [`canary_post`](https://gosukehommaex.github.io/blindssd/reference/canary_post.md).
  By default the convergence check is turned off, which returns the
  result of the coarser of the two grids. For `"LL_BERN"`, the error of
  a posterior probability can then be of the order of `1e-3`, which
  matters only for trials whose probability is that close to `cutoff`.

- seed:

  Optional seed passed to
  [`set.seed`](https://rdrr.io/r/base/Random.html). The random number
  state of the caller is restored when the function returns.

- keep:

  Logical; if `TRUE`, the results of each simulated trial are returned.

## Value

An object of class `blindssd_sim` (with `print` and `plot` methods), a
list with elements

- `summary`:

  Data frame with one row per analysis and model and the columns `look`,
  `analysis_time`, `model`, `n_ok` (number of trials with a successful
  fit), `n_failed` (number of trials in which the fit stopped with an
  error), `prob_signal` (proportion of the `n_ok` trials with a signal),
  `se` (its Monte Carlo standard error), `mean_prob` (mean posterior
  probability, `NA` for `"SPRT"` and `"MAXSPRT"`), `mean_ip_difference`
  (mean of the posterior means of the difference in cumulative incidence
  at `t_star`), `mean_observed_difference` (mean of the difference
  between the proportions of subjects with the event in the study drug
  and placebo groups at the analysis, computed from the true group
  assignment), `mean_n` and `mean_events`.

- `truth`:

  True cumulative incidences at `t_star` for placebo and study drug and
  their difference.

- `results`:

  Data frame of the results of each trial (only when `keep = TRUE`).

- `models`, `n_sim`, `rr0`, `cutoff`, `t_star`, `seed`:

  The settings.

## Details

The models are `"BDRIBS1"`
([`bdribs_post`](https://gosukehommaex.github.io/blindssd/reference/bdribs_post.md)
with the total exposure time), `"BDRIBS2"`
([`bdribs_post`](https://gosukehommaex.github.io/blindssd/reference/bdribs_post.md)
with the total time at risk), `"EXP_BERN"`
([`expbern_post`](https://gosukehommaex.github.io/blindssd/reference/expbern_post.md))
and `"LL_BERN"`
([`llbern_post`](https://gosukehommaex.github.io/blindssd/reference/llbern_post.md)),
`"EXPTIME"`
([`exptime_post`](https://gosukehommaex.github.io/blindssd/reference/exptime_post.md)
with the event indicators and the times at risk, which is the
exponential model for the time to the first event) and `"MAPBERN"`
([`mapbern_post`](https://gosukehommaex.github.io/blindssd/reference/mapbern_post.md)
with the event indicators and the follow-up times). The models of the
pooled count use the number of subjects with the event and the number of
enrolled subjects at the analysis: `"BINBETA"`
([`binbeta_post`](https://gosukehommaex.github.io/blindssd/reference/binbeta_post.md)),
`"CANARY"`
([`canary_post`](https://gosukehommaex.github.io/blindssd/reference/canary_post.md);
with `likelihood = "poisson"` in `priors$canary`, the total time at risk
replaces the number of subjects) and `"BPPT"`
([`bppt_post`](https://gosukehommaex.github.io/blindssd/reference/bppt_post.md);
the same for `likelihood = "poisson"` in `priors$bppt`). These models do
not use the follow-up time of each subject, so with staggered entry the
proportion of subjects with the event at an analysis is lower than the
cumulative incidence at the end of follow-up. Their fits depend only on
the count and the number of subjects, so each pair is fitted once in a
simulation (not for the Poisson likelihood). The posterior functions are
called with `details = FALSE`. A fit that fails is recorded as `NA` and
counted in `n_failed`, and a warning with the first error message is
given.

Two frequentist rules for the same pooled count are available for
comparison: `"SPRT"`
([`sprt_boundary`](https://gosukehommaex.github.io/blindssd/reference/sprt_boundary.md))
and `"MAXSPRT"`
([`maxsprt_boundary`](https://gosukehommaex.github.io/blindssd/reference/maxsprt_boundary.md)),
also with `likelihood = "poisson"`. They give a signal if the log
likelihood ratio of the count is at least its critical value; `cutoff`
and `rr0` are not used, and there is no posterior probability
(`mean_prob` is `NA`). The rule is applied to the number of subjects (or
the total time at risk) of each simulated trial at the analysis, which
varies between trials with staggered entry. The critical value of the
MaxSPRT depends on all planned analyses, so it has to be given: compute
it with
[`maxsprt_boundary`](https://gosukehommaex.github.io/blindssd/reference/maxsprt_boundary.md)
for the planned numbers of subjects and pass its attribute `llr_crit`.

## References

Duncan, B. (2026). Robust safety monitoring and signal detection using
alternatives to the standard Poisson distribution. *Journal of
Biopharmaceutical Statistics*, 36(2), 227–244.
[doi:10.1080/10543406.2024.2395532](https://doi.org/10.1080/10543406.2024.2395532)

## See also

[`print.blindssd_sim`](https://gosukehommaex.github.io/blindssd/reference/print.blindssd_sim.md),
[`plot.blindssd_sim`](https://gosukehommaex.github.io/blindssd/reference/plot.blindssd_sim.md),
[`sim_blinded`](https://gosukehommaex.github.io/blindssd/reference/sim_blinded.md),
[`compare_oc`](https://gosukehommaex.github.io/blindssd/reference/compare_oc.md),
and
[`count_oc`](https://gosukehommaex.github.io/blindssd/reference/count_oc.md)
and
[`bppt_oc`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md)
for the exact operating characteristics of rules on the pooled count

## Examples

``` r
design <- list(n = 100, k = 1, accrual = 0, follow_up = 52,
               dist = "exponential", par_p = -log(0.9) / 52,
               par_d = -log(0.75) / 52)
oc <- sim_oc(n_sim = 20, design = design, models = c("BDRIBS1", "BDRIBS2"),
             priors = list(bdribs = list(lambda_hp = -log(0.9) / 52,
                                         pt_hp = 2000)),
             t_star = 52, seed = 1)
oc
#> Operating characteristics from 20 simulated trials (signal: posterior probability > 0.95; rr0 = 1 for the models with a relative risk; seed 1)
#>  look analysis_time   model prob_signal     se mean_prob mean_ip_difference
#>     1            52 BDRIBS1         0.0 0.0000     0.690             0.0686
#>     1            52 BDRIBS2         0.1 0.0671     0.745             0.0978
#>  mean_n mean_events
#>     100        17.8
#>     100        17.8
#> True cumulative incidence at t_star = 52: placebo 0.1, study drug 0.25, difference 0.15
plot(oc)
#> `geom_line()`: Each group consists of only one observation.
#> ℹ Do you need to adjust the group aesthetic?

```
