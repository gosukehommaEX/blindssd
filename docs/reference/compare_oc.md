# Compare the operating characteristics of the models by simulation

Simulates blinded trials of one design under several scenarios of the
true event distributions and applies several models to the same
simulated trials
([`sim_oc`](https://gosukehommaex.github.io/blindssd/reference/sim_oc.md)),
to compare, when a trial is planned, how often each model declares a
signal: the false positive rate under a scenario without an effect and
the power under scenarios with an increased risk, at each analysis and
at any analysis, and the analysis of the first signal.

## Usage

``` r
compare_oc(
  n_sim,
  design,
  scenarios,
  models = c("BDRIBS1", "BDRIBS2", "EXP_BERN", "LL_BERN"),
  priors,
  rr0 = 1,
  cutoff = 0.95,
  t_star = NULL,
  control = list(),
  seed = NULL,
  n_cores = 1L
)
```

## Arguments

- n_sim:

  Number of simulated trials per scenario.

- design:

  List of arguments of
  [`sim_blinded`](https://gosukehommaex.github.io/blindssd/reference/sim_blinded.md)
  shared by the scenarios.

- scenarios:

  Named list of scenarios, each a list of arguments of
  [`sim_blinded`](https://gosukehommaex.github.io/blindssd/reference/sim_blinded.md)
  that replace those of `design`. Unnamed scenarios are called
  `scenario1`, `scenario2`, ...

- models, priors, rr0, cutoff, t_star, control:

  Arguments of
  [`sim_oc`](https://gosukehommaex.github.io/blindssd/reference/sim_oc.md).

- seed:

  Seed of the random numbers, the same for all scenarios; drawn at
  random if `NULL`.

- n_cores:

  Number of parallel workers.

## Value

An object of class `blindssd_compare`: a list with elements

- `summary`:

  the summaries of
  [`sim_oc`](https://gosukehommaex.github.io/blindssd/reference/sim_oc.md)
  of all scenarios, with the column `scenario` first (one row per
  scenario, analysis and model);

- `first`:

  one row per scenario, model and analysis with the proportion
  `prob_first` of trials whose first signal is at the analysis and the
  proportion `prob_cum` with a signal at or before it;

- `any`:

  one row per scenario and model with the proportion `prob_any` of
  trials with a signal at some analysis and its Monte Carlo standard
  error `se`;

- `truth`:

  the true cumulative incidences at `t_star` of each scenario (`NULL`
  without `t_star`);

- `scenarios`, `models`, `n_sim`, `seed`, `rr0`, `cutoff`:

  the settings.

## Details

For each scenario, the elements of `design` named in the scenario are
replaced (for example `par_d`, or `par_p` for a misspecified placebo
rate), and
[`sim_oc`](https://gosukehommaex.github.io/blindssd/reference/sim_oc.md)
is called with `keep = TRUE` and the same `seed`. All models are
therefore applied to the same simulated trials, and the scenarios use
the same random numbers, which makes the differences between models and
between scenarios more precise than with independent simulations. The
analysis of the first signal of a trial is the first analysis at which
its posterior probability exceeds `cutoff`, or at which the log
likelihood ratio reaches its critical value for the frequentist rules
`"SPRT"` and `"MAXSPRT"`; a failed fit counts as no signal. The models
of the pooled count (`"BINBETA"`, `"CANARY"` and `"BPPT"`) and these two
rules are compared with the models of subject-level data in the same
way; for a design with one analysis at which all subjects have been
followed up for the same time, their exact probabilities of a signal are
given by
[`count_oc`](https://gosukehommaex.github.io/blindssd/reference/count_oc.md)
and
[`bppt_oc`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md).

With `n_cores > 1`, the scenarios are simulated in parallel with
[`parLapply`](https://rdrr.io/r/parallel/clusterApply.html). The workers
load the installed package from the library paths of the session, and
the function stops if they do not find the version that is running in
the session (when working with the source, run
[`devtools::install()`](https://devtools.r-lib.org/reference/install.html)
first). The results do not depend on `n_cores`.

## See also

[`sim_oc`](https://gosukehommaex.github.io/blindssd/reference/sim_oc.md),
[`print.blindssd_compare`](https://gosukehommaex.github.io/blindssd/reference/print.blindssd_compare.md),
[`plot.blindssd_compare`](https://gosukehommaex.github.io/blindssd/reference/plot.blindssd_compare.md),
and
[`bppt_oc`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md)
and
[`count_oc`](https://gosukehommaex.github.io/blindssd/reference/count_oc.md)
for the exact operating characteristics of rules on the pooled count.

## Examples

``` r
design <- list(n = 100, k = 1, accrual = 0, follow_up = 52,
               analysis_time = c(26, 52), dist = "exponential",
               par_p = -log(0.9) / 52, par_d = -log(0.9) / 52)
scenarios <- list(null = list(par_d = -log(0.9) / 52),
                  doubled = list(par_d = -log(0.8) / 52))
cmp <- compare_oc(20, design, scenarios, models = c("BDRIBS1", "BDRIBS2"),
                  priors = list(bdribs = list(lambda_hp = -log(0.9) / 52,
                                              pt_hp = 2000)),
                  seed = 1)
cmp
#> Proportion of 20 simulated trials per scenario with a signal (posterior probability > 0.95; rr0 = 1 for the models with a relative risk; seed 1)
#>  scenario   model look1 look2 any
#>      null BDRIBS1     0     0   0
#>      null BDRIBS2     0     0   0
#>   doubled BDRIBS1     0     0   0
#>   doubled BDRIBS2     0     0   0
```
