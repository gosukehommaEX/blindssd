# Print the operating characteristics of the models by simulation

Prints, for each analysis and model of
[`sim_oc`](https://gosukehommaex.github.io/blindssd/reference/sim_oc.md),
the proportion of simulated trials with a signal and its Monte Carlo
standard error, the mean posterior probability (not shown if all models
are `"SPRT"` or `"MAXSPRT"`, which have none), the mean posterior mean
of the difference in cumulative incidence (when it is available), the
mean numbers of subjects and events, the number of failed fits (when a
fit failed), and the true cumulative incidences at `t_star`.

## Usage

``` r
# S3 method for class 'blindssd_sim'
print(x, digits = 3, ...)
```

## Arguments

- x:

  An object of class `blindssd_sim`.

- digits:

  Number of significant digits.

- ...:

  Not used.

## Value

`x`, invisibly.

## See also

[`sim_oc`](https://gosukehommaex.github.io/blindssd/reference/sim_oc.md),
[`plot.blindssd_sim`](https://gosukehommaex.github.io/blindssd/reference/plot.blindssd_sim.md)

## Examples

``` r
design <- list(n = 100, k = 1, accrual = 0, follow_up = 52,
               dist = "exponential", par_p = -log(0.9) / 52,
               par_d = -log(0.75) / 52)
oc <- sim_oc(n_sim = 20, design = design, models = c("BDRIBS1", "BDRIBS2"),
             priors = list(bdribs = list(lambda_hp = -log(0.9) / 52,
                                         pt_hp = 2000)),
             t_star = 52, seed = 1)
print(oc)
#> Operating characteristics from 20 simulated trials (signal: posterior probability > 0.95; rr0 = 1 for the models with a relative risk; seed 1)
#>  look analysis_time   model prob_signal     se mean_prob mean_ip_difference
#>     1            52 BDRIBS1         0.0 0.0000     0.690             0.0686
#>     1            52 BDRIBS2         0.1 0.0671     0.745             0.0978
#>  mean_n mean_events
#>     100        17.8
#>     100        17.8
#> True cumulative incidence at t_star = 52: placebo 0.1, study drug 0.25, difference 0.15
```
