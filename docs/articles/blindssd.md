# Safety signal detection for blinded data with blindssd

``` r

library(blindssd)
```

## Introduction

The safety of a study drug is often monitored while the treatment
assignment of an ongoing trial is still blinded. The blinded data show
the adverse events of special interest, but not the treatment groups of
the subjects. blindssd computes the posterior probability that the risk
of the event is higher on the study drug than on placebo (control) from
such data, with published Bayesian methods. Several of these methods
were computed by Markov chain Monte Carlo (MCMC) sampling. blindssd
computes all posterior distributions by numerical integration, so the
results do not depend on a random seed, and they are fast enough for
simulation studies of the operating characteristics
([`sim_oc()`](https://gosukehommaex.github.io/blindssd/reference/sim_oc.md)).
[`vignette("mcmc")`](https://gosukehommaex.github.io/blindssd/articles/mcmc.md)
explains why MCMC is not needed for these models. For comparison,
blindssd also contains two frequentist rules for the pooled event count,
the sequential probability ratio test (SPRT) and the maximized SPRT
(MaxSPRT).

## Models and functions

| Model | Function | Blinded data | Tested quantity | Article |
|----|----|----|----|----|
| BDRIBS(1) (Mukhopadhyay et al., 2018; Duncan, 2026) | [`bdribs_post()`](https://gosukehommaex.github.io/blindssd/reference/bdribs_post.md) | number of subjects with the event and total exposure time | rate ratio | [`vignette("bdribs1")`](https://gosukehommaex.github.io/blindssd/articles/bdribs1.md) |
| BDRIBS(2) (Mukhopadhyay et al., 2018; Duncan, 2026) | [`bdribs_post()`](https://gosukehommaex.github.io/blindssd/reference/bdribs_post.md) | number of subjects with the event and total time at risk | rate ratio | [`vignette("bdribs2")`](https://gosukehommaex.github.io/blindssd/articles/bdribs2.md) |
| BINBETA (Ball and Schnell, 2016) | [`binbeta_post()`](https://gosukehommaex.github.io/blindssd/reference/binbeta_post.md) | numbers of subjects and of subjects with the event | study drug proportion or ratio | [`vignette("binbeta")`](https://gosukehommaex.github.io/blindssd/articles/binbeta.md) |
| MULTIBIN (Goren et al., 2020; Lin et al., 2020) | [`multibin_post()`](https://gosukehommaex.github.io/blindssd/reference/multibin_post.md) | the same, for each of several studies; completed studies also with unblinded data | common rate ratio | [`vignette("binbeta")`](https://gosukehommaex.github.io/blindssd/articles/binbeta.md) |
| CANARY (Gould and Wang, 2017) | [`canary_post()`](https://gosukehommaex.github.io/blindssd/reference/canary_post.md) | total event count, with external control data | ratio, difference or odds ratio | [`vignette("canary")`](https://gosukehommaex.github.io/blindssd/articles/canary.md) |
| EXP_BERN (Duncan, 2026) | [`expbern_post()`](https://gosukehommaex.github.io/blindssd/reference/expbern_post.md) | event indicator and follow-up time of each subject | rate ratio | [`vignette("expbern")`](https://gosukehommaex.github.io/blindssd/articles/expbern.md) |
| LL_BERN (Duncan, 2026) | [`llbern_post()`](https://gosukehommaex.github.io/blindssd/reference/llbern_post.md) | event indicator and follow-up time of each subject | ratio of the cumulative incidences at `t_star` | [`vignette("llbern")`](https://gosukehommaex.github.io/blindssd/articles/llbern.md) |
| EXPTIME (Schnell and Ball, 2016) | [`exptime_post()`](https://gosukehommaex.github.io/blindssd/reference/exptime_post.md) | number of events and follow-up time of each subject | study drug rate or rate ratio | [`vignette("exptime")`](https://gosukehommaex.github.io/blindssd/articles/exptime.md) |
| MAPBERN (Brock et al., 2023) | [`mapbern_post()`](https://gosukehommaex.github.io/blindssd/reference/mapbern_post.md), [`map_beta()`](https://gosukehommaex.github.io/blindssd/reference/map_beta.md) | event indicator and follow-up time of each subject, historical control arms | ratio of the event probabilities | [`vignette("mapbern")`](https://gosukehommaex.github.io/blindssd/articles/mapbern.md) |
| BDRIBS monitoring (Waterhouse et al., 2022) | [`bdribs_grid()`](https://gosukehommaex.github.io/blindssd/reference/bdribs_grid.md), [`pooled_ratio()`](https://gosukehommaex.github.io/blindssd/reference/pooled_ratio.md) | as BDRIBS, for grids of data and pooled trials | rate ratio | [`vignette("bdribs-monitoring")`](https://gosukehommaex.github.io/blindssd/articles/bdribs-monitoring.md) |
| BPPT (Ball, 2011; Ye et al., 2020) | [`bppt_post()`](https://gosukehommaex.github.io/blindssd/reference/bppt_post.md), [`bppt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/bppt_boundary.md), [`bppt_oc()`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md) | pooled number of subjects with the event, or of events and exposure | pooled proportion or rate | [`vignette("sequential")`](https://gosukehommaex.github.io/blindssd/articles/sequential.md) |
| SPRT and MaxSPRT (Yao et al., 2013; Kulldorff et al., 2011; Ye et al., 2020) | [`sprt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/sprt_boundary.md), [`maxsprt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/maxsprt_boundary.md) | as BPPT; frequentist rules for comparison | pooled proportion or rate | [`vignette("sprt")`](https://gosukehommaex.github.io/blindssd/articles/sprt.md) |
| Control charts (Gould, 2016) | [`count_chart()`](https://gosukehommaex.github.io/blindssd/reference/count_chart.md), [`rr_prior()`](https://gosukehommaex.github.io/blindssd/reference/rr_prior.md), [`rr_cdf()`](https://gosukehommaex.github.io/blindssd/reference/rr_cdf.md) | total event count | total event count | [`vignette("sequential")`](https://gosukehommaex.github.io/blindssd/articles/sequential.md) |

Each article describes the model and its numerical integration, with
examples and comparisons with MCMC or with the published results.

The follow-up time of a subject runs from the entry to the analysis, or
to the end of the planned follow-up or the dropout if this is earlier,
whether or not the event occurred. The total exposure time is the sum of
the follow-up times. In the total time at risk, the time of a subject
with the event ends at the event.
[`time_at_risk()`](https://gosukehommaex.github.io/blindssd/reference/time_at_risk.md)
computes both totals from subject-level data.

The study drug and placebo are randomized in the ratio \\k:1\\. The
models differ in what they assume about the treatment assignment. In
EXP_BERN, LL_BERN, BINBETA, MULTIBIN, EXPTIME and MAPBERN, each subject
is on study drug with probability \\k / (k + 1)\\ (simple
randomization); in BDRIBS the exposure is divided between the arms in
the ratio \\k:1\\, and in CANARY the arm sizes are fixed at their
expected values (Gould and Wang, 2017). For blinded data, the prior of
the placebo parameters must be informative in all models (for example,
from historical placebo data), because the blinded data alone do not
separate the two arms. Only the unblinded studies that
[`multibin_post()`](https://gosukehommaex.github.io/blindssd/reference/multibin_post.md)
accepts do not need an informative prior.

A signal is declared when the posterior probability that the tested
quantity exceeds its critical value is larger than a threshold, for
example \\P(RR \> rr_0 \mid \mathrm{data}) \> \mathrm{cutoff}\\ for a
relative risk \\RR\\. The defaults are \\rr_0 = 1\\ and
\\\mathrm{cutoff} = 0.95\\. BINBETA, EXPTIME and MAPBERN can instead
test the study drug proportion or rate against a critical value.

[`signal_count()`](https://gosukehommaex.github.io/blindssd/reference/signal_count.md)
gives the smallest event count with a signal for a number of subjects
(the boundaries of Ball and Schnell, 2016, and the control charts of
Gould and Wang, 2017),
[`count_oc()`](https://gosukehommaex.github.io/blindssd/reference/count_oc.md)
the exact probability that the count reaches it, and
[`elicit_prior()`](https://gosukehommaex.github.io/blindssd/reference/elicit_prior.md)
the parameters of a prior from two quantiles.

BPPT and the control charts do not separate the arms: they compare the
pooled proportion or rate, or the total event count, with what
historical control data lead one to expect
([`vignette("sequential")`](https://gosukehommaex.github.io/blindssd/articles/sequential.md)).
[`bppt_oc()`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md)
gives the exact operating characteristics when the pooled count is
monitored continuously with a boundary, from
[`bppt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/bppt_boundary.md),
[`signal_count()`](https://gosukehommaex.github.io/blindssd/reference/signal_count.md)
or
[`count_chart()`](https://gosukehommaex.github.io/blindssd/reference/count_chart.md).
The SPRT and the MaxSPRT are frequentist rules for the same pooled
count. They compare it with a background value that is taken as known,
without a prior, and they are included for comparison with the Bayesian
methods:
[`vignette("sprt")`](https://gosukehommaex.github.io/blindssd/articles/sprt.md)
compares their boundaries and operating characteristics with those of
BPPT.

## Which model?

The available data restrict the choice: the table above shows what each
model needs. If only the pooled count and the total exposure are known,
BDRIBS and the Poisson versions of CANARY, BPPT, the SPRT, the MaxSPRT
and the control charts can be used. With the number of subjects instead
of the exposure, the choice is BINBETA or the binomial versions of the
same methods. EXP_BERN, LL_BERN, EXPTIME and MAPBERN need the data of
each subject.

For the four models that Duncan (2026) compares, the conclusions of the
article (Section 5) are:

- When the event is very rare and the hazard is constant, all models
  give comparable results, and BDRIBS is preferred because it is simple
  and fast.
- When the event is somewhat more frequent and the hazard is constant,
  BDRIBS(2) must be used instead of BDRIBS(1), because the time after
  the event is then not negligible.
- When the event is still more frequent, or when a constant hazard is
  questionable, EXP_BERN and LL_BERN have advantages, and LL_BERN is the
  model of choice for a hazard that changes over time.

These conclusions come from simulations under the settings of the
article. The results of all models depend on the prior of the control
parameters, so
[`compare_oc()`](https://gosukehommaex.github.io/blindssd/reference/compare_oc.md)
should be used to compare the candidates in the planned trial, including
scenarios in which the background rate differs from the prior.

## Example with aggregate data

Hypothetical example 2 of Mukhopadhyay et al. (2018, Section 4.4) has a
2:1 randomization, a background event rate of 0.011 per patient-year on
placebo, and 540 patient-years of blinded exposure. The BDRIBS model
sets the prior of the rate ratio \\r\\ through the probability \\p = r k
/ (r k + 1)\\ that a subject with the event is on the study drug, with
\\p \sim \mathrm{Beta}(a, b)\\ (`p_prior`;
[`vignette("bdribs1")`](https://gosukehommaex.github.io/blindssd/articles/bdribs1.md)).
The screening analysis of the article treats the background rate as
known, which corresponds to `pt_hp = Inf`. With the uniform prior for
\\p\\, the posterior probabilities for 8 and 9 events are

``` r

ex2 <- expand.grid(rr0 = c(1, 1.3), y = c(8, 9))
ex2$blindssd <- mapply(function(y, rr0) {
  bdribs_post(y = y, exposure = 540, k = 2, lambda_hp = 0.011, pt_hp = Inf,
              p_prior = c(1, 1), rr0 = rr0, details = FALSE)$prob
}, ex2$y, ex2$rr0)
ex2$published <- c(0.622, 0.434, 0.756, 0.584)
knitr::kable(ex2[, c("y", "rr0", "blindssd", "published")], digits = 3,
             col.names = c("Events", "rr0", "blindssd", "Mukhopadhyay et al."))
```

| Events | rr0 | blindssd | Mukhopadhyay et al. |
|-------:|----:|---------:|--------------------:|
|      8 | 1.0 |    0.619 |               0.622 |
|      8 | 1.3 |    0.433 |               0.434 |
|      9 | 1.0 |    0.753 |               0.756 |
|      9 | 1.3 |    0.580 |               0.584 |

The published values were computed by MCMC with the bdribs package, and
they differ from the values of blindssd by at most 0.004. The print
method summarizes the posterior with 9 events:

``` r

fit9 <- bdribs_post(y = 9, exposure = 540, k = 2, lambda_hp = 0.011,
                    pt_hp = Inf, p_prior = c(1, 1))
fit9
#> Model: BDRIBS 
#> Relative risk: rate ratio r of study drug to placebo
#> P(r > 1 | data) = 0.753
#> Signal (posterior probability > 0.95): no
#> Posterior of r: mean 1.522, median 1.438, 95% interval (0.379, 3.143)
fit90 <- bdribs_post(y = 9, exposure = 540, k = 2, lambda_hp = 0.011,
                     pt_hp = Inf, p_prior = c(1, 1), level = 0.90)
```

The posterior mean of \\r\\ is 1.52, and the article reports 1.53. The
article gives (0.52, 2.83) as the 95% interval of \\r\\. This agrees
with the equal-tailed 90% interval, (0.51, 2.82), which `level = 0.90`
gives, and the equal-tailed 95% interval is (0.38, 3.14). The plot
method draws the posterior density of \\r\\ with the critical value, the
posterior probability above it (shaded) and the 95% interval
(`type = "cdf"` draws the distribution function):

``` r

plot(fit9)
```

![Posterior density of the rate
ratio](blindssd_files/figure-html/aggregate-plot-1.png)

The plot methods of the package return ggplot objects, to which ggplot2
functions can be added. Their arguments set the title, the axis labels,
the font size (`base_size`), the position of the legend
(`legend_position`, at the bottom by default), and the colors, line
types and line width, for example:

``` r

plot(fit9, type = "cdf", title = "Screening analysis",
     legend_position = "right")
```

![Posterior distribution function of the rate
ratio](blindssd_files/figure-html/aggregate-cdf-1.png)

## Example with subject-level data

The following data are simulated with
[`sim_blinded()`](https://gosukehommaex.github.io/blindssd/reference/sim_blinded.md)
under the placebo distribution and the largest study drug distribution
of scenario 6 in Table 1 of Duncan (2026). The 150 subjects are
randomized 1:1, they enter the trial uniformly over 26 weeks, and each
subject is followed for up to 104 weeks. The time to the event has a
log-logistic distribution with \\\sigma = 0.8\\, for which the hazard
first increases and then decreases. The cumulative incidence at week 104
is 3.5% on placebo and 18.1% on the study drug. The blinded analysis is
at week 117, the third interim analysis in the simulations of the folder
`reproduce` of the installed package.

``` r

set.seed(2026)
d <- sim_blinded(n = 150, k = 1, accrual = 26, follow_up = 104,
                 analysis_time = 117, dist = "loglogistic",
                 par_p = c(7.3, 0.8), par_d = c(5.85, 0.8))
head(d[, c("id", "entry", "follow_up", "event", "event_time")])
#>   id     entry follow_up event event_time
#> 1  1 14.446685  102.5533     0         NA
#> 2  2  3.150173  104.0000     0         NA
#> 3  3  3.683752  104.0000     0         NA
#> 4  4  3.806313  104.0000     0         NA
#> 5  5  9.020966  104.0000     0         NA
#> 6  6  1.833814  104.0000     0         NA
tar <- time_at_risk(d$follow_up, d$event, d$event_time)
tar
#>     exposure time_at_risk      n_event 
#>     15096.61     14605.76        14.00
```

The column `group` of `d` holds the true treatment group, which the
blinded analyses do not use.

The data are analyzed with the four models of Duncan (2026). Their
priors of the placebo parameters are based on historical placebo data
with the event rate \\\lambda\_{HP}\\ and the total patient time
\\PT\_{HP}\\, discounted by the factor \\DF\\. The priors follow the
simulations in the folder `reproduce`: a historical placebo group of 75
subjects, the size of the current placebo group, followed for 104 weeks
and discounted by \\DF = 2\\. For BDRIBS and EXP_BERN, \\\lambda\_{HP}\\
is the constant hazard per week that gives the placebo incidence at week
104, and \\PT\_{HP}\\ is in patient-weeks. For LL_BERN, the Gamma priors
of \\\mu_p\\ and \\\sigma_p\\ have the means `mu_hp` and `sigma_hp`, and
`pt_hp` divided by `df_p` sets their precision. For this model, `pt_hp`
is in patient-years (Duncan, 2026, Section 3.4), and another unit
changes the result
([`vignette("llbern")`](https://gosukehommaex.github.io/blindssd/articles/llbern.md)).
The relative risk of LL_BERN is the ratio of the cumulative incidences
at `t_star`, here 104 weeks.

``` r

lambda_hp <- -log(1 - ll_cdf(104, mu = 7.3, sigma = 0.8)) / 104
pt_weeks <- 75 * 104
fits <- list(
  BDRIBS1 = bdribs_post(y = tar[["n_event"]], exposure = tar[["exposure"]],
                        k = 1, lambda_hp = lambda_hp, pt_hp = pt_weeks,
                        df = 2, t_star = 104),
  BDRIBS2 = bdribs_post(y = tar[["n_event"]],
                        exposure = tar[["time_at_risk"]], k = 1,
                        lambda_hp = lambda_hp, pt_hp = pt_weeks, df = 2,
                        t_star = 104),
  EXP_BERN = expbern_post(y = d$event, t = d$follow_up, k = 1,
                          lambda_hp = lambda_hp, pt_hp = pt_weeks, df = 2,
                          t_star = 104),
  LL_BERN = llbern_post(y = d$event, t = d$follow_up, k = 1, mu_hp = 7.3,
                        sigma_hp = 0.8,
                        pt_hp = pt_weeks / 52,  # patient-years
                        df_p = 2, t_star = 104)
)
res <- do.call(rbind, lapply(fits, summary))
res$model <- names(fits)
knitr::kable(res[, c("model", "prob", "signal", "rr_median", "ip_placebo",
                     "ip_drug", "ip_difference")], digits = 3,
             row.names = FALSE)
```

| model    |  prob | signal | rr_median | ip_placebo | ip_drug | ip_difference |
|:---------|------:|:-------|----------:|-----------:|--------:|--------------:|
| BDRIBS1  | 0.791 | FALSE  |     2.879 |      0.053 |   0.118 |         0.065 |
| BDRIBS2  | 0.805 | FALSE  |     3.031 |      0.053 |   0.124 |         0.071 |
| EXP_BERN | 0.820 | FALSE  |     3.243 |      0.052 |   0.131 |         0.079 |
| LL_BERN  | 0.935 | FALSE  |     4.217 |      0.041 |   0.152 |         0.111 |

``` r

sig <- res$model[res$signal]
```

The column `prob` is \\P(RR \> 1 \mid \mathrm{data})\\. Models with a
signal at the threshold 0.95: none. The relative risk is the rate ratio
\\r\\ for the BDRIBS and EXP_BERN models and \\RR(104)\\ for LL_BERN.
The table shows its posterior median, because the posterior mean of
\\r\\ is infinite for EXP_BERN under the default Beta(0.5, 0.5) prior of
\\p\\ (see
[`?expbern_post`](https://gosukehommaex.github.io/blindssd/reference/expbern_post.md)).
The last three columns are the posterior means of the cumulative
incidences at week 104 and of their difference. The true values are
0.035, 0.181 and 0.146.

## Accuracy of the numerical integration

[`bdribs_post()`](https://gosukehommaex.github.io/blindssd/reference/bdribs_post.md)
integrates over one dimension with
[`stats::integrate()`](https://rdrr.io/r/stats/integrate.html). The
other functions use Gauss-Legendre and Chebyshev quadrature on a region
located by a coarse grid
([`llbern_post()`](https://gosukehommaex.github.io/blindssd/reference/llbern_post.md)
in four dimensions,
[`multibin_post()`](https://gosukehommaex.github.io/blindssd/reference/multibin_post.md)
and the Poisson likelihood of
[`canary_post()`](https://gosukehommaex.github.io/blindssd/reference/canary_post.md)
in one, and the others in two). With `control$check = TRUE`, the
default, they repeat the computation on a finer grid, return the finer
result, and report an estimate of the integration error of `prob`, for
example for the data above:

``` r

vapply(fits[c("EXP_BERN", "LL_BERN")], function(f) f$integration$error,
       numeric(1))
#>     EXP_BERN      LL_BERN 
#> 1.180896e-07 3.733315e-04
```

The number of nodes can be changed with `control`.
[`?llbern_post`](https://gosukehommaex.github.io/blindssd/reference/llbern_post.md)
explains why the error estimate of LL_BERN is twice the difference
between the two grids.
[`sim_oc()`](https://gosukehommaex.github.io/blindssd/reference/sim_oc.md)
turns the check off by default to save time.

## Operating characteristics

[`sim_oc()`](https://gosukehommaex.github.io/blindssd/reference/sim_oc.md)
simulates trials with
[`sim_blinded()`](https://gosukehommaex.github.io/blindssd/reference/sim_blinded.md),
applies the selected models at each analysis, and returns the proportion
of trials with a signal and the posterior mean of the difference in the
cumulative incidence. The example below uses the BDRIBS models with 200
simulated trials to keep the run time short; the column `se` is the
Monte Carlo standard error of `prob_signal`. The result also has the
columns `n_ok` and `n_failed`, the numbers of trials with a result and
with an error of the model; the proportions refer to the trials with a
result. The cumulative incidence at week 52 is 10% on placebo and 20% on
the study drug, 350 subjects enter over 26 weeks, and the analyses are
at weeks 26, 52 and 78.

``` r

rate_of <- function(ip, t) -log(1 - ip) / t
design <- list(n = 350, k = 1, accrual = 26, follow_up = 52,
               analysis_time = c(26, 52, 78), dist = "exponential",
               par_p = rate_of(0.10, 52), par_d = rate_of(0.20, 52))
oc <- sim_oc(n_sim = 200, design = design,
             models = c("BDRIBS1", "BDRIBS2"),
             priors = list(bdribs = list(lambda_hp = rate_of(0.10, 52),
                                         pt_hp = 175 * 52, df = 2)),
             t_star = 52, seed = 1, keep = TRUE)
knitr::kable(oc$summary[, c("analysis_time", "model", "prob_signal", "se",
                            "mean_ip_difference",
                            "mean_observed_difference")],
             digits = 3, row.names = FALSE)
```

| analysis_time | model | prob_signal | se | mean_ip_difference | mean_observed_difference |
|---:|:---|---:|---:|---:|---:|
| 26 | BDRIBS1 | 0.095 | 0.021 | 0.060 | 0.026 |
| 26 | BDRIBS2 | 0.115 | 0.023 | 0.067 | 0.026 |
| 52 | BDRIBS1 | 0.050 | 0.015 | 0.055 | 0.071 |
| 52 | BDRIBS2 | 0.130 | 0.024 | 0.073 | 0.071 |
| 78 | BDRIBS1 | 0.045 | 0.015 | 0.054 | 0.093 |
| 78 | BDRIBS2 | 0.120 | 0.023 | 0.076 | 0.093 |

The true difference in the cumulative incidence at week 52 is 0.1. The
column `mean_observed_difference` is the mean difference between the
proportions of subjects with the event in the two groups at the
analysis, computed from the true group assignment. The scripts in the
folder `reproduce` (`system.file("reproduce", package = "blindssd")`)
run the simulations of Duncan (2026) for all four models with 1000
trials per scenario.

The argument `priors` has one element for each model, with the arguments
of the function of the model:

| Model in `models` | Element of `priors` | Arguments (see the help page of) |
|----|----|----|
| `"BDRIBS1"`, `"BDRIBS2"` | `bdribs` | [`bdribs_post()`](https://gosukehommaex.github.io/blindssd/reference/bdribs_post.md) |
| `"EXP_BERN"` | `expbern` (`bdribs` when it is not given) | [`expbern_post()`](https://gosukehommaex.github.io/blindssd/reference/expbern_post.md) |
| `"LL_BERN"` | `llbern` | [`llbern_post()`](https://gosukehommaex.github.io/blindssd/reference/llbern_post.md) |
| `"EXPTIME"` | `exptime` | [`exptime_post()`](https://gosukehommaex.github.io/blindssd/reference/exptime_post.md) |
| `"MAPBERN"` | `mapbern` | [`mapbern_post()`](https://gosukehommaex.github.io/blindssd/reference/mapbern_post.md) |
| `"BINBETA"` | `binbeta` | [`binbeta_post()`](https://gosukehommaex.github.io/blindssd/reference/binbeta_post.md) |
| `"CANARY"` | `canary` | [`canary_post()`](https://gosukehommaex.github.io/blindssd/reference/canary_post.md) |
| `"BPPT"` | `bppt` | [`bppt_post()`](https://gosukehommaex.github.io/blindssd/reference/bppt_post.md) |
| `"SPRT"` | `sprt` | [`sprt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/sprt_boundary.md) |
| `"MAXSPRT"` | `maxsprt` | [`maxsprt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/maxsprt_boundary.md) |

[`?sim_oc`](https://gosukehommaex.github.io/blindssd/reference/sim_oc.md)
lists the arguments that each element needs.

The print method shows these summaries, and the plot method draws the
proportion of trials with a signal at each analysis with error bars of
plus and minus 1.96 standard errors:

``` r

oc
#> Operating characteristics from 200 simulated trials (signal: posterior probability > 0.95; rr0 = 1 for the models with a relative risk; seed 1)
#>  look analysis_time   model prob_signal     se mean_prob mean_ip_difference
#>     1            26 BDRIBS1       0.095 0.0207     0.678             0.0596
#>     1            26 BDRIBS2       0.115 0.0226     0.695             0.0670
#>     2            52 BDRIBS1       0.050 0.0154     0.744             0.0553
#>     2            52 BDRIBS2       0.130 0.0238     0.792             0.0726
#>     3            78 BDRIBS1       0.045 0.0147     0.755             0.0539
#>     3            78 BDRIBS2       0.120 0.0230     0.818             0.0760
#>  mean_n mean_events
#>     350        14.2
#>     350        14.2
#>     350        40.1
#>     350        40.1
#>     350        52.7
#>     350        52.7
#> True cumulative incidence at t_star = 52: placebo 0.1, study drug 0.2, difference 0.1
```

``` r

plot(oc)
```

![Proportion of trials with a signal at each
analysis](blindssd_files/figure-html/oc-plot-1.png)

Because of `keep = TRUE`, the result also contains the posterior
probability of every trial and analysis (`oc$results`). The proportion
of trials with a signal follows from it for any threshold without
another simulation, for example at week 78:

``` r

last <- subset(oc$results, analysis_time == 78)
cutoffs <- c(0.8, 0.9, 0.95, 0.975)
prob_signal <- vapply(cutoffs, function(cutoff) {
  tapply(last$prob > cutoff, last$model, mean)
}, numeric(2))
colnames(prob_signal) <- cutoffs
prob_signal
#>           0.8   0.9  0.95 0.975
#> BDRIBS1 0.455 0.135 0.045 0.005
#> BDRIBS2 0.655 0.290 0.120 0.065
```

[`compare_oc()`](https://gosukehommaex.github.io/blindssd/reference/compare_oc.md)
calls
[`sim_oc()`](https://gosukehommaex.github.io/blindssd/reference/sim_oc.md)
with the same seed for several scenarios, for example without and with
an increased risk, so that the models are compared on the same simulated
trials. With the design above:

``` r

scenarios <- list(null = list(par_d = rate_of(0.10, 52)),
                  doubled = list(par_d = rate_of(0.20, 52)))
cmp <- compare_oc(n_sim = 200, design, scenarios,
                  models = c("BDRIBS1", "BDRIBS2"),
                  priors = list(bdribs = list(lambda_hp = rate_of(0.10, 52),
                                              pt_hp = 175 * 52, df = 2)),
                  t_star = 52, seed = 1)
cmp
#> Proportion of 200 simulated trials per scenario with a signal (posterior probability > 0.95; rr0 = 1 for the models with a relative risk; seed 1)
#>  scenario   model look1 look2 look3   any
#>      null BDRIBS1 0.005  0.00 0.000 0.005
#>      null BDRIBS2 0.005  0.00 0.000 0.005
#>   doubled BDRIBS1 0.095  0.05 0.045 0.135
#>   doubled BDRIBS2 0.115  0.13 0.120 0.235
```

The scenario `doubled` is the design of the simulation above, with the
same seed and therefore the same trials. The plot method draws the
proportion of trials with a signal at any analysis in each scenario:

``` r

plot(cmp)
```

![Proportion of trials with a signal at any
analysis](blindssd_files/figure-html/compare-plot-1.png)

The models of the pooled count (BINBETA, CANARY and BPPT) can be
included in
[`sim_oc()`](https://gosukehommaex.github.io/blindssd/reference/sim_oc.md)
and
[`compare_oc()`](https://gosukehommaex.github.io/blindssd/reference/compare_oc.md)
as well;
[`vignette("sequential")`](https://gosukehommaex.github.io/blindssd/articles/sequential.md)
compares them with their exact operating characteristics. The SPRT and
the MaxSPRT are also available, as shown in
[`vignette("sprt")`](https://gosukehommaex.github.io/blindssd/articles/sprt.md).

## Reproduction and validation

The installed package contains the scripts and the results of the
reproduction of published results (folder `reproduce`) and of the
comparison with other computations: MCMC, the packages of other authors,
finer grids and a second implementation in Python by the author of
blindssd (folder `validation`). Each item is judged as PASS (agreement
within the tolerance), EXPLAINED (a difference whose reason is
registered), FAIL (a difference without an identified reason), NOT
JUDGED (a published value that is shown for comparison only, because the
article does not report the settings or the data that are needed to
judge it) or NO REFERENCE (no published value). The numbers of items are

| file | PASS | EXPLAINED | FAIL | NOT JUDGED | NO REFERENCE |
|:---|---:|---:|---:|---:|---:|
| reproduce_Ball2011.csv | 240 | 0 | 0 | 0 | 0 |
| reproduce_Brock2023.csv | 81 | 15 | 0 | 0 | 0 |
| reproduce_Brock2023_mixture.csv | 16 | 0 | 0 | 0 | 0 |
| reproduce_Duncan2026.csv | 15 | 6 | 0 | 0 | 7 |
| reproduce_Duncan2026_prior.csv | 23 | 0 | 0 | 6 | 0 |
| reproduce_Duncan2026_simulation.csv | 14 | 2 | 1 | 114 | 0 |
| reproduce_Goren2020.csv | 12 | 0 | 0 | 0 | 0 |
| reproduce_Goren2020_table2.csv | 120 | 0 | 0 | 0 | 0 |
| reproduce_Gould2016.csv | 20 | 12 | 0 | 6 | 0 |
| reproduce_Gould2017.csv | 71 | 17 | 0 | 0 | 0 |
| reproduce_Kulldorff2017.csv | 256 | 0 | 0 | 0 | 0 |
| reproduce_Lin2020.csv | 66 | 13 | 0 | 3 | 0 |
| reproduce_Mukhopadhyay2018.csv | 82 | 4 | 0 | 0 | 1 |
| reproduce_Schnell2016.csv | 27 | 4 | 0 | 12 | 6 |
| reproduce_Schnell2016_table1.csv | 2 | 4 | 0 | 0 | 0 |
| reproduce_Waterhouse2022.csv | 13 | 0 | 0 | 3 | 0 |
| reproduce_Yao2013.csv | 10 | 0 | 0 | 0 | 0 |
| reproduce_Ye2020.csv | 42 | 11 | 0 | 9 | 2 |
| validate_bdribs_package.csv | 35 | 0 | 0 | 0 | 0 |
| validate_bssd_package.csv | 27 | 0 | 0 | 0 | 0 |
| validate_convergence.csv | 19 | 0 | 0 | 0 | 0 |
| validate_gould2017_author_grid.csv | 28 | 0 | 0 | 0 | 0 |
| validate_jags.csv | 24 | 0 | 0 | 0 | 3 |
| validate_jags_methods.csv | 22 | 0 | 0 | 0 | 1 |
| validate_maxsprt_package.csv | 26 | 0 | 0 | 0 | 0 |
| validate_methods_python.csv | 328 | 0 | 0 | 0 | 0 |
| validate_sequential_python.csv | 1321 | 0 | 0 | 0 | 0 |
| validate_sim_oc.csv | 29 | 0 | 0 | 0 | 0 |
| validate_sim_oc_exact.csv | 33 | 0 | 0 | 0 | 0 |

The reproduction covers Table 1, the hypothetical examples and the
operating characteristics of Mukhopadhyay et al. (2018), Table 1, Figure
1 and the simulations of Figures 2 to 10 of Duncan (2026), and the
published results of Schnell and Ball (2016), Gould and Wang (2017),
Brock et al. (2023), Goren et al. (2020), Lin et al. (2020), Waterhouse
et al. (2022), Ball (2011), Ye et al. (2020), Gould (2016), Yao et
al. (2013) and Kulldorff and Silva (2017).

The following published values are not reproduced:

- 1 of the 18 statements of Duncan (2026) about the simulations (FAIL)
  and many of the simulated proportions of trials with a signal, for
  which the article does not report all settings (NOT JUDGED; median
  difference 0.09, largest difference 0.76), and
- the critical values of the MaxSPRT of Ye et al. (2020), whose settings
  the article does not report (NOT JUDGED).

The validation compares
[`bdribs_post()`](https://gosukehommaex.github.io/blindssd/reference/bdribs_post.md)
with the bdribs package; the other posterior functions with MCMC in JAGS
(for
[`canary_post()`](https://gosukehommaex.github.io/blindssd/reference/canary_post.md),
with the Poisson likelihood);
[`map_beta()`](https://gosukehommaex.github.io/blindssd/reference/map_beta.md)
and
[`mapbern_post()`](https://gosukehommaex.github.io/blindssd/reference/mapbern_post.md)
with the bssd package of the authors of Brock et al. (2023); the default
integration grids with finer grids;
[`sim_oc()`](https://gosukehommaex.github.io/blindssd/reference/sim_oc.md),
for the models of the pooled count, with exact probabilities; and
[`maxsprt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/maxsprt_boundary.md)
with the R package Sequential. The functions are also compared with a
second implementation in Python, which was written by the author of
blindssd with other numerical methods. The files `README.md` and
`results/SUMMARY.md` in each folder describe the scripts, the
tolerances, the reasons for the EXPLAINED items and the differences of
the NOT JUDGED items.

## References

Ball, G. (2011). Continuous safety monitoring for randomized controlled
clinical trials with blinded treatment information. Part 4: One method.
*Contemporary Clinical Trials*, 32(Suppl. 1), S11-S17.
<https://doi.org/10.1016/j.cct.2011.05.008>

Ball, G. and Schnell, P. M. (2016). Blinded safety signal monitoring for
the FDA IND reporting final rule. In J. Lin et al. (eds.), *Statistical
Applications from Clinical Trials and Personalized Medicine to Finance
and Business Analytics*, ICSA Book Series in Statistics, 201-209.
Springer, Cham. <https://doi.org/10.1007/978-3-319-42568-9_17>

Brock, K., Chen, C., Ho, S., Fuller, G., Woolfolk, J., McShea, C. and
Penard, N. (2023). A Bayesian method for safety signal detection in
ongoing blinded randomised controlled trials. *Pharmaceutical
Statistics*, 22(2), 378-395. <https://doi.org/10.1002/pst.2278>

Duncan, B. (2026). Robust safety monitoring and signal detection using
alternatives to the standard Poisson distribution. *Journal of
Biopharmaceutical Statistics*, 36(2), 227-244.
<https://doi.org/10.1080/10543406.2024.2395532>

Goren, E., Lin, L.-A., Blaustein, R. O. and Ball, G. (2020). Bayesian
meta-analysis of safety outcomes using blinded clinical trial data.
*Therapeutic Innovation & Regulatory Science*, 54, 1557-1565.
<https://doi.org/10.1007/s43441-020-00183-7>

Gould, A. L. (2016). Control charts for monitoring accumulating adverse
event count frequencies from single and multiple blinded trials.
*Statistics in Medicine*, 35(30), 5561-5578.
<https://doi.org/10.1002/sim.7073>

Gould, A. L. and Wang, W. B. (2017). Monitoring potential adverse event
rate differences using data from blinded trials: the canary in the coal
mine. *Statistics in Medicine*, 36(1), 92-104.
<https://doi.org/10.1002/sim.7129>

Kulldorff, M., Davis, R. L., Kolczak, M., Lewis, E., Lieu, T. and Platt,
R. (2011). A maximized sequential probability ratio test for drug and
vaccine safety surveillance. *Sequential Analysis*, 30(1), 58-78.
<https://doi.org/10.1080/07474946.2011.539924>

Kulldorff, M. and Silva, I. R. (2017). Continuous post-market sequential
safety surveillance with minimum events to signal. *REVSTAT Statistical
Journal*, 15(3), 373-394.

Lin, L.-A., Yuan, S. S., Li, L. and Ball, G. (2020). Meta-analysis of
blinded and unblinded studies for ongoing aggregate safety monitoring
and evaluation. *Contemporary Clinical Trials*, 95, 106068.
<https://doi.org/10.1016/j.cct.2020.106068>

Mukhopadhyay, S., Waterhouse, B., and Hartford, A. (2018). Bayesian
detection of potential risk using inference on blinded safety data.
*Pharmaceutical Statistics*, 17(6), 823-834.
<https://doi.org/10.1002/pst.1898>

Schnell, P. M. and Ball, G. (2016). A Bayesian exposure-time method for
clinical trial safety monitoring with blinded data. *Therapeutic
Innovation & Regulatory Science*, 50(6), 833-838.
<https://doi.org/10.1177/2168479016656702>

Waterhouse, B., Hartford, A., Mukhopadhyay, S., Ferguson, R. and
Hendrickson, B. A. (2022). Using the Bayesian detection of potential
risk using inference on blinded safety data (BDRIBS) method to support
the decision to refer an event for unblinded evaluation. *Pharmaceutical
Statistics*, 21(2), 372-385. <https://doi.org/10.1002/pst.2175>

Yao, B., Zhu, L., Jiang, Q. and Xia, H. A. (2013). Safety monitoring in
clinical trials. *Pharmaceutics*, 5(1), 94-106.
<https://doi.org/10.3390/pharmaceutics5010094>

Ye, J., Wen, S., Schoenfelder, J. and Islam, S. (2020). Quantitative
safety monitoring in clinical trials: application of multiple
statistical methodologies for infrequent events. *Therapeutic Innovation
& Regulatory Science*, 54, 1175-1184.
<https://doi.org/10.1007/s43441-020-00142-2>
