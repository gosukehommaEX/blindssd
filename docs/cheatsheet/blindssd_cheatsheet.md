## Models at a glance

| Model | Blinded data | Functions | Prior of the control group | Tested quantity | In `sim_oc()` | Article |
|----|----|----|----|----|----|----|
| BDRIBS(1)Mukhopadhyay et al. (2018), Duncan (2026) | Number of subjects with the event, total exposure time | [`bdribs_post()`](https://gosukehommaex.github.io/blindssd/reference/bdribs_post.md) | Gamma, from `lambda_hp` and `pt_hp`; known rate with `pt_hp = Inf` | Rate ratio | `"BDRIBS1"` | [BDRIBS(1)](https://gosukehommaex.github.io/blindssd/articles/bdribs1.md) |
| BDRIBS(2)Mukhopadhyay et al. (2018), Duncan (2026) | Number of subjects with the event, total time at risk | [`bdribs_post()`](https://gosukehommaex.github.io/blindssd/reference/bdribs_post.md) | As BDRIBS(1) | Rate ratio | `"BDRIBS2"` | [BDRIBS(2)](https://gosukehommaex.github.io/blindssd/articles/bdribs2.md) |
| EXP_BERNDuncan (2026) | Event indicator and follow-up time of each subject | [`expbern_post()`](https://gosukehommaex.github.io/blindssd/reference/expbern_post.md) | Gamma, from `lambda_hp` and `pt_hp` | Rate ratio | `"EXP_BERN"` | [EXP_BERN](https://gosukehommaex.github.io/blindssd/articles/expbern.md) |
| LL_BERNDuncan (2026) | Event indicator and follow-up time of each subject | [`llbern_post()`](https://gosukehommaex.github.io/blindssd/reference/llbern_post.md) | Gamma, from `mu_hp`, `sigma_hp` and `pt_hp` | Ratio of the cumulative incidences at `t_star` | `"LL_BERN"` | [LL_BERN](https://gosukehommaex.github.io/blindssd/articles/llbern.md) |
| EXPTIMESchnell and Ball (2016) | Number of events and follow-up time of each subject | [`exptime_post()`](https://gosukehommaex.github.io/blindssd/reference/exptime_post.md) | Gamma, `prior_c` | Study drug rate or rate ratio | `"EXPTIME"` | [EXPTIME](https://gosukehommaex.github.io/blindssd/articles/exptime.md) |
| MAPBERNBrock et al. (2023) | Event indicator and follow-up time of each subject, historical control arms | [`mapbern_post()`](https://gosukehommaex.github.io/blindssd/reference/mapbern_post.md), [`map_beta()`](https://gosukehommaex.github.io/blindssd/reference/map_beta.md) | Mixture of Beta distributions from `map_beta()` | Ratio of the event probabilities | `"MAPBERN"` | [MAPBERN](https://gosukehommaex.github.io/blindssd/articles/mapbern.md) |
| BINBETABall and Schnell (2016) | Numbers of subjects and of subjects with the event | [`binbeta_post()`](https://gosukehommaex.github.io/blindssd/reference/binbeta_post.md) | Beta, `prior_c` | Study drug proportion or ratio | `"BINBETA"` | [BINBETA](https://gosukehommaex.github.io/blindssd/articles/binbeta.md) |
| MULTIBINGoren et al. (2020), Lin et al. (2020) | As BINBETA, for each of several studies; completed studies also with unblinded data | [`multibin_post()`](https://gosukehommaex.github.io/blindssd/reference/multibin_post.md) | Beta, `prior_c` | Common rate ratio |  | [MULTIBIN](https://gosukehommaex.github.io/blindssd/articles/binbeta.md) |
| CANARYGould and Wang (2017) | Total event count, with the number of subjects or the exposure | [`canary_post()`](https://gosukehommaex.github.io/blindssd/reference/canary_post.md) | Beta or Gamma, `prior_c` | Ratio, difference or odds ratio | `"CANARY"` | [CANARY](https://gosukehommaex.github.io/blindssd/articles/canary.md) |
| BPPTBall (2011), Ye et al. (2020) | Pooled count, with the number of subjects or the exposure | [`bppt_post()`](https://gosukehommaex.github.io/blindssd/reference/bppt_post.md), [`bppt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/bppt_boundary.md) | Beta or Gamma prior of the pooled parameter, `prior` | Pooled proportion or rate | `"BPPT"` | [BPPT](https://gosukehommaex.github.io/blindssd/articles/sequential.md) |
| SPRT, MaxSPRT (frequentist)Yao et al. (2013), Kulldorff et al. (2011), Ye et al. (2020) | As BPPT | [`sprt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/sprt_boundary.md), [`maxsprt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/maxsprt_boundary.md) | None; known background value `rate0` | Pooled proportion or rate | `"SPRT"`, `"MAXSPRT"` | [SPRT](https://gosukehommaex.github.io/blindssd/articles/sprt.md) |
| Control chartsGould (2016) | Total event count | [`count_chart()`](https://gosukehommaex.github.io/blindssd/reference/count_chart.md), [`rr_prior()`](https://gosukehommaex.github.io/blindssd/reference/rr_prior.md) | Beta or Gamma, `prior_c` and `prior_d` | Total event count |  | [Control charts](https://gosukehommaex.github.io/blindssd/articles/sequential.md) |

The follow-up time of a subject ends at the analysis, or at the end of
the planned follow-up or the dropout if this is earlier, whether or not
the event occurred. The total exposure is the sum of the follow-up
times; in the total time at risk, the time of a subject with the event
ends at the event. [Which
model?](https://gosukehommaex.github.io/blindssd/articles/blindssd.html#which-model)
summarizes the conclusions of Duncan (2026).

## From blinded data to a signal

Subjects are randomized to study drug and control in the ratio \\k:1\\,
and the treatment group of a subject with the event is unknown. The
expected event count depends on both groups only through the pooled
rate, here with control rate \\\lambda_c\\ and rate ratio \\r\\:

\\\lambda\_{\text{pooled}} = \dfrac{\lambda_c\\(1 + k\\r)}{k + 1}\\

\\\text{signal if } \Pr(r \> r_0 \mid \text{blinded data}) \>
\text{cutoff}\\

The prior of \\\lambda_c\\ separates the two groups, so it must be
informative. By default \\r_0 = 1\\ (`rr0`) and `cutoff = 0.95`.

``` r
library(blindssd)

# 9 subjects with the event in 540 patient-years, 2:1 randomization,
# known background rate of 0.011 per patient-year
fit <- bdribs_post(y = 9, exposure = 540, k = 2, lambda_hp = 0.011,
                   pt_hp = Inf, p_prior = c(1, 1))
fit
fit$prob          # posterior probability of r > 1
summary(fit)      # one row; rbind() sets several models side by side
plot(fit)         # type = "cdf" for the distribution function
```

![Posterior density of the rate ratio with the critical value 1 as a
solid vertical line, the area above it shaded, and the 95 percent
interval as dashed vertical lines.](figures/posterior.png)

`plot(fit)`: posterior density of the rate ratio, critical value (solid
line), posterior probability above it (shaded) and 95% interval (dashed
lines). Example 2 of Mukhopadhyay et al. (2018).

**No signal**continue the blinded monitoring

**Signal**consider an unblinded evaluation

## Common arguments

|  |  |
|----|----|
| `y` | Number of subjects with the event, or of events; for the models of subject-level data, one value per subject |
| `n`, `exposure`, `t` | Number of subjects, total exposure or time at risk, follow-up time of each subject |
| `k` | Randomization ratio of study drug to control, `k:1` (1) |
| `lambda_hp`, `pt_hp` | Event rate and total patient time of the historical placebo data; the discount factor `df` (1) reduces their weight |
| `p_prior` | Beta prior of the probability \\p = rk/(rk + 1)\\ that a subject with the event is on study drug, `c(0.5, 0.5)`, for BDRIBS and EXP_BERN |
| `prior_c`, `prior_d` | Priors of the control and the study drug parameter: `c(shape1, shape2)` of a Beta or `c(shape, rate)` of a Gamma distribution |
| `rr0` | Critical value of the ratio (1); `crit` for CANARY and BPPT |
| `p0`, `rate0` | Critical value of the study drug proportion (BINBETA) or of its rate or probability (EXPTIME, MAPBERN), tested instead of the ratio |
| `cutoff` | Threshold of the posterior probability (0.95) |
| `t_star` | Time of the cumulative incidences, and of the relative risk of LL_BERN |
| `level` | Probability of the equal-tailed credible interval (0.95) |
| `details` | `FALSE` skips the quantiles and the plot data, for speed |

All times have the same unit as the rates of the priors. The exception
is `pt_hp` of `llbern_post()`, which is in patient-years for any unit of
`t`.

## Control prior from historical data

A proportion \\q\\ of \\n\\ subjects with the event, all followed up for
the time \\h\\, gives the event rate and the patient time of the Gamma
prior, with a constant hazard:

\\\lambda\_{HP} = -\log(1 - q) / h, \qquad PT\_{HP} = n\\h\\

\\\lambda_c \sim
\text{Gamma}\\\left(\dfrac{\lambda\_{HP}\\PT\_{HP}}{DF},\\
\dfrac{PT\_{HP}}{DF}\right)\\

``` r
# 1% of 500 subjects with the event within 12 weeks, in years
h <- 12 * 7 / 365.25
c(lambda_hp = -log(1 - 0.01) / h, pt_hp = 500 * h)

# Parameters of a prior from two quantiles (50% and 75%), or from the
# mean and the probability of an interval
elicit_prior(c(0.5, 2), c(0.5, 0.75), family = "gamma")
elicit_prior(c(0.10, 0.15), 0.85, family = "beta", mean = 0.13)

# Meta-analytic predictive (MAP) prior from three historical control
# arms with one year of follow-up
map <- map_beta(events = c(2, 1, 3), n = c(100, 80, 120))
attr(map, "moments")
```

`map_beta()` also takes subject-level data (`y`, `t`, `study`).
`prior_c` of `mapbern_post()` can be a mixture from the 'RBesT' package:
[MAPBERN](https://gosukehommaex.github.io/blindssd/articles/mapbern.md).

## Subject-level data

``` r
set.seed(2026)
d <- sim_blinded(n = 150, k = 1, accrual = 26, follow_up = 104,
                 analysis_time = 117, dist = "loglogistic",
                 par_p = c(7.3, 0.8), par_d = c(5.85, 0.8))
total <- time_at_risk(d$follow_up, d$event, d$event_time)
total             # exposure, time_at_risk and n_event

# Historical placebo data: 75 subjects with 104 weeks of follow-up
rate_hp <- -log(1 - ll_cdf(104, mu = 7.3, sigma = 0.8)) / 104
weeks_hp <- 75 * 104
fits <- list(
  bdribs_post(y = total[["n_event"]],         # BDRIBS(1)
              exposure = total[["exposure"]],
              lambda_hp = rate_hp, pt_hp = weeks_hp, df = 2),
  bdribs_post(y = total[["n_event"]],         # BDRIBS(2)
              exposure = total[["time_at_risk"]],
              lambda_hp = rate_hp, pt_hp = weeks_hp, df = 2),
  expbern_post(y = d$event, t = d$follow_up,
               lambda_hp = rate_hp, pt_hp = weeks_hp, df = 2),
  llbern_post(y = d$event, t = d$follow_up, mu_hp = 7.3,
              sigma_hp = 0.8, pt_hp = weeks_hp / 52,   # patient-years
              df_p = 2, t_star = 104),
  mapbern_post(y = d$event, t = d$follow_up / 52,   # years
               prior_c = map)
)
do.call(rbind, lapply(fits, summary))
```

The simulated data have the column `group` with the true treatment
group, which the models do not use. `ll_mu()` gives the location
parameter of the log-logistic distribution from a cumulative incidence.

**EXPTIME** counts all events of a subject and can test the study drug
rate itself:

``` r
set.seed(1)
months <- runif(600, 2, 18)
drug <- rbinom(600, 1, 2 / 3)
events <- rpois(600, ifelse(drug == 1, 0.016, 0.011) * months)
exptime_post(y = events, t = months, k = 2, prior_c = c(339, 26064),
             prior_d = c(7.39, 427.64), rate0 = 0.0156, cutoff = 0.62)
```

## Number of subjects and event count

``` r
# BINBETA: signal if P(theta_d > 0.15 | data) > 0.8
binbeta_post(y = 40, n = 300, k = 1, prior_c = c(31, 271),
             prior_d = c(1, 1), p0 = 0.15, cutoff = 0.8)

# CANARY: ratio, risk difference or odds ratio
canary_post(y = 12, n = 100, k = 1, prior_c = c(1, 49))
canary_post(y = 12, n = 100, k = 1, prior_c = c(1, 49),
            metric = "difference")

# BPPT: pooled proportion (n) or rate (exposure), in closed form
bppt_post(y = 1, n = 256, prior = c(1, 1), crit = 0.0022,
          cutoff = 0.8)
```

`likelihood = "poisson"` of `canary_post()` takes the total exposure as
`n` and a Gamma prior of the control rate.

## Several studies

`multibin_post()` estimates a rate ratio common to all studies.
Completed studies can enter with their unblinded counts, and the blinded
studies with less weight.

``` r
unblinded <- data.frame(y_c = c(0, 1, 4), n_c = c(118, 102, 80),
                        y_d = c(8, 3, 16), n_d = c(236, 203, 164))
multibin_post(y = c(5, 6, 2, 7), n = c(307, 582, 68, 307),
              k = c(1, 1, 1, 2), prior_c = c(7, 493),
              unblinded = unblinded, weight = 0.5)

# One BDRIBS analysis of two studies with the ratios 1:1 and 2:1
bdribs_post(y = 16, exposure = 330,
            k = pooled_ratio(exposure = c(250, 80), k = c(1, 2)),
            lambda_hp = 496 / 15730, pt_hp = 15730)
```

## What a signal means

Blinded data alone cannot distinguish a wrong assumption about the
background rate from an effect of the study drug. A signal is a reason
to consider an unblinded evaluation, not evidence that the study drug
causes the event. Repeat the analysis with other plausible background
rates:

``` r
bdribs_grid(y = 7:11, exposure = 540, k = 2,
            lambda_hp = c(0.008, 0.011, 0.015), p_prior = c(1, 1))
```

`bdribs_grid()` also takes several exposures, for contour plots of the
posterior probability: [BDRIBS
monitoring](https://gosukehommaex.github.io/blindssd/articles/bdribs-monitoring.md).

## Boundaries the smallest count with a signal

|  |  |
|----|----|
| [`signal_count()`](https://gosukehommaex.github.io/blindssd/reference/signal_count.md) | CANARY or BINBETA (`method`): posterior probability above `cutoff` |
| [`bppt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/bppt_boundary.md) | BPPT: posterior probability above `cutoff` that the pooled proportion or rate exceeds `crit` |
| [`sprt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/sprt_boundary.md) | SPRT: log likelihood ratio of `rate1` to `rate0` of at least \\\log\\{(1 - \beta)/\alpha\\}\\ |
| [`maxsprt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/maxsprt_boundary.md) | MaxSPRT: critical value for which the probability of a signal at any planned analysis is at most `alpha` under `rate0` |

``` r
looks <- seq(40, 400, by = 40)        # subjects at the analyses
bppt <- bppt_boundary(n = looks, prior = c(1, 19), crit = 0.05)
sprt <- sprt_boundary(n = looks, rate0 = 0.05, rate1 = 0.075)
maxsprt <- maxsprt_boundary(n = looks, rate0 = 0.05)
maxsprt                               # y_crit or more: signal
plot(maxsprt)                         # scale = "proportion"

signal_count(n = c(100, 200, 500), method = "canary",
             prior_c = c(20, 980), crit = 2, cutoff = 0.8)
```

![Step function of the smallest event count with a signal against the
number of subjects, with a point at each of ten
analyses.](figures/boundary.png)

`plot(maxsprt)`: a count on or above the line gives a signal.

With `exposure` in place of `n`, the last three functions use the
Poisson likelihood.

## Exact operating characteristics

`bppt_oc()` takes the boundary of any of these rules and gives the
probability of a signal so far, and the number of subjects at the first
signal, under true values of both groups; `count_oc()` gives the
probability of a signal at single analyses.

``` r
oc <- bppt_oc(maxsprt, rate_c = 0.05, rate_d = c(0.05, 0.10, 0.15))
oc
plot(oc)

count_oc(maxsprt$y_crit, maxsprt$n, rate_c = 0.05, rate_d = 0.10)
```

![Probability of a signal so far against the number of subjects, as a
step function for each of three study drug
probabilities.](figures/oc.png)

`plot(oc)`: probability of a signal at or before each analysis; the
first scenario has no effect.

## Control charts of the total event count

`count_chart()` gives the quantiles of the count that the priors lead
one to expect; `rr_prior()` derives the prior of the study drug from
that of the control, and `rr_cdf()` shows the prior of the ratio that
they imply.

``` r
prior_c <- c(52, 348)
prior_d <- rr_prior(prior_c, method = "ratio")$prior_d
rr_cdf(c(1, 2, 4), prior_d, prior_c)
chart <- count_chart(n = seq(200, 2000, by = 200),
                     prior_c = prior_c, prior_d = prior_d)
chart
plot(chart)
```

## Simulate a planned trial

``` r
rate_of <- function(ip, t) -log(1 - ip) / t   # constant hazard
design <- list(n = 300, k = 2, accrual = 26, follow_up = 52,
               analysis_time = c(26, 52, 78), dist = "exponential",
               par_p = rate_of(0.05, 52), par_d = rate_of(0.10, 52))

rate0 <- rate_of(0.05, 52)
priors <- list(
  bdribs = list(lambda_hp = rate0, pt_hp = 500 * 52),
  bppt = list(prior = c(5, 5 / rate0), crit = rate0,
              likelihood = "poisson"),
  sprt = list(rate0 = rate0, rate1 = rate0 * (1 + 2 * 2) / 3,
              likelihood = "poisson")
)
sim <- sim_oc(n_sim = 500, design = design,
              models = c("BDRIBS2", "BPPT", "SPRT"), priors = priors,
              t_star = 52, seed = 1)
sim
plot(sim)                # proportion of trials with a signal
```

`design` has the arguments of `sim_blinded()`. `priors` has one element
for each model, with the arguments of its function: `bdribs`, `expbern`,
`llbern`, `exptime`, `mapbern`, `binbeta`, `canary`, `bppt`, `sprt` and
`maxsprt`
([`?sim_oc`](https://gosukehommaex.github.io/blindssd/reference/sim_oc.md)).

`keep = TRUE` keeps the result of every trial, from which the proportion
of trials with a signal follows for any other threshold. The models of
subject-level data take longer: start with few trials.

## Compare models and scenarios

`compare_oc()` applies the models to the same simulated trials under
several scenarios; each scenario replaces elements of `design`.

``` r
scenarios <- list("No effect" = list(par_d = rate_of(0.05, 52)),
                  "Doubled" = list(par_d = rate_of(0.10, 52)),
                  "Tripled" = list(par_d = rate_of(0.15, 52)))
comparison <- compare_oc(n_sim = 500, design = design,
                         scenarios = scenarios,
                         models = c("BDRIBS2", "BPPT", "SPRT"),
                         priors = priors, seed = 1)
comparison
plot(comparison)
```

![Proportion of simulated trials with a signal at any analysis for three
models in three scenarios, without an effect and with a doubled and a
tripled incidence.](figures/compare.png)

`plot(comparison)`: proportion of trials with a signal at any analysis.
Include a scenario in which the background rate differs from the prior.

`n_cores` runs the simulation in parallel.

## Reading a result

|  |  |
|----|----|
| `fit$prob`, `fit$signal` | Posterior probability above the critical value, and whether it exceeds `cutoff` |
| `fit$rr` | Posterior mean, median and credible interval of the ratio (of the metric for CANARY, of the pooled parameter for BPPT) |
| `fit$estimates` | Posterior means of the parameters |
| `fit$incidence` | Cumulative incidences at `t_star` and their difference, for the models with `t_star` |
| `fit$integration$error` | Estimate of the integration error of `prob` (`NA` for BDRIBS, which uses adaptive quadrature) |

The posterior mean of the ratio is `Inf` for some priors, for example
for EXP_BERN with the default `p_prior`; use the median.

``` r
plot(fit, title = "Blinded review", base_size = 12,
     legend_position = "right", xlab = "Rate ratio")
```

All `plot()` methods return ggplot objects and take `colors`,
`linetypes` and `linewidth`.

## How the package is checked

- `inst/reproduce`: scripts that compare the package with the published
  tables, examples and simulations of the articles of the methods.
- `inst/validation`: scripts that compare it with MCMC, with the R
  packages bdribs, bssd and Sequential, with finer integration grids and
  with a second implementation in Python.
- Every compared value is PASS, EXPLAINED (with the registered reason),
  FAIL, NOT JUDGED or NO REFERENCE. The [home
  page](https://gosukehommaex.github.io/blindssd/index.html#validation)
  has the numbers and the published values that are not reproduced.
- [Why MCMC is not
  needed](https://gosukehommaex.github.io/blindssd/articles/mcmc.md) for
  these models.

## Install and documentation

``` r
install.packages("blindssd")
# The development version
remotes::install_github("gosukehommaEX/blindssd")

vignette("blindssd")
```

- [Get
  started](https://gosukehommaex.github.io/blindssd/articles/blindssd.md)
  and the
  [articles](https://gosukehommaex.github.io/blindssd/articles/index.md)
  of the models.
- [Reference](https://gosukehommaex.github.io/blindssd/reference/index.md)
  of all functions and
  [changelog](https://gosukehommaex.github.io/blindssd/news/index.md).
- Source and issues:
  [github.com/gosukehommaEX/blindssd](https://github.com/gosukehommaEX/blindssd).
