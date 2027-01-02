# blindssd

blindssd computes the posterior probability of a safety signal from
blinded clinical trial data, in which the treatment groups of the
subjects with an adverse event are unknown, with published Bayesian
methods. The posterior quantities are obtained by numerical integration
instead of Markov chain Monte Carlo (MCMC) sampling, so the results do
not depend on a random seed and are fast enough for simulation studies.
Two frequentist rules for the pooled event count, the sequential
probability ratio test (SPRT) and the maximized SPRT (MaxSPRT), are
included for comparison.

The results depend on what is assumed about the control group, through
the prior distribution of the control parameters or a background rate
that is taken as known. Blinded data alone cannot distinguish a wrong
assumption about the background rate from an effect of the study drug. A
signal is therefore a reason to consider an unblinded evaluation, not
evidence that the study drug causes the event.

## Models and functions

| Model | Blinded data | Function | Tested quantity |
|----|----|----|----|
| BDRIBS(1) (Mukhopadhyay et al., 2018; Duncan, 2026) | number of subjects with the event and total exposure time | [`bdribs_post()`](https://gosukehommaex.github.io/blindssd/reference/bdribs_post.md) | rate ratio |
| BDRIBS(2) (Mukhopadhyay et al., 2018; Duncan, 2026) | number of subjects with the event and total time at risk | [`bdribs_post()`](https://gosukehommaex.github.io/blindssd/reference/bdribs_post.md) | rate ratio |
| BINBETA (Ball and Schnell, 2016) | numbers of subjects and of subjects with the event | [`binbeta_post()`](https://gosukehommaex.github.io/blindssd/reference/binbeta_post.md) | study drug proportion or ratio |
| MULTIBIN (Goren et al., 2020; Lin et al., 2020) | the same, for each of several studies; completed studies also with unblinded data | [`multibin_post()`](https://gosukehommaex.github.io/blindssd/reference/multibin_post.md) | common rate ratio |
| CANARY (Gould and Wang, 2017) | total event count, with external control data | [`canary_post()`](https://gosukehommaex.github.io/blindssd/reference/canary_post.md) | ratio, difference or odds ratio |
| EXP_BERN (Duncan, 2026) | event indicator and follow-up time of each subject | [`expbern_post()`](https://gosukehommaex.github.io/blindssd/reference/expbern_post.md) | rate ratio |
| LL_BERN (Duncan, 2026) | event indicator and follow-up time of each subject | [`llbern_post()`](https://gosukehommaex.github.io/blindssd/reference/llbern_post.md) | ratio of the cumulative incidences at `t_star` |
| EXPTIME (Schnell and Ball, 2016) | number of events and follow-up time of each subject | [`exptime_post()`](https://gosukehommaex.github.io/blindssd/reference/exptime_post.md) | study drug rate or rate ratio |
| MAPBERN (Brock et al., 2023) | event indicator and follow-up time of each subject, historical control arms | [`mapbern_post()`](https://gosukehommaex.github.io/blindssd/reference/mapbern_post.md), [`map_beta()`](https://gosukehommaex.github.io/blindssd/reference/map_beta.md) | ratio of the event probabilities |
| BDRIBS monitoring (Waterhouse et al., 2022) | as BDRIBS, on grids of data and for pooled trials | [`bdribs_grid()`](https://gosukehommaex.github.io/blindssd/reference/bdribs_grid.md), [`pooled_ratio()`](https://gosukehommaex.github.io/blindssd/reference/pooled_ratio.md) | rate ratio |
| BPPT (Ball, 2011; Ye et al., 2020) | pooled number of subjects with the event, or of events and exposure | [`bppt_post()`](https://gosukehommaex.github.io/blindssd/reference/bppt_post.md), [`bppt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/bppt_boundary.md), [`bppt_oc()`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md) | pooled proportion or rate |
| SPRT and MaxSPRT (Yao et al., 2013; Kulldorff et al., 2011; Ye et al., 2020) | as BPPT; frequentist rules for comparison | [`sprt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/sprt_boundary.md), [`maxsprt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/maxsprt_boundary.md) | pooled proportion or rate |
| Control charts (Gould, 2016) | total event count | [`count_chart()`](https://gosukehommaex.github.io/blindssd/reference/count_chart.md), [`rr_prior()`](https://gosukehommaex.github.io/blindssd/reference/rr_prior.md), [`rr_cdf()`](https://gosukehommaex.github.io/blindssd/reference/rr_cdf.md) | total event count |

The follow-up time of a subject runs from the entry to the analysis, or
to the end of the planned follow-up or the dropout if this is earlier,
whether or not the event occurred. The total exposure time is the sum of
the follow-up times. In the total time at risk, the time of a subject
with the event ends at the event.
[`time_at_risk()`](https://gosukehommaex.github.io/blindssd/reference/time_at_risk.md)
computes both totals from subject-level data.

BDRIBS is the Poisson-based model of Mukhopadhyay et al. (2018), with
the total exposure time or the total time at risk as specified by Duncan
(2026); with `pt_hp = Inf`,
[`bdribs_post()`](https://gosukehommaex.github.io/blindssd/reference/bdribs_post.md)
performs the screening analysis of Mukhopadhyay et al. (2018) with a
known background rate. The posterior functions (`*_post()`) return
objects with [`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods.

Other functions:

- [`signal_count()`](https://gosukehommaex.github.io/blindssd/reference/signal_count.md):
  smallest event count with a signal for a number of subjects (decision
  boundaries and control charts).
- [`count_oc()`](https://gosukehommaex.github.io/blindssd/reference/count_oc.md):
  exact probability that the event count reaches the boundary.
- [`elicit_prior()`](https://gosukehommaex.github.io/blindssd/reference/elicit_prior.md):
  parameters of a Gamma, Beta or lognormal prior from two quantiles, or
  from a mean and the probability of an interval.
- [`time_at_risk()`](https://gosukehommaex.github.io/blindssd/reference/time_at_risk.md):
  total exposure time and total time at risk from subject-level data.
- [`ll_cdf()`](https://gosukehommaex.github.io/blindssd/reference/ll_cdf.md)
  and
  [`ll_mu()`](https://gosukehommaex.github.io/blindssd/reference/ll_mu.md):
  cumulative incidence and location parameter of the log-logistic
  distribution.
- [`sim_blinded()`](https://gosukehommaex.github.io/blindssd/reference/sim_blinded.md):
  simulation of blinded trial data.
- [`sim_oc()`](https://gosukehommaex.github.io/blindssd/reference/sim_oc.md):
  operating characteristics of the models by simulation, including the
  models of the pooled count (BINBETA, CANARY and BPPT) and the SPRT and
  the MaxSPRT.
- [`compare_oc()`](https://gosukehommaex.github.io/blindssd/reference/compare_oc.md):
  comparison of the operating characteristics of several models under
  several scenarios, with the same simulated trials.

[`bppt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/bppt_boundary.md),
[`sprt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/sprt_boundary.md),
[`maxsprt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/maxsprt_boundary.md),
[`signal_count()`](https://gosukehommaex.github.io/blindssd/reference/signal_count.md),
[`bppt_oc()`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md),
[`count_chart()`](https://gosukehommaex.github.io/blindssd/reference/count_chart.md),
[`sim_oc()`](https://gosukehommaex.github.io/blindssd/reference/sim_oc.md)
and
[`compare_oc()`](https://gosukehommaex.github.io/blindssd/reference/compare_oc.md)
return objects with [`print()`](https://rdrr.io/r/base/print.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods.
[`bppt_oc()`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md)
gives the exact operating characteristics for the boundary of any of
these rules. The
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods use
ggplot2 and return ggplot objects.
[`vignette("mcmc")`](https://gosukehommaex.github.io/blindssd/articles/mcmc.md)
explains why MCMC is not needed for these models.

## Installation

``` r

# Release version from CRAN
install.packages("blindssd")

# Development version from GitHub
# install.packages("remotes")
remotes::install_github("gosukehommaEX/blindssd")
```

## Examples

Hypothetical example 2 of Mukhopadhyay et al. (2018, Section 4.4) has 9
subjects with the event in 540 patient-years of blinded exposure, a 2:1
randomization, and a known background rate of 0.011 per patient-year on
placebo.

``` r

library(blindssd)
fit <- bdribs_post(y = 9, exposure = 540, k = 2, lambda_hp = 0.011,
                   pt_hp = Inf, p_prior = c(1, 1))
fit
#> Model: BDRIBS 
#> Relative risk: rate ratio r of study drug to placebo
#> P(r > 1 | data) = 0.753
#> Signal (posterior probability > 0.95): no
#> Posterior of r: mean 1.522, median 1.438, 95% interval (0.379, 3.143)
```

The posterior probability of r \> 1 is 0.753. The article reports 0.756,
computed by MCMC with the bdribs package.

The four models of Duncan (2026) (BDRIBS(1), BDRIBS(2), EXP_BERN and
LL_BERN) applied to simulated subject-level data (150 subjects, 1:1
randomization, log-logistic times to the event, analysis at week 117):

``` r

set.seed(2026)
d <- sim_blinded(n = 150, k = 1, accrual = 26, follow_up = 104,
                 analysis_time = 117, dist = "loglogistic",
                 par_p = c(7.3, 0.8), par_d = c(5.85, 0.8))
tar <- time_at_risk(d$follow_up, d$event, d$event_time)
# historical placebo data: event rate per week, total patient-weeks
lambda_hp <- -log(1 - ll_cdf(104, mu = 7.3, sigma = 0.8)) / 104
pt_weeks <- 75 * 104
# df, df_p: discount factor; larger values give the historical data less weight
# (default 1: no discount)
fits <- list(
  BDRIBS1 = bdribs_post(y = tar[["n_event"]], exposure = tar[["exposure"]],
                        k = 1, lambda_hp = lambda_hp, pt_hp = pt_weeks,
                        df = 2),
  BDRIBS2 = bdribs_post(y = tar[["n_event"]],
                        exposure = tar[["time_at_risk"]], k = 1,
                        lambda_hp = lambda_hp, pt_hp = pt_weeks, df = 2),
  EXP_BERN = expbern_post(y = d$event, t = d$follow_up, k = 1,
                          lambda_hp = lambda_hp, pt_hp = pt_weeks, df = 2),
  LL_BERN = llbern_post(y = d$event, t = d$follow_up, k = 1, mu_hp = 7.3,
                        sigma_hp = 0.8,
                        pt_hp = pt_weeks / 52,  # patient-years (see ?llbern_post)
                        df_p = 2, t_star = 104)
)
res <- do.call(rbind, lapply(fits, summary))
res$model <- names(fits)
res[, c("model", "prob", "signal", "rr_median", "error")]
#>             model      prob signal rr_median        error
#> BDRIBS1   BDRIBS1 0.7909268  FALSE  2.879204           NA
#> BDRIBS2   BDRIBS2 0.8049487  FALSE  3.030938           NA
#> EXP_BERN EXP_BERN 0.8202782  FALSE  3.242507 1.180896e-07
#> LL_BERN   LL_BERN 0.9351465  FALSE  4.217216 3.733315e-04
```

[`vignette("blindssd")`](https://gosukehommaex.github.io/blindssd/articles/blindssd.md)
gives an overview of the models, guidance on their choice, the priors of
this example and the simulation of the operating characteristics. The
articles
[`vignette("bdribs1")`](https://gosukehommaex.github.io/blindssd/articles/bdribs1.md),
[`vignette("bdribs2")`](https://gosukehommaex.github.io/blindssd/articles/bdribs2.md),
[`vignette("bdribs-monitoring")`](https://gosukehommaex.github.io/blindssd/articles/bdribs-monitoring.md),
[`vignette("binbeta")`](https://gosukehommaex.github.io/blindssd/articles/binbeta.md),
[`vignette("canary")`](https://gosukehommaex.github.io/blindssd/articles/canary.md),
[`vignette("expbern")`](https://gosukehommaex.github.io/blindssd/articles/expbern.md),
[`vignette("llbern")`](https://gosukehommaex.github.io/blindssd/articles/llbern.md),
[`vignette("exptime")`](https://gosukehommaex.github.io/blindssd/articles/exptime.md),
[`vignette("mapbern")`](https://gosukehommaex.github.io/blindssd/articles/mapbern.md),
[`vignette("sequential")`](https://gosukehommaex.github.io/blindssd/articles/sequential.md)
and
[`vignette("sprt")`](https://gosukehommaex.github.io/blindssd/articles/sprt.md)
describe each model, with examples, the accuracy of the numerical
integration, the comparison with MCMC and the reproduction of the
published results. The documentation is also available at
<https://gosukehommaex.github.io/blindssd/>, with a [cheat
sheet](https://gosukehommaex.github.io/blindssd/cheatsheet/blindssd_cheatsheet.html)
of the models and functions.

## Validation

- `tests/testthat` has 87 test files with 288
  [`testthat::test_that()`](https://testthat.r-lib.org/reference/test_that.html)
  blocks. The reference values of the numerical results were computed
  beforehand in Python.
- [`inst/reproduce`](https://github.com/gosukehommaEX/blindssd/tree/main/inst/reproduce)
  compares the package with the published tables, worked examples and
  simulations of the articles listed under References.
- [`inst/validation`](https://github.com/gosukehommaEX/blindssd/tree/main/inst/validation)
  compares the package with MCMC (JAGS and the packages bdribs and
  [bssd](https://CRAN.R-project.org/package=bssd) of the authors of
  BDRIBS and of Brock et al., 2023), with the R package Sequential, with
  finer integration grids, and with a second implementation in Python,
  which was written by the author of blindssd with other numerical
  methods.

Each item is judged as PASS (agreement within the tolerance), EXPLAINED
(a difference whose reason is registered), FAIL (a difference without an
identified reason), NOT JUDGED (a published value that is shown for
comparison only, because the article does not report the settings or the
data that are needed to judge it) or NO REFERENCE (no published value):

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

The EXPLAINED, FAIL and NOT JUDGED items are published values that are
not reproduced. The main ones are:

- Brock et al. (2023): the mean posterior probability in 15 of the 96
  settings of the simulation, all with rare events and 120 historical
  subjects (EXPLAINED; the reason is inferred from the agreement of the
  results, because the article does not report all settings).
- Lin et al. (2020): 13 values of Figure 2 with the control prior that
  the article states (EXPLAINED; all values agree with another prior,
  which is also inferred).
- Duncan (2026): 1 of the 18 statements about the simulations (FAIL),
  and many simulated proportions of trials with a signal (NOT JUDGED;
  median difference 0.09, largest difference 0.76). The article does not
  report all settings of the simulations.
- Ye et al. (2020): the critical values of the MaxSPRT (NOT JUDGED),
  whose settings the article does not report.

The other EXPLAINED items have reasons such as a misprint, a coarse
grid, the Monte Carlo error of few draws or a prior other than the
stated one in the article.
[`inst/reproduce/results/SUMMARY.md`](https://github.com/gosukehommaEX/blindssd/blob/main/inst/reproduce/results/SUMMARY.md)
lists the reasons for all EXPLAINED items and the differences of the NOT
JUDGED items.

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
