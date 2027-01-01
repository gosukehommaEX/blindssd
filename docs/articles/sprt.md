# SPRT and MaxSPRT: frequentist rules for the pooled count

``` r

library(blindssd)
```

## Two rules without a prior

This article describes two frequentist rules that blindssd contains for
comparison with the Bayesian methods: the sequential probability ratio
test (SPRT) of Wald (1945), which Yao et al. (2013) and Ye et al. (2020)
apply to blinded safety data, and the maximized SPRT (MaxSPRT) of
Kulldorff et al. (2011), which Ye et al. (2020) also apply. Like the
Bayesian posterior probability threshold (BPPT) method
([`vignette("sequential")`](https://gosukehommaex.github.io/blindssd/articles/sequential.md)),
both rules use only the pooled data: the number of subjects with the
event among all subjects, or the number of events in the total exposure.
They compare the pooled proportion or rate with a background value
\\p_0\\ that is taken as known, and give a signal when the log
likelihood ratio (LLR) reaches a critical value. They do not estimate
the risk in each arm, and a signal does not tell whether the study drug
causes the excess.

- [`sprt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/sprt_boundary.md)
  tests \\p_0\\ against one larger value \\p_1\\, which has to be
  chosen.
- [`maxsprt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/maxsprt_boundary.md)
  tests \\p_0\\ against all larger values. Its critical value depends on
  the planned analyses.

Both functions return the smallest pooled count that gives a signal at
each analysis, in the same form as
[`bppt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/bppt_boundary.md),
so that
[`bppt_oc()`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md)
computes their exact operating characteristics, and
[`print()`](https://rdrr.io/r/base/print.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) show them.

## SPRT

With \\y\\ of \\n\\ subjects with the event, the LLR is \\ \mathrm{LLR}
= y \log\frac{p_1 (1 - p_0)}{p_0 (1 - p_1)} - n \log\frac{1 - p_0}{1 -
p_1}, \\ and with \\y\\ events in the exposure \\E\\, it is \\y
\log(\lambda_1 / \lambda_0) - E (\lambda_1 - \lambda_0)\\ for the
background rate \\\lambda_0\\ and the rate \\\lambda_1\\ of the
alternative hypothesis. A signal is given when \\\mathrm{LLR} \ge
\log\\(1 - \beta) / \alpha\\\\. Only this upper boundary of Wald is
used: the lower boundary would declare the trial safe and stop the
monitoring. The probability of a signal under \\p_0\\ is then at most
\\\alpha / (1 - \beta)\\, for any number of analyses at any times.

The value \\p_1\\ is a *pooled* proportion. When the study drug and the
control are randomized in the ratio \\k:1\\, the event probability of
the control is \\p_c\\, and the relative risk is \\R\\, the pooled
proportion is \\ p_1 = p_c \frac{1 + k R}{1 + k}. \\ With 1:1
randomization, a doubled risk on the study drug raises the pooled
proportion by a factor of 1.5 only. In the following example, up to 400
subjects are randomized 1:1, the background proportion is 0.05, and the
data are analyzed after every 40 subjects:

``` r

looks <- seq(40, 400, by = 40)
p0 <- 0.05
sprt <- sprt_boundary(n = looks, rate0 = p0, rate1 = p0 * (1 + 2) / 2,
                      alpha = 0.05, beta = 0.1)
sprt
#> Smallest event count with a signal (SPRT)
#> Critical value of the log likelihood ratio: 2.89
#>      n y_crit      llr llr_below
#> 1   40     10 3.254604  2.822470
#> 2   80     12 3.052140  2.620007
#> 3  120     15 3.281811  2.849677
#> 4  160     17 3.079348  2.647214
#> 5  200     20 3.309018  2.876884
#> 6  240     22 3.106555  2.674421
#> 7  280     24 2.904091  2.471958
#> 8  320     27 3.133762  2.701628
#> 9  360     29 2.931298  2.499165
#> 10 400     32 3.160969  2.728835
```

The columns `llr` and `llr_below` are the log likelihood ratios of the
critical count and of one event less. The critical count is a linear
function of the number of subjects, rounded up.

## MaxSPRT

The MaxSPRT replaces \\p_1\\ by the maximum likelihood estimate, so no
alternative has to be chosen. For \\y \> n p_0\\, \\ \mathrm{LLR} = y
\log\frac{y}{n p_0} + (n - y) \log\frac{n - y}{n (1 - p_0)}, \\ and for
\\y\\ events with the expected number \\\mu = E \lambda_0 \< y\\,
\\\mathrm{LLR} = \mu - y + y \log(y / \mu)\\; otherwise the LLR is 0.
The bound \\\alpha / (1 - \beta)\\ of the SPRT does not hold for it, and
the critical value has to be computed for the planned analyses.
[`maxsprt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/maxsprt_boundary.md)
finds the smallest attainable value of the LLR for which the probability
of a signal at any of the analyses under \\p_0\\ is at most \\\alpha\\,
with the exact computation of
[`bppt_oc()`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md):

``` r

maxsprt <- maxsprt_boundary(n = looks, rate0 = p0, alpha = 0.05)
maxsprt
#> Smallest event count with a signal (MaxSPRT)
#> Critical value of the log likelihood ratio: 2.519
#> Probability of a signal at any planned analysis under rate0: 0.048
#>      n y_crit      llr llr_below
#> 1   40      6 2.810002  1.703120
#> 2   80     10 3.406240  2.466576
#> 3  120     13 3.270920  2.478506
#> 4  160     15 2.592847  1.954632
#> 5  200     18 2.750996  2.151241
#> 6  240     21 2.931948  2.358534
#> 7  280     23 2.572051  2.065198
#> 8  320     26 2.789511  2.291736
#> 9  360     28 2.518962  2.067032
#> 10 400     31 2.746672  2.296702
```

The probability is less than \\\alpha\\, because the counts are
discrete. The argument `n` must contain all planned analyses, because
the critical count at an analysis depends on the others. With 400
subjects, a single analysis gives a signal with fewer events than the
last of the ten analyses:

``` r

single <- maxsprt_boundary(n = 400, rate0 = p0, alpha = 0.05)
c(one = single$y_crit, ten = maxsprt$y_crit[maxsprt$n == 400])
#> one ten 
#>  28  31
```

If the analyses actually take place at other times than planned,
`llr_crit` gives the boundary at the actual numbers of subjects for the
critical value of the plan:

``` r

maxsprt_boundary(n = c(38, 85, 121), rate0 = p0,
                 llr_crit = attr(maxsprt, "llr_crit"))
#> Smallest event count with a signal (MaxSPRT)
#> Critical value of the log likelihood ratio: 2.519
#> Probability of a signal at any planned analysis under rate0: 0.0212
#>     n y_crit      llr llr_below
#> 1  38      6 3.041611  1.875005
#> 2  85     10 3.016422  2.145279
#> 3 121     13 3.208054  2.424899
```

This boundary does not keep the type I error of the plan. The critical
value belongs to the planned analyses, and with more analyses, or with
analyses at other numbers of subjects, the probability of a signal under
\\p_0\\ can exceed \\\alpha\\. The result shows this probability
(attribute `prob_null`). With the critical value of the plan above (an
analysis after every 40 subjects) and analyses after every 40, 20, 10
and 1 subjects, it is

``` r

steps <- c(40, 20, 10, 1)
prob_null <- vapply(steps, function(step) {
  b <- maxsprt_boundary(n = seq(step, 400, by = step), rate0 = p0,
                        llr_crit = attr(maxsprt, "llr_crit"))
  attr(b, "prob_null")
}, numeric(1))
data.frame(step = steps, prob_null = round(prob_null, 4))
#>   step prob_null
#> 1   40    0.0480
#> 2   20    0.0642
#> 3   10    0.0794
#> 4    1    0.1412
```

`prob_null` should therefore be checked when the analyses differ from
the plan. If it exceeds \\\alpha\\, the critical value has to be
computed again with `alpha` for the actual and the remaining planned
analyses.

For the total exposure, the arguments are `exposure` and a rate per unit
of exposure. Early in a trial, very few events can give a signal. The
argument `min_events` sets the smallest number of events with a signal;
Kulldorff and Silva (2017) recommend 3 to 6 events. For a background
rate of 1 per 100 patient-years:

``` r

maxsprt_boundary(exposure = seq(50, 500, by = 50), rate0 = 0.01,
                 min_events = 3)
#> Smallest event count with a signal (MaxSPRT)
#> Critical value of the log likelihood ratio: 2.592
#> Probability of a signal at any planned analysis under rate0: 0.0437
#>    exposure y_crit      llr llr_below
#> 1        50      3 2.875278  1.272589
#> 2       100      5 4.047190  2.545177
#> 3       150      6 3.817766  2.519864
#> 4       200      6 2.591674  1.581454
#> 5       250      7 2.707336  1.752812
#> 6       300      8 2.846634  1.931085
#> 7       350      9 3.000154  2.113429
#> 8       400     10 3.162907  2.298372
#> 9       450     11 3.331997  2.485077
#> 10      500     11 2.673031  1.931472
```

## Comparison with BPPT

The following table compares the rules with BPPT for the same trial. The
prior of the pooled proportion is \\\mathrm{Beta}(1, 19)\\, whose mean
is \\p_0\\, and the thresholds of the posterior probability that the
pooled proportion exceeds \\p_0\\ are 0.95 and 0.98. The values are the
exact probabilities of a signal at any analysis:

``` r

rules <- list(sprt, maxsprt)
rules[3:4] <- lapply(c(0.95, 0.98), function(cutoff) {
  bppt_boundary(n = looks, prior = c(1, 19), crit = p0, cutoff = cutoff)
})
names(rules) <- c("SPRT", "MaxSPRT", "BPPT, 0.95", "BPPT, 0.98")
rate_c <- c(0.05, 0.05, 0.05, 0.07)
rate_d <- c(0.05, 0.10, 0.15, 0.07)
prob <- t(vapply(rules, function(b) {
  mapply(function(pc, pd) bppt_oc(b, rate_c = pc, rate_d = pd)$summary$prob,
         rate_c, rate_d)
}, numeric(4)))
colnames(prob) <- c("both 0.05", "drug 0.10", "drug 0.15", "both 0.07")
round(prob, 3)
#>            both 0.05 drug 0.10 drug 0.15 both 0.07
#> SPRT           0.017     0.459     0.947     0.317
#> MaxSPRT        0.048     0.571     0.968     0.430
#> BPPT, 0.95     0.109     0.731     0.988     0.604
#> BPPT, 0.98     0.041     0.564     0.967     0.421
```

- In the first column, the event is as frequent as expected in both
  arms, and the values are probabilities of a false signal. The SPRT
  stays far below its bound \\\alpha / (1 - \beta) =\\ 0.056 in this
  trial. For BPPT, the threshold of the posterior probability does not
  limit the probability of a false signal, which is 0.109 with the
  threshold 0.95.
- With the threshold 0.98, the probabilities of a false signal of BPPT
  and of the MaxSPRT are similar. The two boundaries then differ at 1 of
  the 10 analyses, and the probabilities of a signal differ by at most
  0.009. When their probabilities of a false signal are made equal, a
  rule with a known background and one with a posterior probability of
  the pooled proportion can thus behave almost alike.
- In the last column, the study drug has no effect, but the event is
  more frequent than expected in both arms (0.07 instead of 0.05). All
  rules give a signal in 32% to 60% of the trials. A rule that takes the
  background as known cannot tell a wrong background from an effect of
  the study drug. The models that describe the uncertainty of the
  background by a prior distribution, such as
  [`bdribs_post()`](https://gosukehommaex.github.io/blindssd/reference/bdribs_post.md)
  or
  [`canary_post()`](https://gosukehommaex.github.io/blindssd/reference/canary_post.md),
  do not remove this problem, but their results take the uncertainty
  into account.

The critical counts of the four rules:

``` r

d <- data.frame(n = rep(looks, times = length(rules)), y = c(y_crit),
                rule = factor(rep(names(rules), each = length(looks)),
                              levels = names(rules)))
ggplot2::ggplot(d, ggplot2::aes(n, y, colour = rule, linetype = rule,
                                shape = rule)) +
  ggplot2::geom_line() +
  ggplot2::geom_point(size = 2.5) +
  ggplot2::scale_shape_manual(values = c(16, 0, 17, 4)) +
  ggplot2::scale_colour_manual(values = c("#000000", "#E69F00", "#56B4E9",
                                          "#009E73")) +
  ggplot2::labs(x = "Number of subjects", y = "Smallest count with a signal",
                colour = NULL, linetype = NULL, shape = NULL) +
  ggplot2::theme_bw() +
  ggplot2::theme(legend.position = "bottom")
```

![Smallest count with a signal of the four
rules](sprt_files/figure-html/boundaries-1.png)

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of the result
of
[`bppt_oc()`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md)
draws the probability of a signal so far for one rule:

``` r

plot(bppt_oc(maxsprt, rate_c = 0.05, rate_d = c(0.05, 0.10, 0.15)))
```

![Probability of a signal of the MaxSPRT so
far](sprt_files/figure-html/oc-plot-1.png)

## Simulation with staggered entry

[`bppt_oc()`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md)
assumes the same event probability for all subjects of an arm. With
staggered entry, the subjects have different follow-up times at an
analysis, and
[`sim_oc()`](https://gosukehommaex.github.io/blindssd/reference/sim_oc.md)
and
[`compare_oc()`](https://gosukehommaex.github.io/blindssd/reference/compare_oc.md)
apply the rules to simulated trials as the models `"SPRT"` and
`"MAXSPRT"`. The settings are given in `priors$sprt` and
`priors$maxsprt`. In the following design, 400 subjects enter uniformly
over 52 weeks and are followed up for 26 weeks, and the analyses are at
weeks 26, 52 and 78. The Poisson likelihood with the total time at risk
takes the different follow-up times into account. The critical value of
the MaxSPRT is computed for the exposure that is expected at the three
analyses under the background rate, which corresponds to an incidence of
5% in 26 weeks:

``` r

rate_of <- function(p) -log(1 - p) / 26
design <- list(n = 400, k = 1, accrual = 52, follow_up = 26,
               analysis_time = c(26, 52, 78), dist = "exponential",
               par_p = rate_of(0.05), par_d = rate_of(0.05))
entry <- (seq_len(400) - 0.5) / 400 * 52
planned <- vapply(design$analysis_time, function(s) {
  follow_up <- pmin(pmax(s - entry, 0), 26)
  sum((1 - exp(-rate_of(0.05) * follow_up)) / rate_of(0.05))
}, numeric(1))
plan <- maxsprt_boundary(exposure = planned, rate0 = rate_of(0.05))
plan
#> Smallest event count with a signal (MaxSPRT)
#> Critical value of the log likelihood ratio: 2.164
#> Probability of a signal at any planned analysis under rate0: 0.0403
#>    exposure y_crit      llr llr_below
#> 1  2556.110     11 2.622139  1.889092
#> 2  7624.999     24 2.254539  1.808509
#> 3 10137.777     30 2.163953  1.775343
```

``` r

scenarios <- list(null = list(par_d = rate_of(0.05)),
                  doubled = list(par_d = rate_of(0.10)),
                  tripled = list(par_d = rate_of(0.15)))
settings <- list(
  bppt = list(prior = c(1, 1 / rate_of(0.05)), crit = rate_of(0.05),
              likelihood = "poisson"),
  sprt = list(rate0 = rate_of(0.05),
              rate1 = (rate_of(0.05) + rate_of(0.10)) / 2,
              likelihood = "poisson"),
  maxsprt = list(rate0 = rate_of(0.05), llr_crit = attr(plan, "llr_crit"),
                 likelihood = "poisson"))
cmp <- compare_oc(400, design, scenarios,
                  models = c("BPPT", "SPRT", "MAXSPRT"), priors = settings,
                  cutoff = 0.95, seed = 1)
cmp
#> Proportion of 400 simulated trials per scenario with a signal (posterior probability > 0.95; rr0 = 1 for the models with a relative risk; seed 1)
#> SPRT and MAXSPRT: signal if the log likelihood ratio is at least its critical value
#>  scenario   model  look1  look2  look3   any
#>      null    BPPT 0.0250 0.0475 0.0425 0.070
#>      null    SPRT 0.0000 0.0050 0.0075 0.010
#>      null MAXSPRT 0.0125 0.0200 0.0200 0.035
#>   doubled    BPPT 0.2000 0.5475 0.6525 0.713
#>   doubled    SPRT 0.0300 0.2850 0.3925 0.422
#>   doubled MAXSPRT 0.1500 0.4100 0.5575 0.605
#>   tripled    BPPT 0.5425 0.9425 0.9750 0.975
#>   tripled    SPRT 0.1575 0.8425 0.9325 0.935
#>   tripled MAXSPRT 0.4650 0.9050 0.9675 0.968
```

``` r

plot(cmp)
```

![Proportion of trials with a signal in each
scenario](sprt_files/figure-html/sim-plot-1.png)

The Bayesian models of blindssd can be added to `models`, so that they
are compared with the two rules on the same simulated trials. `cutoff`
applies to the Bayesian models only. The rules have no posterior
probability, so `mean_prob` is `NA` in the results of
[`sim_oc()`](https://gosukehommaex.github.io/blindssd/reference/sim_oc.md).

For a single analysis with the same follow-up of all subjects,
`inst/validation/validate_sim_oc_exact.R` compares the simulated
proportions of trials with a signal with exact probabilities: 12 of the
12 items for the two rules are PASS.

## Reproduction of published results

- Yao et al. (2013, Table 1) give the boundary of the SPRT for blinded
  data with the pooled proportions 0.05 and 0.21, a type I error of 0.05
  and a power of 80%. `inst/reproduce/reproduce_Yao2013.R` reproduces
  all values (10 of 10 PASS).
- Ye et al. (2020, Tables 2, 3 and 6) give critical numbers of events of
  the SPRT and log likelihood ratios of the MaxSPRT
  (`inst/reproduce/reproduce_Ye2020.R`). The log likelihood ratios that
  are published as numbers are reproduced (8 of 8 PASS). With \\\beta =
  0.1\\ as stated in the article, 7 of the 9 critical numbers of the
  SPRT are reproduced, and with \\\beta = 0.2\\, 9 of 9. This does not
  show that the article used \\\beta = 0.2\\: all values are obtained
  when \\(1 - \beta) / \alpha\\ is between about 14.4 and 16.4. The
  critical values of the MaxSPRT are not reproduced: the article does
  not give their settings, so these 9 values are not judged (NOT
  JUDGED).
- Kulldorff and Silva (2017) give exact critical values of the MaxSPRT
  for Poisson data that are monitored continuously, up to an upper limit
  of the expected number of events. As a signal can occur only at the
  time of an event,
  [`maxsprt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/maxsprt_boundary.md)
  and
  [`bppt_oc()`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md)
  compute the same quantities from the exposures at which each count
  reaches the boundary. `inst/reproduce/reproduce_Kulldorff2017.R`
  compares critical values (Table 1, 123 values, largest difference
  5e-07), powers (Table 2, 115 values, 5e-04) and type I errors (Table
  4, 18 values, 5e-06): 256 of 256 PASS.
- The modified SPRT of Ball (2011, Table 5) is
  [`sprt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/sprt_boundary.md)
  with `llr_crit = log(2.7)`; see
  [`vignette("sequential")`](https://gosukehommaex.github.io/blindssd/articles/sequential.md).

## Accuracy

The boundaries and their operating characteristics are computed without
random numbers. `inst/validation/validate_sequential_python.R` compares
the counts, the log likelihood ratios, the critical values and the
probabilities with a second implementation in Python, which was written
by the author of blindssd with other numerical methods: 570 of the 570
items for the two rules are PASS.

The R package Sequential (Silva and Kulldorff) computes critical values
of the MaxSPRT for post-market surveillance, with the functions
[`Sequential::CV.Binomial()`](https://rdrr.io/pkg/Sequential/man/CV.Binomial.html)
and
[`Sequential::CV.Poisson()`](https://rdrr.io/pkg/Sequential/man/CV.Poisson.html).
`inst/validation/validate_maxsprt_package.R` compares them with
[`maxsprt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/maxsprt_boundary.md)
for 10 schedules of analyses: 26 of 26 items are PASS. All values
between two neighboring attainable LLRs give the same boundary.
Sequential returns the lower end of this interval (rounded up) and
blindssd the upper end, so the critical values differ, but the critical
counts and the type I errors agree.

## References

Ball, G. (2011). Continuous safety monitoring for randomized controlled
clinical trials with blinded treatment information. Part 4: One method.
*Contemporary Clinical Trials*, 32(Suppl. 1), S11–S17.
<https://doi.org/10.1016/j.cct.2011.05.008>

Kulldorff, M., Davis, R. L., Kolczak, M., Lewis, E., Lieu, T. and Platt,
R. (2011). A maximized sequential probability ratio test for drug and
vaccine safety surveillance. *Sequential Analysis*, 30(1), 58–78.
<https://doi.org/10.1080/07474946.2011.539924>

Kulldorff, M. and Silva, I. R. (2017). Continuous post-market sequential
safety surveillance with minimum events to signal. *REVSTAT Statistical
Journal*, 15(3), 373–394.

Wald, A. (1945). Sequential tests of statistical hypotheses. *The Annals
of Mathematical Statistics*, 16(2), 117–186.
<https://doi.org/10.1214/aoms/1177731118>

Yao, B., Zhu, L., Jiang, Q. and Xia, H. A. (2013). Safety monitoring in
clinical trials. *Pharmaceutics*, 5(1), 94–106.
<https://doi.org/10.3390/pharmaceutics5010094>

Ye, J., Wen, S., Schoenfelder, J. and Islam, S. (2020). Quantitative
safety monitoring in clinical trials: application of multiple
statistical methodologies for infrequent events. *Therapeutic Innovation
& Regulatory Science*, 54, 1175–1184.
<https://doi.org/10.1007/s43441-020-00142-2>
