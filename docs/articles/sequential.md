# BPPT and control charts: monitoring the pooled count

``` r

library(blindssd)
```

## Two methods for the pooled count

The other models of blindssd separate the two blinded arms through the
randomization ratio and an informative prior of the control parameter,
and they test a ratio or a difference of the arms. The methods of this
article use only the pooled data: they ask whether the pooled event
proportion or rate, or the total event count, is higher than expected
from historical data of the control treatment. A signal does not tell
whether the study drug causes the excess, or whether the event is more
frequent than expected in both arms; it calls for a closer look at the
data (Ball, 2011; Gould, 2016).

- The Bayesian posterior probability threshold (BPPT) method of
  Ball (2011) and Ye et al. (2020) updates a Beta prior of the pooled
  proportion \\\theta\\ (or a Gamma prior of the pooled rate) with the
  pooled count and signals when \\P(\theta \> \theta_c \mid x_n) \> P\\
  for a critical value \\\theta_c\\ from historical data. Ball (2011)
  applies the rule continuously, after every pair of subjects, from a
  minimum sample size \\m\\ on:
  [`bppt_post()`](https://gosukehommaex.github.io/blindssd/reference/bppt_post.md),
  [`bppt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/bppt_boundary.md)
  and
  [`bppt_oc()`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md).
- The control charts of Gould (2016) compare the total count with the
  quantiles of its prior predictive distribution, which follows from
  Beta (or Gamma) priors of the control and study drug parameters:
  [`count_chart()`](https://gosukehommaex.github.io/blindssd/reference/count_chart.md),
  with the priors from
  [`elicit_prior()`](https://gosukehommaex.github.io/blindssd/reference/elicit_prior.md)
  and
  [`rr_prior()`](https://gosukehommaex.github.io/blindssd/reference/rr_prior.md).

## BPPT

With \\y\\ of \\n\\ subjects with the event and the prior \\\theta \sim
\mathrm{Beta}(a, b)\\, the posterior is \\\mathrm{Beta}(a + y, b + n -
y)\\, so the posterior probability needs no integration. Ye et
al. (2020, Tables 2 and 3) monitor myocardial infarctions against the
background proportion 0.0022 and the background rate 0.0045 per
patient-year:

``` r

fit_mi <- bppt_post(y = 1, n = 256, prior = c(1, 1), crit = 0.0022,
                    cutoff = 0.8)
fit_mi
#> Model: BPPT 
#> Tested quantity: proportion theta of subjects with the event, pooled over the arms
#> P(theta > 0.0022 | data) = 0.8895
#> Signal (posterior probability > 0.8): yes
#> Posterior of theta: mean 0.007752, median 0.006522, 95% interval (0.0009438, 0.02149)
bppt_post(y = 1, exposure = 12.59, prior = c(0.001, 0.001), crit = 0.0045,
          cutoff = 0.8)
#> Model: BPPT 
#> Tested quantity: event rate lambda, pooled over the arms
#> P(lambda > 0.0045 | data) = 0.9451
#> Signal (posterior probability > 0.8): yes
#> Posterior of lambda: mean 0.0795, median 0.05513, 95% interval (0.002019, 0.2931)
```

The plot method draws the posterior density of the pooled proportion
with the critical value (solid line), the posterior probability above it
(shaded) and the 95% credible interval (dashed lines):

``` r

plot(fit_mi)
```

![Posterior density of the pooled
proportion](sequential_files/figure-html/post-plot-1.png)

The posterior probability increases with the count, so the rule is a
boundary on the count: a signal when at least \\y\_\mathrm{crit}(n)\\ of
the \\n\\ subjects had the event. In the design of Ball (2011, Table 1),
the critical rate is 0.10, the prior is \\\mathrm{Beta}(2, 18)\\ (mean
0.10 and \\a + b = m = 20\\), and the rule \\P(\theta \> 0.10 \mid x_n)
\> 0.8\\ is checked for \\n = 20, 22, \ldots, 198\\:

``` r

b <- bppt_boundary(n = seq(20, 198, by = 2), prior = c(2, 18), crit = 0.10,
                   cutoff = 0.8)
b[b$n %in% c(20, 50, 100, 150, 198), ]
#> Smallest event count with a signal (BPPT)
#>      n y_crit      prob prob_below
#> 1   20      4 0.8097408  0.6496064
#> 16  50      8 0.8516268  0.7497865
#> 41 100     14 0.8632447  0.7911110
#> 66 150     19 0.8236403  0.7535690
#> 90 198     24 0.8074069  0.7426870
```

The plot method draws the boundary as a step function with a point at
each analysis; a count on or above the line gives a signal (with
`scale = "proportion"`, the count is divided by the number of subjects):

``` r

plot(b)
```

![Smallest count that gives a
signal](sequential_files/figure-html/boundary-plot-1.png)

## Exact operating characteristics

Ball (2011) estimated the probability of a signal and the quartiles of
the sample size at the first signal from 10,000 simulated trials.
[`bppt_oc()`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md)
computes them exactly: the distribution of the count among the trials
without a signal so far is carried from one analysis to the next by
adding the binomial counts of the new subjects of each arm, and the part
at or above the boundary is removed at each analysis. Trials without a
signal count as 200 subjects (`n_max`):

``` r

oc <- bppt_oc(b, rate_c = 0.10, rate_d = c(0.06, 0.10, 0.14, 0.18),
              n_max = 200)
oc
#> Operating characteristics of monitoring the pooled count (90 analyses)
#>  rate_c rate_d rate_pooled   prob expected q0.25 q0.5 q0.75
#>     0.1   0.06        0.08 0.1954   170.64   200  200   200
#>     0.1   0.10        0.10 0.4515   137.10    46  200   200
#>     0.1   0.14        0.12 0.7305    98.99    26   72   200
#>     0.1   0.18        0.14 0.9095    67.83    20   42    94
```

The plot method draws the probability of a signal at or before each
analysis:

``` r

plot(oc)
```

![Probability of a signal so
far](sequential_files/figure-html/oc-plot-1.png)

The element `by_look` gives the probability of the first signal at each
analysis. The boundary can come from any rule on the pooled count: from
[`signal_count()`](https://gosukehommaex.github.io/blindssd/reference/signal_count.md)
for the models of Ball and Schnell (2016) and Gould and Wang (2017), or
from the frequentist rules that Ye et al. (2020) compare with BPPT: the
sequential probability ratio test (SPRT,
[`sprt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/sprt_boundary.md))
and the maximized SPRT (MaxSPRT,
[`maxsprt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/maxsprt_boundary.md)).
[`vignette("sprt")`](https://gosukehommaex.github.io/blindssd/articles/sprt.md)
describes these rules and compares them with BPPT.

## Reproduction of Ball (2011) and Ye et al. (2020)

`inst/reproduce/reproduce_Ball2011.R` compares the exact values of
[`bppt_oc()`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md)
with the 60 proportions with a signal and the 180 quartiles of the
sample size at the first signal of Tables 1 to 5 (Table 5 is the
modified SPRT, with the boundary of
[`sprt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/sprt_boundary.md)),
allowing for the Monte Carlo error of 10,000 simulated trials: 60 and
180 PASS. The analyses are at \\n = m, m + 2, \ldots, 198\\, because the
rule of the article applies for \\m \le n \< 200\\. For Table 1:

| scenario                         | published | exact | judgement |
|:---------------------------------|----------:|------:|:----------|
| standard 0.08, experimental 0.06 |      11.1 |  11.3 | PASS      |
| standard 0.10, experimental 0.06 |      19.1 |  19.5 | PASS      |
| standard 0.12, experimental 0.06 |      30.5 |  30.9 | PASS      |
| standard 0.08, experimental 0.10 |      30.8 |  31.2 | PASS      |
| standard 0.10, experimental 0.10 |      44.9 |  45.2 | PASS      |
| standard 0.12, experimental 0.10 |      58.6 |  59.8 | PASS      |
| standard 0.08, experimental 0.14 |      59.2 |  59.7 | PASS      |
| standard 0.10, experimental 0.14 |      73.0 |  73.1 | PASS      |
| standard 0.12, experimental 0.14 |      83.0 |  83.6 | PASS      |
| standard 0.08, experimental 0.18 |      83.5 |  83.7 | PASS      |
| standard 0.10, experimental 0.18 |      91.1 |  91.0 | PASS      |
| standard 0.12, experimental 0.18 |      95.2 |  95.4 | PASS      |

`inst/reproduce/reproduce_Ye2020.R` compares the posterior probabilities
of Tables 2, 3 and 6. The Poisson values are reproduced with the prior
\\\mathrm{Gamma}(0.001, 0.001)\\ of the footnotes (9 of 9 PASS). The
binomial values are reproduced within 0.01 by the uniform prior
\\\mathrm{Beta}(1, 1)\\ (9 of 9 PASS), but not by the prior
\\\mathrm{Beta}(0.1, 0.1)\\ of the footnotes (9 EXPLAINED). Over a grid
of Beta priors, the smallest largest difference from the nine published
values is 0.008. The values of the SPRT and the MaxSPRT in these tables
are described in
[`vignette("sprt")`](https://gosukehommaex.github.io/blindssd/articles/sprt.md).

## Control charts

Gould (2016, Section 4) plans the monitoring of a trial of about 2000
subjects with equal allocation. For Event 1, the expected control rate
is 13%, with prior probability 0.85 that it is between 10% and 15%:

``` r

elicit_prior(c(0.10, 0.15), 0.85, "beta", mean = 0.13)
#>    shape1    shape2 
#>  51.80952 346.72524
```

The article rounds this to \\\mathrm{Beta}(52, 348)\\. The study drug
prior is the control prior (approach 1), a prior with the same mean and
twice its interquartile range (approach 2), or a prior with given
probabilities of the ratio \\R = p_d / p_c\\, here \\P(R \< 2) = 0.5\\
and \\P(R \> 4) = 0.1\\ (approach 3):

``` r

pc <- c(52, 348)
p2 <- rr_prior(pc, method = "iqr")
p3 <- rr_prior(pc, method = "ratio")
rbind(approach2 = p2$prior_d, approach3 = p3$prior_d)
#>              shape1    shape2
#> approach2 12.849953 85.995841
#> approach3  1.937787  4.956309
rr_cdf(c(1, 2, 4), p3$prior_d, pc)
#> [1] 0.1893637 0.5000000 0.9000000
```

[`count_chart()`](https://gosukehommaex.github.io/blindssd/reference/count_chart.md)
gives the quantiles of the total count \\S\\, the sum of beta-binomial
counts of the two arms (Gould, 2016, expression 1):

``` r

n <- seq(200, 2000, by = 200)
charts <- lapply(list(pc, p2$prior_d, p3$prior_d), function(pd) {
  count_chart(n, prior_c = pc, prior_d = pd)
})
charts[[1]]
#> Control chart of the total event count (binomial likelihood)
#>       n mean q0.5 q0.95
#> 1   200   26   26    35
#> 2   400   52   52    66
#> 3   600   78   78    96
#> 4   800  104  104   127
#> 5  1000  130  130   157
#> 6  1200  156  156   187
#> 7  1400  182  181   217
#> 8  1600  208  207   247
#> 9  1800  234  233   277
#> 10 2000  260  259   307
```

The plot method draws the median and the upper quantile of one chart,
divided by the number of subjects:

``` r

plot(charts[[1]])
```

![Control chart of approach
1](sequential_files/figure-html/chart-method-1.png)

The three approaches in one figure:

``` r

quant <- c("median", "95% quantile")
d <- do.call(rbind, lapply(1:3, function(j) {
  data.frame(n = n, approach = paste("approach", j),
             quantile = factor(rep(quant, each = length(n)), levels = quant),
             y = c(charts[[j]][["q0.5"]], charts[[j]][["q0.95"]]) / n)
}))
ggplot2::ggplot(d, ggplot2::aes(n, y, colour = approach,
                                linetype = quantile)) +
  ggplot2::geom_line() +
  ggplot2::scale_colour_manual(values = c("#000000", "#E69F00",
                                          "#56B4E9")) +
  ggplot2::labs(x = "Number of subjects", y = "Total event count / N",
                colour = NULL, linetype = NULL) +
  ggplot2::theme_bw() +
  ggplot2::theme(legend.position = "bottom")
```

![Control charts of three
approaches](sequential_files/figure-html/chart-plot-1.png)

The solid lines are the medians and the dashed lines the 95% upper
quantiles. A count above the upper quantile suggests more events than
the priors anticipate. The chance of such a count under true event
probabilities follows from
[`count_oc()`](https://gosukehommaex.github.io/blindssd/reference/count_oc.md)
with \\y\_\mathrm{crit} = q\_{0.95} + 1\\ for one analysis, and from
[`bppt_oc()`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md)
for an analysis at each sample size of the chart:

``` r

ch <- charts[[2]]
bound <- data.frame(n = ch$n, y_crit = ch[["q0.95"]] + 1)
count_oc(bound$y_crit[10], 2000, rate_c = 0.13,
         rate_d = 0.13 * c(1, 2, 4))
#> [1] 2.894955e-06 9.997370e-01 1.000000e+00
oc_chart <- bppt_oc(bound, rate_c = 0.13, rate_d = 0.13 * c(1, 2, 4))
oc_chart
#> Operating characteristics of monitoring the pooled count (10 analyses)
#>  rate_c rate_d rate_pooled    prob expected q0.25 q0.5 q0.75
#>    0.13   0.13       0.130 0.02126   1962.9  2000 2000  2000
#>    0.13   0.26       0.195 0.99991    303.1   200  200   400
#>    0.13   0.52       0.325 1.00000    200.0   200  200   200
```

``` r

plot(oc_chart)
```

![Probability of a count above the upper quantile so
far](sequential_files/figure-html/chart-oc-plot-1.png)

`inst/reproduce/reproduce_Gould2016.R` compares the 32 judged prior
quantities of Section 4 (the control priors, the priors of approach 2,
and the prior probabilities of the ratio under the priors of approach
3): 20 PASS and 12 EXPLAINED. The binomial prior \\\mathrm{Beta}(11,
539)\\ of approach 2 for Event 2 has an interquartile range 1.86 times
that of the control prior, not twice; the corresponding Poisson prior of
the article agrees with doubling. The binomial prior
\\\mathrm{Beta}(2.5, 5.14)\\ of approach 3 for Event 1 gives \\P(R \< 2)
=\\ 0.379, whereas \\\mathrm{Beta}(2.05, 5.14)\\ gives 0.488 and \\P(R
\> 4) =\\ 0.100.

## Simulation with `sim_oc()` and `compare_oc()`

[`sim_oc()`](https://gosukehommaex.github.io/blindssd/reference/sim_oc.md)
and
[`compare_oc()`](https://gosukehommaex.github.io/blindssd/reference/compare_oc.md)
also apply the models of the pooled count to simulated trials:
`"BINBETA"`
([`binbeta_post()`](https://gosukehommaex.github.io/blindssd/reference/binbeta_post.md)),
`"CANARY"`
([`canary_post()`](https://gosukehommaex.github.io/blindssd/reference/canary_post.md))
and `"BPPT"`
([`bppt_post()`](https://gosukehommaex.github.io/blindssd/reference/bppt_post.md)),
with the number of subjects with the event and the number of enrolled
subjects at each analysis. They can then be compared with each other and
with the models of subject-level data on the same trials. In the
following design, 200 subjects are randomized 2:1 and followed up for 52
weeks, with one analysis at week 52; the event probability is 0.05 on
placebo and 0.05, 0.10 or 0.15 on the study drug:

``` r

rate_of <- function(p) -log(1 - p) / 52
design <- list(n = 200, k = 2, accrual = 0, follow_up = 52,
               analysis_time = 52, dist = "exponential",
               par_p = rate_of(0.05), par_d = rate_of(0.05))
scenarios <- list(null = list(par_d = rate_of(0.05)),
                  doubled = list(par_d = rate_of(0.10)),
                  tripled = list(par_d = rate_of(0.15)))
cmp <- compare_oc(1000, design, scenarios,
                  models = c("BINBETA", "CANARY", "BPPT"),
                  priors = list(binbeta = list(prior_c = c(5, 95),
                                               prior_d = c(1, 1)),
                                canary = list(prior_c = c(5, 95)),
                                bppt = list(prior = c(1, 19), crit = 0.05)),
                  cutoff = 0.9, seed = 1)
cmp
#> Proportion of 1000 simulated trials per scenario with a signal (posterior probability > 0.9; rr0 = 1 for the models with a relative risk; seed 1)
#>  scenario   model look1   any
#>      null BINBETA 0.032 0.032
#>      null  CANARY 0.000 0.000
#>      null    BPPT 0.081 0.081
#>   doubled BINBETA 0.518 0.518
#>   doubled  CANARY 0.067 0.067
#>   doubled    BPPT 0.701 0.701
#>   tripled BINBETA 0.947 0.947
#>   tripled  CANARY 0.557 0.557
#>   tripled    BPPT 0.981 0.981
```

The plot method draws the proportion of trials with a signal in each
scenario:

``` r

plot(cmp)
```

![Proportion of trials with a signal in each
scenario](sequential_files/figure-html/compare-plot-1.png)

The fit of these models depends only on the count and the number of
subjects, so each count is fitted once in a simulation. When all
subjects are followed up for the same time before a single analysis, as
here, the count is the sum of two binomial counts, and
[`count_oc()`](https://gosukehommaex.github.io/blindssd/reference/count_oc.md)
gives the exact probability of a signal with the critical counts of
[`signal_count()`](https://gosukehommaex.github.io/blindssd/reference/signal_count.md)
and
[`bppt_boundary()`](https://gosukehommaex.github.io/blindssd/reference/bppt_boundary.md).
`inst/validation/validate_sim_oc_exact.R` compares these probabilities
with 4,000 simulated trials per scenario of this design:

| Scenario | Model   |  Exact | Simulation |
|:---------|:--------|-------:|-----------:|
| null     | BINBETA | 0.0238 |     0.0220 |
| null     | CANARY  | 0.0002 |     0.0005 |
| null     | BPPT    | 0.0781 |     0.0722 |
| doubled  | BINBETA | 0.5012 |     0.4998 |
| doubled  | CANARY  | 0.0712 |     0.0745 |
| doubled  | BPPT    | 0.7010 |     0.6975 |
| tripled  | BINBETA | 0.9404 |     0.9417 |
| tripled  | CANARY  | 0.5602 |     0.5603 |
| tripled  | BPPT    | 0.9802 |     0.9805 |

In all 9 combinations of scenario and model, the signal of every
simulated trial agrees with the rule that the count is at least the
critical count (0 differences), and 9 of the 9 proportions agree with
the exact probabilities within four Monte Carlo standard errors. With
staggered entry or several analyses, the proportion of subjects with the
event depends on the follow-up times, which these models do not use, and
the operating characteristics are obtained by simulation only. The SPRT
and the MaxSPRT can be added to such a comparison as the models `"SPRT"`
and `"MAXSPRT"`
([`vignette("sprt")`](https://gosukehommaex.github.io/blindssd/articles/sprt.md)).

## Accuracy

The posterior probabilities and boundaries of BPPT are closed forms, the
operating characteristics and the control charts are exact finite sums,
and
[`rr_cdf()`](https://gosukehommaex.github.io/blindssd/reference/rr_cdf.md)
integrates one dimension numerically. Against a second implementation in
Python, which was written by the author of blindssd with other numerical
methods (`inst/validation/validate_sequential_python.R`), 751 of the 751
compared values are PASS, with tolerance 1e-10 for the probabilities and
equal counts.

## References

Ball, G. (2011). Continuous safety monitoring for randomized controlled
clinical trials with blinded treatment information. Part 4: One method.
*Contemporary Clinical Trials*, 32(Suppl. 1), S11–S17.
<https://doi.org/10.1016/j.cct.2011.05.008>

Ball, G. and Schnell, P. M. (2016). Blinded safety signal monitoring for
the FDA IND reporting final rule. In J. Lin et al. (eds.), *Statistical
Applications from Clinical Trials and Personalized Medicine to Finance
and Business Analytics*, ICSA Book Series in Statistics, 201–209.
Springer, Cham. <https://doi.org/10.1007/978-3-319-42568-9_17>

Gould, A. L. (2016). Control charts for monitoring accumulating adverse
event count frequencies from single and multiple blinded trials.
*Statistics in Medicine*, 35(30), 5561–5578.
<https://doi.org/10.1002/sim.7073>

Gould, A. L. and Wang, W. B. (2017). Monitoring potential adverse event
rate differences using data from blinded trials: the canary in the coal
mine. *Statistics in Medicine*, 36(1), 92–104.
<https://doi.org/10.1002/sim.7129>

Ye, J., Wen, S., Schoenfelder, J. and Islam, S. (2020). Quantitative
safety monitoring in clinical trials: application of multiple
statistical methodologies for infrequent events. *Therapeutic Innovation
& Regulatory Science*, 54, 1175–1184.
<https://doi.org/10.1007/s43441-020-00142-2>
