# BINBETA and MULTIBIN: blinded binomial models

``` r

library(blindssd)
```

## One study: Ball and Schnell (2016)

With \\N\\ enrolled subjects of whom \\Z\\ had the event, the number on
control is \\M_c \sim \mathrm{Binomial}(N, 1 / (k + 1))\\, the numbers
with the event are \\Y_c \sim \mathrm{Binomial}(M_c, \theta_c)\\ and
\\Y_d \sim \mathrm{Binomial}(N - M_c, \theta_d)\\, \\Z = Y_c + Y_d\\,
and the proportions have Beta priors. Summing over \\M_c\\ gives \\Z
\sim \mathrm{Binomial}(N, (\theta_c + k \theta_d) / (k + 1))\\, so the
posterior of \\(\theta_c, \theta_d)\\ is two-dimensional.
[`binbeta_post()`](https://gosukehommaex.github.io/blindssd/reference/binbeta_post.md)
integrates it numerically; Ball and Schnell (2016) raise a signal when
the posterior probability that \\\theta_d\\ exceeds the maximum
acceptable proportion is larger than a threshold.

``` r

fit <- binbeta_post(y = 40, n = 300, k = 1, prior_c = c(31, 271),
                    prior_d = c(1, 1), p0 = 0.15, cutoff = 0.8)
fit
#> Model: BINBETA 
#> Tested quantity: proportion theta_d of study drug
#> P(theta_d > 0.15 | data) = 0.6615
#> Signal (posterior probability > 0.8): no
#> Integration error estimate of this probability: 3.8e-10
#> Posterior of rr: mean 1.724, median 1.652, 95% interval (0.7135, 3.151)
#> Posterior of theta_d: mean 0.1689, median 0.1677, 95% interval (0.08793, 0.2566)
```

The plot method draws the posterior density of the tested quantity, here
\\\theta_d\\, with the critical value `p0` (solid line), the posterior
probability above it (shaded) and the 95% credible interval (dashed
lines):

``` r

plot(fit)
```

![Posterior density of the study drug
proportion](binbeta_files/figure-html/binbeta-plot-1.png)

Before the trial, the largest acceptable number of subjects with the
event can be computed for each number of enrolled subjects (Figure 1 of
Ball and Schnell, 2016);
[`signal_count()`](https://gosukehommaex.github.io/blindssd/reference/signal_count.md)
returns the smallest number with a signal, which is one more than the
largest acceptable number.

``` r

b <- signal_count(n = c(50, 100, 200, 300), method = "binbeta",
                  prior_c = c(31, 271), prior_d = c(1, 1), p0 = 0.15,
                  cutoff = 0.8)
b
#> Smallest event count with a signal (BINBETA)
#>     n y_crit      prob prob_below
#> 1  50      8 0.8091985  0.6895111
#> 2 100     16 0.8599635  0.7912753
#> 3 200     30 0.8455281  0.7965627
#> 4 300     43 0.8087599  0.7649654
```

The plot method draws the boundary as a step function with a point at
each number of subjects, here as the proportion of subjects with the
event (`scale = "proportion"`); a count on or above the line gives a
signal:

``` r

plot(b, scale = "proportion")
```

![Smallest proportion of subjects with the event that gives a
signal](binbeta_files/figure-html/boundary-plot-1.png)

The binomial expansion of the likelihood makes the posterior a finite
mixture of products of Beta distributions, which gives exact values. The
largest absolute difference of the 56 compared quantities from these
exact values (`inst/validation/validate_methods_python.R`, relative
tolerance 1e-5) is 8.2e-06.

## Several studies: Goren et al. (2020)

For several blinded studies, Goren et al. (2020) assume \\Y_s \sim
\mathrm{Binomial}(N_s, \theta_s (1 - r_s + r_s \delta))\\ with
study-specific control probabilities \\\theta_s \sim \mathrm{Beta}(a_s,
b_s)\\, a common rate ratio with \\\log \delta \sim N(m, v^2)\\, and
\\\theta_s \le 1 / \delta\\. Given \\\delta\\, each \\\theta_s\\ is
integrated out separately, so the posterior of \\\delta\\ is
one-dimensional and
[`multibin_post()`](https://gosukehommaex.github.io/blindssd/reference/multibin_post.md)
integrates it without MCMC.

The real data of Goren et al. (2020, Table 3) are eight studies; the
homogeneous control prior is from 20 events among 1687 control patients
of a previous trial.

``` r

y <- c(8, 4, 5, 6, 20, 2, 7, 39)
n <- c(354, 305, 307, 582, 244, 68, 307, 1612)
k <- c(2, 2, 1, 1, 2, 1, 2, 1)
fit <- multibin_post(y, n, k = k, prior_c = c(20, 1667), rr0 = 2)
fit
#> Model: MULTIBIN 
#> Tested quantity: rate ratio delta common to the studies
#> P(delta > 2 | data) = 0.9828
#> Signal (posterior probability > 0.95): yes
#> Integration error estimate of this probability: 4e-12
#> Posterior of delta: median 2.951, 95% interval (2.061, 4.093)
```

``` r

plot(fit)
```

![Posterior density of the common rate
ratio](binbeta_files/figure-html/multibin-plot-1.png)

`inst/reproduce/reproduce_Goren2020.R` compares the posterior
probabilities of Table 4 (homogeneous and heterogeneous priors, all
studies and without study 5), which the authors computed by Hamiltonian
Monte Carlo:

| quantity | published | blindssd | tolerance | judgement |
|:---|---:|---:|---:|:---|
| P(delta \> 1), full analysis, homogeneous priors | 1.000 | 1.000 | 0.0020 | PASS |
| P(delta \> 2), full analysis, homogeneous priors | 0.984 | 0.983 | 0.0035 | PASS |
| P(delta \> 3), full analysis, homogeneous priors | 0.462 | 0.462 | 0.0125 | PASS |
| P(delta \> 1), full analysis, heterogeneous priors | 1.000 | 1.000 | 0.0020 | PASS |
| P(delta \> 2), full analysis, heterogeneous priors | 0.836 | 0.839 | 0.0095 | PASS |
| P(delta \> 3), full analysis, heterogeneous priors | 0.158 | 0.158 | 0.0095 | PASS |
| P(delta \> 1), sensitivity analysis, homogeneous priors | 0.998 | 0.998 | 0.0020 | PASS |
| P(delta \> 2), sensitivity analysis, homogeneous priors | 0.561 | 0.563 | 0.0125 | PASS |
| P(delta \> 3), sensitivity analysis, homogeneous priors | 0.034 | 0.035 | 0.0035 | PASS |
| P(delta \> 1), sensitivity analysis, heterogeneous priors | 0.994 | 0.995 | 0.0035 | PASS |
| P(delta \> 2), sensitivity analysis, heterogeneous priors | 0.486 | 0.485 | 0.0125 | PASS |
| P(delta \> 3), sensitivity analysis, heterogeneous priors | 0.031 | 0.031 | 0.0035 | PASS |

The coverage of the 95% credible intervals in the simulation of Table 2
(`inst/reproduce/reproduce_Goren2020_simulation.R`) gives 120 PASS, 0
EXPLAINED and 0 FAIL items.

Against nested quadrature in Python, the largest absolute difference of
the 65 compared quantities is 6.0e-04. They include the unblinded
studies and the weights of the next section.

## Blinded and unblinded studies: Lin et al. (2020)

During the development of a drug, some studies are completed and
unblinded while others are ongoing and blinded. Lin et al. (2020)
combine both. An unblinded study \\u\\ has the numbers of subjects with
the event by group, \\Y\_{cu} \sim \mathrm{Binomial}(N\_{cu},
\theta_u)\\ with control and \\Y\_{du} \sim \mathrm{Binomial}(N\_{du},
\theta_u \delta)\\ with study drug, with \\\theta_u \sim
\mathrm{Beta}(1, 1)\\. The blinded studies follow the model of the
previous section, and the rate ratio \\\delta\\ is common to all
studies. A weight \\\omega\\ between 0 and 1 reduces the influence of
the blinded studies, which depend on an informative prior: \\p(\delta
\mid \mathrm{data}) \propto p(\delta) \Big\\\prod_s
L_s(\delta)\Big\\^{\omega} \prod_u L_u(\delta),\\ where \\L_s\\ and
\\L_u\\ are the likelihoods of \\\delta\\ after integration over the
control probability of each study.

In the first example of the article, three studies are unblinded and
four are blinded. They have the same counts as seven of the eight
studies above. The article states the control prior Beta(8, 492) for the
blinded studies, but its figures agree with Beta(7, 493), which is used
here (see below).

``` r

unblinded <- data.frame(y_c = c(0, 1, 4), n_c = c(118, 102, 80),
                        y_d = c(8, 3, 16), n_d = c(236, 203, 164))
y <- c(5, 6, 2, 7)
n <- c(307, 582, 68, 307)
k <- c(1, 1, 1, 2)
multibin_post(y, n, k = k, prior_c = c(7, 493), unblinded = unblinded,
              weight = 0.5)
#> Model: MULTIBIN 
#> Tested quantity: rate ratio delta common to the studies
#> Studies: 3 unblinded, 4 blinded with weight 0.5
#> P(delta > 1 | data) = 0.9292
#> Signal (posterior probability > 0.95): no
#> Integration error estimate of this probability: 5.1e-11
#> Posterior of delta: median 1.613, 95% interval (0.8541, 3.112)
```

The blinded and the unblinded studies can also be analyzed separately,
to see whether they agree:

``` r

rbind(unblinded = summary(multibin_post(unblinded = unblinded)),
      blinded = summary(multibin_post(y, n, k = k, prior_c = c(7, 493)))
      )[, c("prob", "rr_median", "rr_lower", "rr_upper")]
#>                prob rr_median  rr_lower rr_upper
#> unblinded 0.9260652  1.724836 0.8333310 4.033849
#> blinded   0.6708136  1.278244 0.2170039 3.044888
```

The article examines the influence of the weight with several values.
Here, the interval becomes narrower as the weight increases, and the
estimate changes little:

``` r

library(ggplot2)
```

``` r

w <- c(0, 0.2, 0.5, 0.8, 1)
tab <- do.call(rbind, lapply(w, function(v) {
  summary(multibin_post(y, n, k = k, prior_c = c(7, 493),
                        unblinded = unblinded, weight = v))
}))
ggplot(cbind(tab, weight = w),
       aes(x = rr_median, xmin = rr_lower, xmax = rr_upper,
           y = factor(weight))) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  geom_pointrange() +
  scale_x_log10() +
  labs(x = expression(delta), y = "Weight of the blinded studies") +
  theme_bw()
```

![Posterior median and 95 percent interval of the common rate ratio for
five weights of the blinded
studies](binbeta_files/figure-html/lin-weights-1.png)

### Points to consider

- **Prior of the control probability of the unblinded studies.** The
  article uses Beta(1, 1) to minimize the influence of the prior. For
  rare events the influence is not small, because this prior acts like
  one additional control subject with the event and one without in each
  study. In the example, the unblinded studies have 5 events with
  control, and the posterior probability is above or below the threshold
  0.95 depending on the prior:

``` r

shape <- c(0.5, 1, 2)
prior_u <- do.call(rbind, lapply(shape, function(a) {
  summary(multibin_post(unblinded = unblinded, prior_c_unblinded = c(a, a)))
}))
data.frame(prior = sprintf("Beta(%g, %g)", shape, shape),
           prior_u[, c("prob", "signal", "rr_median", "rr_lower",
                       "rr_upper")])
#>            prior      prob signal rr_median  rr_lower rr_upper
#> 1 Beta(0.5, 0.5) 0.9687488   TRUE  2.108007 0.9643628 5.416413
#> 2     Beta(1, 1) 0.9260652  FALSE  1.724836 0.8333310 4.033849
#> 3     Beta(2, 2) 0.7622140  FALSE  1.277280 0.6632094 2.652011
```

- **Common rate ratio.** The model assumes the same \\\delta\\ in all
  studies. A clear difference between the separate analyses is a reason
  to look for its cause instead of combining the studies.
- **Weight.** The weight should be fixed before the data are seen. The
  article gives no rule for its choice.
- **Blinding.** Only studies that were unblinded according to their
  protocols belong in `unblinded`.

### Definition of the weight

The article defines the weight in two ways. Its formula raises the
product of the likelihood of the blinded studies and the prior density
of their control probabilities to the power \\\omega\\, and its text
raises only the likelihood. Neither definition reproduces the figures of
the article. `inst/validation/python/ref_lin2020_weight.py` compares
these and two other readings with the published values (within the
tolerance of the reproduction script, three Monte Carlo standard errors
of 4000 draws plus rounding; w is the weight \\\omega\\):

| Reading | Figure 3 | Figure 5 (event AA) |
|:---|:---|:---|
| power w of the likelihood of delta after integration ([`multibin_post()`](https://gosukehommaex.github.io/blindssd/reference/multibin_post.md)) | 20 of 20 | 15 of 15 |
| power w of the likelihood, prior Beta(w a, w b) | 20 of 20 | 15 of 15 |
| power w of the likelihood, prior Beta(a, b) | 16 of 20 | 11 of 15 |
| power w of the likelihood and of the prior density | 12 of 20 | 13 of 15 |

The first two readings agree with all published values, so the article
does not distinguish them.
[`multibin_post()`](https://gosukehommaex.github.io/blindssd/reference/multibin_post.md)
uses the first one, because its result tends to that of the unblinded
studies alone when the weight tends to 0. The second one does not do
this when events are frequent: in a constructed example with a control
probability of 0.4, \\P(\delta \> 1)\\ is 0.61 without the blinded
studies, and with the weight 0.01 it is 0.61 with the first and 0.48
with the second reading.

### Reproduction of the published results

`inst/reproduce/reproduce_Lin2020.R` compares the posterior means,
medians, intervals and probabilities of Figures 2 to 5 with
[`multibin_post()`](https://gosukehommaex.github.io/blindssd/reference/multibin_post.md):

| Results                              | PASS | EXPLAINED | FAIL | NOT JUDGED |
|:-------------------------------------|-----:|----------:|-----:|-----------:|
| Figure 1                             |    0 |         0 |    0 |          3 |
| Figure 2 with the prior Beta(7, 493) |   16 |         0 |    0 |          0 |
| Figure 2 with the prior Beta(8, 492) |    3 |        13 |    0 |          0 |
| Figure 3                             |   20 |         0 |    0 |          0 |
| Figure 4                             |   12 |         0 |    0 |          0 |
| Figure 5                             |   15 |         0 |    0 |          0 |

The article does not report all settings. The following ones were chosen
because they give the published values; they are inferred, not known:

- The article states the control prior Beta(8, 492) for the blinded
  studies. With it, 13 of the 16 values of Figure 2 are not reproduced.
  With Beta(7, 493), all values of Figures 2 and 3 are.
- The prior of \\\log \delta\\, which the article leaves open, is the
  \\N(0, 5^2)\\ of Goren et al. (2020).
- The point estimates are posterior means in Figures 2 and 3 and
  posterior medians in Figures 4 and 5.

The relative risks of the single studies in Figure 1 are not judged,
because the article does not state how they were computed. The values of
Figure 4 were read from the figure.

## Comparison with MCMC

| model | quantity | MCMC | blindssd | judgement |
|:---|:---|---:|---:|:---|
| BINBETA | P(theta_d \> 0.15 \| data) | 0.6608 | 0.6615 | PASS |
| BINBETA | P(rr \> 1 \| data) | 0.8965 | 0.8969 | PASS |
| BINBETA | MCMC proportion below the blindssd posterior median | 0.5000 | 0.5015 | PASS |
| MULTIBIN | P(delta \> 1 \| data) | 0.7656 | 0.7692 | PASS |
| MULTIBIN | posterior mean of log(delta) | 0.3546 | 0.3694 | PASS |
| MULTIBIN | MCMC proportion below the blindssd posterior median | 0.5000 | 0.4994 | PASS |
| MULTIBIN | P(delta \> 1 \| data), unblinded studies | 0.9265 | 0.9261 | PASS |
| MULTIBIN | posterior mean of log(delta), unblinded studies | 0.5615 | 0.5610 | PASS |
| MULTIBIN | MCMC proportion below the blindssd posterior median, unblinded studies | 0.5000 | 0.5022 | PASS |
| MULTIBIN | P(delta \> 1 \| data), blinded and unblinded studies | 0.9361 | 0.9360 | PASS |
| MULTIBIN | posterior mean of log(delta), blinded and unblinded studies | 0.4457 | 0.4455 | PASS |
| MULTIBIN | MCMC proportion below the blindssd posterior median, blinded and unblinded studies | 0.5000 | 0.5001 | PASS |

The JAGS models are in `inst/validation/validate_jags_methods.R`; for
BINBETA, the number on control and the numbers with the event in each
arm are latent variables.

## References

Ball, G. and Schnell, P. M. (2016). Blinded safety signal monitoring for
the FDA IND reporting final rule. In J. Lin et al. (eds.), *Statistical
Applications from Clinical Trials and Personalized Medicine to Finance
and Business Analytics*, ICSA Book Series in Statistics, 201–209.
Springer, Cham. <https://doi.org/10.1007/978-3-319-42568-9_17>

Goren, E., Lin, L.-A., Blaustein, R. O. and Ball, G. (2020). Bayesian
meta-analysis of safety outcomes using blinded clinical trial data.
*Therapeutic Innovation & Regulatory Science*, 54, 1557–1565.
<https://doi.org/10.1007/s43441-020-00183-7>

Lin, L.-A., Yuan, S. S., Li, L. and Ball, G. (2020). Meta-analysis of
blinded and unblinded studies for ongoing aggregate safety monitoring
and evaluation. *Contemporary Clinical Trials*, 95, 106068.
<https://doi.org/10.1016/j.cct.2020.106068>
