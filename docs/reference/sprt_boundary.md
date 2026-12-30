# Smallest pooled count with a signal of the sequential probability ratio test

For each number of subjects (or total exposure), finds the smallest
pooled event count for which the log likelihood ratio of the sequential
probability ratio test (SPRT) of Wald reaches its upper boundary, as
used for blinded safety data by Yao et al. (2013) and Ye et al. (2020).
The method is frequentist; it is included for comparison with the
Bayesian methods of the package.

## Usage

``` r
sprt_boundary(
  n = NULL,
  exposure = NULL,
  rate0,
  rate1,
  alpha = 0.05,
  beta = 0.1,
  llr_crit = NULL
)
```

## Arguments

- n:

  Numbers of subjects (binomial likelihood). Give either `n` or
  `exposure`.

- exposure:

  Total exposures (Poisson likelihood).

- rate0, rate1:

  Pooled event probability (binomial) or rate (Poisson) of the null and
  of the alternative hypothesis, `rate1` greater than `rate0`.

- alpha, beta:

  Nominal error probabilities of the test, with a sum less than 1. Not
  used if `llr_crit` is given.

- llr_crit:

  Critical value of the log likelihood ratio; `log((1 - beta) / alpha)`
  by default.

## Value

A data frame of class `blindssd_boundary` (with `print` and `plot`
methods) with columns `n` (or `exposure`), `y_crit` (the smallest count
with a signal, `NA` if even `n` subjects with the event give none),
`llr` (the log likelihood ratio at `y_crit`, or at `y = n` if `y_crit`
is `NA`) and `llr_below` (at `y_crit - 1`, `NA` if `y_crit` is `NA`).
The critical value is the attribute `llr_crit`.

## Details

The pooled proportion (or rate) is `rate0` under the null hypothesis and
`rate1` under the alternative hypothesis. The log likelihood ratio of a
count \\y\\ is \$\$y \log\frac{p_1 (1 - p_0)}{p_0 (1 - p_1)} - n
\log\frac{1 - p_0}{1 - p_1}\$\$ for \\n\\ subjects (binomial likelihood)
and \$\$y \log\frac{\lambda_1}{\lambda_0} - E (\lambda_1 -
\lambda_0)\$\$ for an exposure \\E\\ (Poisson likelihood). A signal is
given if it is at least \\\log((1 - \beta) / \alpha)\\.

Only the upper boundary is used: a trial is never declared safe, and the
monitoring goes on until the end of the trial. The probability of a
signal at any analysis under `rate0` is then at most \\\alpha / (1 -
\beta)\\, whatever the number and the times of the analyses.

`rate0` and `rate1` are *pooled* proportions or rates. For a
randomization ratio \\k:1\\ of study drug to control, a control rate
\\r_c\\ and a relative risk \\R\\, the pooled rate is \\r_c (1 + k R) /
(1 + k)\\: with \\k = 1\\, a doubled risk on study drug raises the
pooled rate by a factor of 1.5 only.

The boundary can be passed to
[`bppt_oc`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md)
for the exact probability of a signal.

## References

Wald, A. (1945). Sequential tests of statistical hypotheses. *The Annals
of Mathematical Statistics*, 16(2), 117–186.
[doi:10.1214/aoms/1177731118](https://doi.org/10.1214/aoms/1177731118)

Yao, B., Zhu, L., Jiang, Q. and Xia, H. A. (2013). Safety monitoring in
clinical trials. *Pharmaceutics*, 5(1), 94–106.
[doi:10.3390/pharmaceutics5010094](https://doi.org/10.3390/pharmaceutics5010094)

Ye, J., Wen, S., Schoenfelder, J. and Islam, S. (2020). Quantitative
safety monitoring in clinical trials: application of multiple
statistical methodologies for infrequent events. *Therapeutic Innovation
& Regulatory Science*, 54, 1175–1184.
[doi:10.1007/s43441-020-00142-2](https://doi.org/10.1007/s43441-020-00142-2)

## See also

[`maxsprt_boundary`](https://gosukehommaex.github.io/blindssd/reference/maxsprt_boundary.md),
[`bppt_boundary`](https://gosukehommaex.github.io/blindssd/reference/bppt_boundary.md),
[`bppt_oc`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md)

## Examples

``` r
# background probability 0.05, doubled risk on study drug with 1:1
# randomization, 10 analyses of up to 400 subjects
b <- sprt_boundary(n = seq(40, 400, by = 40), rate0 = 0.05,
                   rate1 = 0.05 * (1 + 2) / 2)
b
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
bppt_oc(b, rate_c = 0.05, rate_d = c(0.05, 0.10, 0.15))
#> Operating characteristics of monitoring the pooled count (10 analyses)
#>  rate_c rate_d rate_pooled    prob expected q0.25 q0.5 q0.75
#>    0.05   0.05       0.050 0.01661    397.8   400  400   400
#>    0.05   0.10       0.075 0.45868    336.9   280  400   400
#>    0.05   0.15       0.100 0.94655    212.1   160  200   280
```
