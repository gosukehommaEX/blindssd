# Exact operating characteristics of continuous monitoring of a pooled count

Computes the probability that the pooled event count crosses a boundary
at some analysis, and the distribution of the number of subjects (or the
exposure) at the first signal, under true event probabilities or rates
of study drug and control: the operating characteristics that Ball
(2011, Tables 1 to 5) estimated by simulation.

## Usage

``` r
bppt_oc(
  boundary,
  rate_c,
  rate_d,
  k = 1,
  allocation = c("fixed", "random"),
  n_max = NULL,
  probs = c(0.25, 0.5, 0.75)
)
```

## Arguments

- boundary:

  A data frame with increasing numbers of subjects `n` (binomial
  likelihood) or exposures `exposure` (Poisson likelihood) of the
  analyses, and the critical counts `y_crit` (a signal if the pooled
  count is at least `y_crit`; `NA`, not allowed for the Poisson
  likelihood, for no signal).

- rate_c, rate_d:

  True event probabilities (binomial) or rates (Poisson) of control and
  study drug; recycled to a common length, one scenario for each
  element.

- k:

  Randomization ratio of study drug to control (`k:1`).

- allocation:

  `"fixed"` or `"random"` arm sizes (binomial likelihood only).

- n_max:

  Number of subjects (or exposure) counted for the trials without a
  signal in the distribution of the number at the first signal; by
  default the last analysis.

- probs:

  Probabilities of the quantiles of the number of subjects (or exposure)
  at the first signal.

## Value

An object of class `blindssd_oc` (with `print` and `plot` methods), a
list of two data frames:

- summary:

  one row per scenario with `rate_c`, `rate_d`, the pooled rate
  `rate_pooled`, the probability `prob` of a signal at some analysis,
  the expected number `expected` of subjects (or exposure) at the first
  signal or `n_max`, and its quantiles (columns `q0.25`, `q0.5`, `q0.75`
  for the default `probs`; the smallest analysis at which the
  probability of a signal so far reaches the probability, or `n_max`);

- by_look:

  one row per scenario and analysis with `scenario` (the row of
  `summary`), `n` (or `exposure`), `prob_first` (the probability of the
  first signal at this analysis) and `prob_cum` (the probability of a
  signal so far).

## Details

A signal is given at the first analysis \\j\\ at which the pooled count
reaches `y_crit[j]` (no signal is possible at an analysis with `y_crit`
equal to `NA`). The distribution of the count among the trials without a
signal so far is carried from one analysis to the next by adding the
independent count of the subjects (or exposure) in between, and the part
at or above the boundary is removed (absorbed) at each analysis. The
results are exact up to rounding errors.

For the binomial likelihood with `allocation = "fixed"`, the analysis
with `n` subjects has \\N_d = \mathrm{round}(k n / (k + 1))\\ subjects
on study drug and \\n - N_d\\ on control, so with `k = 1` and analyses
after every second subject, each pair holds one subject of each arm, as
in the simulations of Ball (2011); the count of the new subjects is the
sum of binomial counts of the two arms. With `allocation = "random"`,
each subject is on study drug with probability \\k / (k + 1)\\, and the
new count is binomial with the pooled probability \\(p_c + k p_d) / (k +
1)\\. For the Poisson likelihood (a boundary with the column
`exposure`), the exposure is divided between the arms in the ratio
\\k:1\\, and the new count is Poisson with mean the new exposure times
the pooled rate \\(\lambda_c + k \lambda_d) / (k + 1)\\.

The boundary can come from
[`bppt_boundary`](https://gosukehommaex.github.io/blindssd/reference/bppt_boundary.md),
[`signal_count`](https://gosukehommaex.github.io/blindssd/reference/signal_count.md),
[`sprt_boundary`](https://gosukehommaex.github.io/blindssd/reference/sprt_boundary.md),
[`maxsprt_boundary`](https://gosukehommaex.github.io/blindssd/reference/maxsprt_boundary.md)
or any other rule on the pooled count.

## References

Ball, G. (2011). Continuous safety monitoring for randomized controlled
clinical trials with blinded treatment information. Part 4: One method.
*Contemporary Clinical Trials*, 32(Suppl. 1), S11–S17.
[doi:10.1016/j.cct.2011.05.008](https://doi.org/10.1016/j.cct.2011.05.008)

## See also

[`bppt_boundary`](https://gosukehommaex.github.io/blindssd/reference/bppt_boundary.md),
[`sprt_boundary`](https://gosukehommaex.github.io/blindssd/reference/sprt_boundary.md),
[`maxsprt_boundary`](https://gosukehommaex.github.io/blindssd/reference/maxsprt_boundary.md),
[`count_oc`](https://gosukehommaex.github.io/blindssd/reference/count_oc.md)
for one analysis.

## Examples

``` r
# Ball (2011), Table 1: true SAE rate 0.10 on standard therapy and 0.06
# to 0.18 on the experimental treatment
b <- bppt_boundary(n = seq(20, 198, by = 2), prior = c(2, 18),
                   crit = 0.10, cutoff = 0.8)
oc <- bppt_oc(b, rate_c = 0.10, rate_d = c(0.06, 0.10, 0.14, 0.18),
              n_max = 200)
oc$summary
#>   rate_c rate_d rate_pooled      prob  expected q0.25 q0.5 q0.75
#> 1    0.1   0.06        0.08 0.1954224 170.64335   200  200   200
#> 2    0.1   0.10        0.10 0.4515479 137.09866    46  200   200
#> 3    0.1   0.14        0.12 0.7305247  98.98795    26   72   200
#> 4    0.1   0.18        0.14 0.9095292  67.82872    20   42    94
```
