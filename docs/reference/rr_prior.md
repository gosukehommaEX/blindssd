# Prior of the study drug parameter for control charts

Determines the parameters of the prior distribution of the study drug
event probability (Beta) or event rate (Gamma) from the prior of the
control parameter by approach 2 or 3 of Gould (2016, Section 3): the
mean of the control prior with a wider interquartile range, or given
prior probabilities of the ratio of the study drug and control
parameters.

## Usage

``` r
rr_prior(
  prior_c,
  method = c("iqr", "ratio"),
  likelihood = c("binomial", "poisson"),
  iqr_ratio = 2,
  r_crit = 2,
  q_crit = 0.5,
  r_max = 4,
  q_max = 0.1
)
```

## Arguments

- prior_c:

  Parameters of the prior of the control parameter: `c(shape1, shape2)`
  of a Beta distribution (binomial likelihood) or `c(shape, rate)` of a
  Gamma distribution (Poisson likelihood).

- method:

  `"iqr"` (approach 2 of Gould, 2016) or `"ratio"` (approach 3).

- likelihood:

  `"binomial"` or `"poisson"`.

- iqr_ratio:

  Ratio of the interquartile range of the study drug prior to that of
  the control prior (`method = "iqr"`).

- r_crit, q_crit:

  The ratio is below `r_crit` with prior probability `q_crit`
  (`method = "ratio"`).

- r_max, q_max:

  The ratio is above `r_max` with prior probability `q_max`
  (`method = "ratio"`).

## Value

A list with elements

- prior_d:

  the parameters of the prior of the study drug parameter,
  `c(shape1, shape2)` or `c(shape, rate)`;

- method, likelihood:

  the arguments;

- check:

  for `method = "iqr"`, the means (`mean_c`, `mean_d`) and the
  interquartile ranges (`iqr_c`, `iqr_d`) of the two priors; for
  `method = "ratio"`, the prior probabilities `prob_below` of \\R \<
  r\_{crit}\\ and `prob_above` of \\R \> r\_{max}\\.

## Details

With `method = "iqr"`, the prior has the mean of `prior_c` and an
interquartile range `iqr_ratio` times that of `prior_c` (Gould, 2016,
Section 3.2). The mean fixes the ratio of the two parameters, and the
sum of the Beta parameters (or the Gamma shape) is found by
[`uniroot`](https://rdrr.io/r/stats/uniroot.html). For a fixed mean, the
interquartile range is largest at a small value of this sum (or shape)
and smaller on both sides of it; the solution is searched for on the
side of `prior_c`, on which the interquartile range changes
monotonically from that of `prior_c`.

With `method = "ratio"`, the prior satisfies \\P(R \< r\_{crit}) =
q\_{crit}\\ and \\P(R \> r\_{max}) = q\_{max}\\ for the ratio \\R = p_d
/ p_c\\ of the independent study drug and control parameters (Gould,
2016, Section 3.3), computed by
[`rr_cdf`](https://gosukehommaex.github.io/blindssd/reference/rr_cdf.md).
For each value of the first parameter, the second parameter (Beta shape2
or Gamma rate) solves the first equation; the first parameter then
solves the second equation. It is located on a grid of its logarithm
from -4 to 8 with step 0.5 and refined by
[`uniroot`](https://rdrr.io/r/stats/uniroot.html); the smallest solution
on the grid is returned. Gould (2016) finds the parameters by a grid
search.

Approach 1 of Gould (2016) uses the control prior for the study drug as
well (`prior_d = prior_c` in
[`count_chart`](https://gosukehommaex.github.io/blindssd/reference/count_chart.md)).

## References

Gould, A. L. (2016). Control charts for monitoring accumulating adverse
event count frequencies from single and multiple blinded trials.
*Statistics in Medicine*, 35(30), 5561–5578.
[doi:10.1002/sim.7073](https://doi.org/10.1002/sim.7073)

## See also

[`count_chart`](https://gosukehommaex.github.io/blindssd/reference/count_chart.md),
[`rr_cdf`](https://gosukehommaex.github.io/blindssd/reference/rr_cdf.md)

## Examples

``` r
# Gould (2016), Event 2: control prior Beta(39, 1911)
rr_prior(c(39, 1911), method = "iqr")
#> $prior_d
#>     shape1     shape2 
#>   9.486832 464.854744 
#> 
#> $method
#> [1] "iqr"
#> 
#> $likelihood
#> [1] "binomial"
#> 
#> $check
#>      mean_c      mean_d       iqr_c       iqr_d 
#> 0.020000000 0.020000000 0.004258292 0.008516583 
#> 
rr_prior(c(39, 1911), method = "ratio")
#> $prior_d
#>    shape1    shape2 
#>  3.094858 67.350274 
#> 
#> $method
#> [1] "ratio"
#> 
#> $likelihood
#> [1] "binomial"
#> 
#> $check
#> prob_below prob_above 
#>        0.5        0.1 
#> 
```
