# Print a comparison of the operating characteristics of the models

Prints, for each scenario and model of
[`compare_oc`](https://gosukehommaex.github.io/blindssd/reference/compare_oc.md),
the proportion of simulated trials with a signal at each analysis and at
any analysis.

## Usage

``` r
# S3 method for class 'blindssd_compare'
print(x, digits = 3, ...)
```

## Arguments

- x:

  An object of class `blindssd_compare`.

- digits:

  Number of significant digits.

- ...:

  Not used.

## Value

`x`, invisibly.

## See also

[`compare_oc`](https://gosukehommaex.github.io/blindssd/reference/compare_oc.md),
[`plot.blindssd_compare`](https://gosukehommaex.github.io/blindssd/reference/plot.blindssd_compare.md)

## Examples

``` r
design <- list(n = 100, k = 1, accrual = 0, follow_up = 52,
               dist = "exponential", par_p = -log(0.9) / 52,
               par_d = -log(0.9) / 52)
cmp <- compare_oc(20, design, list(list(par_d = -log(0.8) / 52)),
                  models = "BDRIBS1",
                  priors = list(bdribs = list(lambda_hp = -log(0.9) / 52,
                                              pt_hp = 2000)),
                  seed = 1)
print(cmp)
#> Proportion of 20 simulated trials per scenario with a signal (posterior probability > 0.95; rr0 = 1 for the models with a relative risk; seed 1)
#>   scenario   model look1 any
#>  scenario1 BDRIBS1     0   0
```
