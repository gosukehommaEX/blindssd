# Print the operating characteristics of monitoring a pooled count

Prints the summary of
[`bppt_oc`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md):
for each scenario, the probability of a signal at some analysis, the
expected number of subjects (or exposure) at the first signal and its
quantiles.

## Usage

``` r
# S3 method for class 'blindssd_oc'
print(x, digits = 4, ...)
```

## Arguments

- x:

  An object of class `blindssd_oc`.

- digits:

  Number of significant digits.

- ...:

  Not used.

## Value

`x`, invisibly.

## See also

[`bppt_oc`](https://gosukehommaex.github.io/blindssd/reference/bppt_oc.md),
[`plot.blindssd_oc`](https://gosukehommaex.github.io/blindssd/reference/plot.blindssd_oc.md)

## Examples

``` r
b <- bppt_boundary(n = seq(20, 198, by = 2), prior = c(2, 18),
                   crit = 0.10, cutoff = 0.8)
print(bppt_oc(b, rate_c = 0.10, rate_d = c(0.10, 0.18), n_max = 200))
#> Operating characteristics of monitoring the pooled count (90 analyses)
#>  rate_c rate_d rate_pooled   prob expected q0.25 q0.5 q0.75
#>     0.1   0.10        0.10 0.4515   137.10    46  200   200
#>     0.1   0.18        0.14 0.9095    67.83    20   42    94
```
