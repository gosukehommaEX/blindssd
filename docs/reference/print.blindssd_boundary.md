# Print a boundary of event counts

Prints the smallest event count with a signal for each number of
subjects (or exposure), as returned by
[`bppt_boundary`](https://gosukehommaex.github.io/blindssd/reference/bppt_boundary.md),
[`signal_count`](https://gosukehommaex.github.io/blindssd/reference/signal_count.md),
[`sprt_boundary`](https://gosukehommaex.github.io/blindssd/reference/sprt_boundary.md)
and
[`maxsprt_boundary`](https://gosukehommaex.github.io/blindssd/reference/maxsprt_boundary.md),
for the last two with the critical value of the log likelihood ratio.

## Usage

``` r
# S3 method for class 'blindssd_boundary'
print(x, ...)
```

## Arguments

- x:

  An object of class `blindssd_boundary`.

- ...:

  Further arguments of
  [`print.data.frame`](https://rdrr.io/r/base/print.dataframe.html).

## Value

`x`, invisibly.

## See also

[`plot.blindssd_boundary`](https://gosukehommaex.github.io/blindssd/reference/plot.blindssd_boundary.md)

## Examples

``` r
b <- bppt_boundary(n = seq(20, 100, by = 20), prior = c(2, 18),
                   crit = 0.10, cutoff = 0.8)
print(b)
#> Smallest event count with a signal (BPPT)
#>     n y_crit      prob prob_below
#> 1  20      4 0.8097408  0.6496064
#> 2  40      7 0.8686499  0.7657948
#> 3  60      9 0.8366456  0.7363456
#> 4  80     11 0.8114804  0.7148877
#> 5 100     14 0.8632447  0.7911110
```
