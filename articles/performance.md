# Performance

The timings below are computed when this vignette is built, so they
depend on the machine that builds it.

## Empirical likelihood computation

We show the performance of computing empirical likelihood with
[`el_mean()`](https://docs.ropensci.org/melt/reference/el_mean.md). We
test the computation speed with simulated data sets in two different
settings: 1) the number of observations increases with the number of
parameters fixed, and 2) the number of parameters increases with the
number of observations fixed.

## Increasing the number of observations

We fix the number of parameters at $`p = 10`$, and simulate the
parameter value and $`n \times p`$ matrices using
[`rnorm()`](https://rdrr.io/r/stats/Normal.html). In order to ensure
convergence with a large $`n`$, we set a large threshold value using
[`el_control()`](https://docs.ropensci.org/melt/reference/el_control.md).

``` r

library(ggplot2)
library(microbenchmark)
set.seed(3175775)
p <- 10
par <- rnorm(p, sd = 0.1)
ctrl <- el_control(th = 1e+10)
result <- microbenchmark(
  n1e2 = el_mean(matrix(rnorm(100 * p), ncol = p), par = par, control = ctrl),
  n1e3 = el_mean(matrix(rnorm(1000 * p), ncol = p), par = par, control = ctrl),
  n1e4 = el_mean(matrix(rnorm(10000 * p), ncol = p), par = par, control = ctrl),
  n1e5 = el_mean(matrix(rnorm(100000 * p), ncol = p), par = par, control = ctrl)
)
```

Below are the results:

``` r

result
#> Unit: microseconds
#>  expr       min          lq        mean      median          uq       max neval
#>  n1e2   238.218    268.3425    334.6443    304.0515    398.3185    665.63   100
#>  n1e3   617.177    716.8870   2021.7167    804.5735    878.7800 117714.80   100
#>  n1e4  5255.374   6138.3245   7119.2585   7111.2605   7562.4840  11734.17   100
#>  n1e5 96568.165 183746.7515 220945.8917 224849.6430 282492.5680 410894.18   100
#>  cld
#>   a 
#>   a 
#>   a 
#>    b
autoplot(result)
```

![](performance_files/figure-html/unnamed-chunk-4-1.png)

## Increasing the number of parameters

This time we fix the number of observations at $`n = 1000`$, and
evaluate empirical likelihood at zero vectors of different sizes.

``` r

n <- 1000
result2 <- microbenchmark(
  p5 = el_mean(matrix(rnorm(n * 5), ncol = 5),
    par = rep(0, 5),
    control = ctrl
  ),
  p25 = el_mean(matrix(rnorm(n * 25), ncol = 25),
    par = rep(0, 25),
    control = ctrl
  ),
  p100 = el_mean(matrix(rnorm(n * 100), ncol = 100),
    par = rep(0, 100),
    control = ctrl
  ),
  p400 = el_mean(matrix(rnorm(n * 400), ncol = 400),
    par = rep(0, 400),
    control = ctrl
  )
)
```

``` r

result2
#> Unit: microseconds
#>  expr       min         lq      mean     median         uq        max neval cld
#>    p5   385.629   430.4065   500.942   469.6355    547.643   1610.649   100 a  
#>   p25  1271.169  1345.3060  1477.072  1421.0445   1504.405   6734.555   100 a  
#>  p100  7820.016  8811.9250 10356.852  9765.7835  11209.631  19842.283   100  b 
#>  p400 73777.243 83434.4685 95744.316 88971.2795 101849.217 299975.422   100   c
autoplot(result2)
```

![](performance_files/figure-html/unnamed-chunk-6-1.png)

On average, evaluating empirical likelihood with a 100000×10 or 1000×400
matrix at a parameter value satisfying the convex hull constraint takes
less than a second.
