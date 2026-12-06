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
#>  expr        min         lq        mean      median         uq        max neval
#>  n1e2    441.544    470.869    511.4978    486.8395    562.881    747.766   100
#>  n1e3   1032.257   1181.165   2286.5753   1250.6105   1346.669  99617.094   100
#>  n1e4   8656.551  10169.617  11634.5072  11754.9665  12472.015  16778.696   100
#>  n1e5 149498.141 257913.786 303933.2575 303213.0040 378513.800 536194.457   100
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
#>  expr        min          lq       mean      median         uq        max neval
#>    p5    682.635    715.4105    758.191    736.1545    789.554   1208.676   100
#>   p25   2181.072   2230.0885   2350.464   2292.8760   2355.147   8102.738   100
#>  p100  13409.405  14872.8375  16780.674  16315.6965  17955.137  27582.817   100
#>  p400 116562.892 131012.8490 147683.596 138365.1705 157191.574 331583.632   100
#>  cld
#>  a  
#>  a  
#>   b 
#>    c
autoplot(result2)
```

![](performance_files/figure-html/unnamed-chunk-6-1.png)

On average, evaluating empirical likelihood with a 100000×10 or 1000×400
matrix at a parameter value satisfying the convex hull constraint takes
less than a second.
