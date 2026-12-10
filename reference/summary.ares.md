# Summary method for `ares` fits

Returns a compact summary of a fitted `ares` model: the call, the table
of selected terms and coefficients, training RSS and GCV, and (for
non-gaussian families) GLM-side fit statistics.

## Usage

``` r
# S3 method for class 'ares'
summary(object, ...)

# S3 method for class 'summary.ares'
print(x, ...)
```

## Arguments

- object:

  An object of class `"ares"`.

- ...:

  Currently ignored.

- x:

  A `summary.ares` object.

## Value

An object of class `"summary.ares"`.

## Examples

``` r
fit <- ares(as.matrix(mtcars[, -1]), mtcars$mpg, nthreads = 2)
summary(fit)
#> Call:
#> ares.default(x = as.matrix(mtcars[, -1]), y = mtcars$mpg, nthreads = 2)
#> 
#> MARS summary:  family = gaussian 
#>   Selected: 4 of 21 forward-pass terms
#>   RSS = 148.8319   GCV = 7.620192   degree = 1 
#> 
#>          term       coef
#>   (Intercept) 19.4714309
#>   h(145-disp)  0.1575507
#>  h(qsec-18.6)  1.1079608
#>    h(wt-2.78) -3.1023575
```
