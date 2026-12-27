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
#>   Selected: 5 of 8 forward-pass terms
#>   RSS = 126.5849   GCV = 7.657307   degree = 1 
#> 
#>           term        coef
#>    (Intercept) 52.29058635
#>    h(145-disp)  0.18181530
#>      h(hp-123) -0.06033513
#>           qsec -1.88669046
#>  h(qsec-18.52)  3.26002947
```
