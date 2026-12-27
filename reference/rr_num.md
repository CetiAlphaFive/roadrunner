# Search spaces for tuning

Describe the values
[`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md)
may try for a setting. A search space is a named list of these; plain
vectors work too (see Details).

## Usage

``` r
rr_num(lower, upper, log = FALSE)

rr_int(lower, upper, log = FALSE)

rr_cat(...)
```

## Arguments

- lower, upper:

  Smallest and largest value.

- log:

  Search on a log scale? Right for settings whose effect is a matter of
  ratios, such as a penalty or a learning rate. `lower` must then be
  positive.

- ...:

  Two or more values to choose from, without an order.

## Value

An object of class `"rr_param"`.

## Details

In a search space a character, logical or factor vector is read as
`rr_cat()` of its values, and a numeric vector as an ordered set of
values to choose from:
`list(depth = 4:8, score_function = c("Cosine", "L2"))`.

## See also

[`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md),
[`rr_tune_space()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune_space.md)

## Examples

``` r
list(learning_rate = rr_num(0.01, 0.3, log = TRUE),
     depth = rr_int(2, 8),
     score_function = rr_cat("Cosine", "L2"))
#> $learning_rate
#> number from 0.01 to 0.3, log scale
#> 
#> $depth
#> whole number from 2 to 8
#> 
#> $score_function
#> one of Cosine, L2
#> 
```
