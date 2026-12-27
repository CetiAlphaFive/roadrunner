# The default search space of a learner

The settings
[`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md)
would search for these data. Change the list and pass it as `space` to
search something else.

## Usage

``` r
rr_tune_space(learner, x, y, args = list())
```

## Arguments

- learner, x, y, args:

  As in
  [`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md).

## Value

A named list of
[`rr_num()`](https://cetialphafive.github.io/roadrunner/reference/rr_num.md),
[`rr_int()`](https://cetialphafive.github.io/roadrunner/reference/rr_num.md)
and
[`rr_cat()`](https://cetialphafive.github.io/roadrunner/reference/rr_num.md)
objects.

## Examples

``` r
x <- data.frame(a = rnorm(100), b = rnorm(100))
sp <- rr_tune_space("boosted_trees", x, rnorm(100))
sp$depth <- rr_int(1, 4)
str(names(sp))
#>  chr [1:7] "learning_rate" "depth" "l2_leaf_reg" "random_strength" ...
```
