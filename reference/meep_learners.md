# List the learners `meep()` can use and what each can take

Returns one row per learner token that
[`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
accepts, with the capabilities it relies on: which nuisance families the
learner can serve, whether observation weights are accepted, whether
missing values and factor columns are passed through natively, whether
[`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)'s
`seed` reaches the fit, and whether the fit is promised to be identical
for every thread count. The table is the one
[`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)
itself dispatches on, so a caller does not need to hard-code learner
lists. The `forest` extra (ranger) takes missing values with a ranger
version that accepts them (checked with ranger 0.18.0).

## Usage

``` r
meep_learners(installed = FALSE)
```

## Arguments

- installed:

  Logical; if `TRUE`, drop the rows whose required package is not
  installed. For `"tabpfn"` this checks only the R package, not the
  Python environment.

## Value

A `data.frame` with columns `learner` (the token to pass), `channel`
(`"learners"` or `"extra.learners"`), `gaussian` and `binomial` (can
serve a nuisance of that family), `weights_gaussian` and
`weights_binomial` (observation weights accepted for that family;
`FALSE` where the family is unsupported), `na_native` and
`factor_native` (missing values / factor columns passed through
untouched), `seed`
([`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)'s
seed reaches the fit), `thread_invariant` (the same fit for every thread
count is promised), `tuned` (`tune = "once"` / `"per_fold"` acts on it),
`tunable` (`tune.control` acts on it), `package` (required package, `NA`
for roadrunner's own), `installed` and `default` (in the default
`learners`).

## Details

The two native columns describe the **default** settings of a call. For
`bart`, missing values are used natively by default
([`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)'s
`na.action = "na.learn"`, when the installed
[`bart()`](https://cetialphafive.github.io/roadrunner/reference/bart.md)
offers it, so `na_native` is `TRUE`), and factors are one-hot expanded
by default (`factor_native` is `FALSE`; native factors are opt-in with
`bart_args = list(encoding = "native")`). An explicit `bart_args` entry
or `na.action = "omit"` can switch a single call to the old behaviour,
and the call's `learner_info` records what actually happened.

## See also

[`meep()`](https://cetialphafive.github.io/roadrunner/reference/meep.md)

## Examples

``` r
meep_learners()
#>          learner        channel gaussian binomial weights_gaussian
#> 1           ares       learners     TRUE     TRUE             TRUE
#> 2           krls       learners     TRUE     TRUE             TRUE
#> 3            ols       learners     TRUE    FALSE             TRUE
#> 4         logreg       learners    FALSE     TRUE            FALSE
#> 5           plda       learners    FALSE     TRUE            FALSE
#> 6           bgam       learners     TRUE     TRUE             TRUE
#> 7            frf       learners     TRUE     TRUE             TRUE
#> 8           bart       learners     TRUE     TRUE             TRUE
#> 9  boosted_trees       learners     TRUE     TRUE             TRUE
#> 10          enet       learners     TRUE     TRUE             TRUE
#> 11         lasso       learners     TRUE     TRUE             TRUE
#> 12         ridge       learners     TRUE     TRUE             TRUE
#> 13           mlp       learners     TRUE     TRUE             TRUE
#> 14           svm       learners     TRUE     TRUE             TRUE
#> 15        tabpfn       learners     TRUE     TRUE            FALSE
#> 16        forest extra.learners     TRUE     TRUE             TRUE
#> 17          BART extra.learners     TRUE     TRUE             TRUE
#>    weights_binomial na_native factor_native  seed thread_invariant tuned
#> 1              TRUE     FALSE         FALSE FALSE             TRUE  TRUE
#> 2              TRUE     FALSE         FALSE FALSE             TRUE  TRUE
#> 3             FALSE     FALSE         FALSE FALSE             TRUE FALSE
#> 4              TRUE     FALSE         FALSE FALSE             TRUE FALSE
#> 5             FALSE     FALSE         FALSE FALSE             TRUE  TRUE
#> 6              TRUE     FALSE         FALSE FALSE             TRUE  TRUE
#> 7              TRUE      TRUE          TRUE  TRUE             TRUE FALSE
#> 8             FALSE      TRUE         FALSE  TRUE             TRUE FALSE
#> 9              TRUE      TRUE          TRUE  TRUE             TRUE FALSE
#> 10             TRUE     FALSE         FALSE  TRUE             TRUE FALSE
#> 11             TRUE     FALSE         FALSE  TRUE             TRUE FALSE
#> 12             TRUE     FALSE         FALSE  TRUE             TRUE FALSE
#> 13             TRUE     FALSE         FALSE  TRUE             TRUE FALSE
#> 14             TRUE     FALSE         FALSE FALSE             TRUE FALSE
#> 15            FALSE      TRUE          TRUE  TRUE            FALSE FALSE
#> 16             TRUE      TRUE          TRUE FALSE            FALSE FALSE
#> 17             TRUE     FALSE         FALSE FALSE            FALSE FALSE
#>    tunable package installed default
#> 1     TRUE    <NA>      TRUE    TRUE
#> 2     TRUE    <NA>      TRUE    TRUE
#> 3    FALSE    <NA>      TRUE    TRUE
#> 4    FALSE    <NA>      TRUE    TRUE
#> 5     TRUE    <NA>      TRUE    TRUE
#> 6     TRUE    <NA>      TRUE   FALSE
#> 7     TRUE    <NA>      TRUE   FALSE
#> 8     TRUE    <NA>      TRUE   FALSE
#> 9     TRUE    <NA>      TRUE   FALSE
#> 10    TRUE    <NA>      TRUE   FALSE
#> 11   FALSE    <NA>      TRUE   FALSE
#> 12   FALSE    <NA>      TRUE   FALSE
#> 13    TRUE    <NA>      TRUE   FALSE
#> 14    TRUE    <NA>      TRUE   FALSE
#> 15   FALSE  tabpfn      TRUE   FALSE
#> 16   FALSE  ranger      TRUE   FALSE
#> 17   FALSE  dbarts      TRUE   FALSE
meep_learners()[, c("learner", "na_native", "factor_native")]
#>          learner na_native factor_native
#> 1           ares     FALSE         FALSE
#> 2           krls     FALSE         FALSE
#> 3            ols     FALSE         FALSE
#> 4         logreg     FALSE         FALSE
#> 5           plda     FALSE         FALSE
#> 6           bgam     FALSE         FALSE
#> 7            frf      TRUE          TRUE
#> 8           bart      TRUE         FALSE
#> 9  boosted_trees      TRUE          TRUE
#> 10          enet     FALSE         FALSE
#> 11         lasso     FALSE         FALSE
#> 12         ridge     FALSE         FALSE
#> 13           mlp     FALSE         FALSE
#> 14           svm     FALSE         FALSE
#> 15        tabpfn      TRUE          TRUE
#> 16        forest      TRUE          TRUE
#> 17          BART     FALSE         FALSE
```
