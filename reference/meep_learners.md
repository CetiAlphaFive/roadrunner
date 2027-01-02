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
lists. All of them are roadrunner's own except `tabpfn`.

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

A `data.frame` with columns `learner` (the token to pass), `gaussian`
and `binomial` (can serve a nuisance of that family), `weights_gaussian`
and `weights_binomial` (observation weights accepted for that family;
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
#>          learner gaussian binomial weights_gaussian weights_binomial na_native
#> 1           ares     TRUE     TRUE             TRUE             TRUE     FALSE
#> 2           krls     TRUE     TRUE             TRUE             TRUE     FALSE
#> 3            ols     TRUE    FALSE             TRUE            FALSE     FALSE
#> 4         logreg    FALSE     TRUE            FALSE             TRUE     FALSE
#> 5           plda    FALSE     TRUE            FALSE            FALSE     FALSE
#> 6           bgam     TRUE     TRUE             TRUE             TRUE     FALSE
#> 7            frf     TRUE     TRUE             TRUE             TRUE      TRUE
#> 8           bart     TRUE     TRUE             TRUE            FALSE      TRUE
#> 9  boosted_trees     TRUE     TRUE             TRUE             TRUE      TRUE
#> 10          enet     TRUE     TRUE             TRUE             TRUE     FALSE
#> 11         lasso     TRUE     TRUE             TRUE             TRUE     FALSE
#> 12         ridge     TRUE     TRUE             TRUE             TRUE     FALSE
#> 13           mlp     TRUE     TRUE             TRUE             TRUE     FALSE
#> 14           svm     TRUE     TRUE             TRUE             TRUE     FALSE
#> 15           lda    FALSE     TRUE            FALSE            FALSE     FALSE
#> 16           qda    FALSE     TRUE            FALSE            FALSE     FALSE
#> 17          cart    FALSE     TRUE            FALSE            FALSE     FALSE
#> 18         ferns    FALSE     TRUE            FALSE            FALSE      TRUE
#> 19           hal     TRUE     TRUE             TRUE             TRUE     FALSE
#> 20        tabpfn     TRUE     TRUE            FALSE            FALSE      TRUE
#>    factor_native  seed thread_invariant tuned tunable package installed default
#> 1          FALSE FALSE             TRUE  TRUE    TRUE    <NA>      TRUE    TRUE
#> 2          FALSE FALSE             TRUE  TRUE    TRUE    <NA>      TRUE   FALSE
#> 3          FALSE FALSE             TRUE FALSE   FALSE    <NA>      TRUE   FALSE
#> 4          FALSE FALSE             TRUE FALSE   FALSE    <NA>      TRUE   FALSE
#> 5          FALSE FALSE             TRUE  TRUE    TRUE    <NA>      TRUE   FALSE
#> 6          FALSE FALSE             TRUE  TRUE    TRUE    <NA>      TRUE    TRUE
#> 7           TRUE  TRUE             TRUE FALSE    TRUE    <NA>      TRUE    TRUE
#> 8          FALSE  TRUE             TRUE FALSE    TRUE    <NA>      TRUE   FALSE
#> 9           TRUE  TRUE             TRUE FALSE    TRUE    <NA>      TRUE    TRUE
#> 10         FALSE  TRUE             TRUE FALSE    TRUE    <NA>      TRUE    TRUE
#> 11         FALSE  TRUE             TRUE FALSE   FALSE    <NA>      TRUE   FALSE
#> 12         FALSE  TRUE             TRUE FALSE   FALSE    <NA>      TRUE   FALSE
#> 13         FALSE  TRUE             TRUE FALSE    TRUE    <NA>      TRUE   FALSE
#> 14         FALSE FALSE             TRUE FALSE    TRUE    <NA>      TRUE   FALSE
#> 15         FALSE FALSE             TRUE FALSE   FALSE    <NA>      TRUE   FALSE
#> 16         FALSE FALSE             TRUE FALSE   FALSE    <NA>      TRUE   FALSE
#> 17          TRUE FALSE             TRUE FALSE    TRUE    <NA>      TRUE   FALSE
#> 18          TRUE  TRUE             TRUE FALSE    TRUE    <NA>      TRUE   FALSE
#> 19         FALSE  TRUE             TRUE FALSE   FALSE    <NA>      TRUE   FALSE
#> 20          TRUE  TRUE            FALSE FALSE   FALSE  tabpfn      TRUE   FALSE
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
#> 15           lda     FALSE         FALSE
#> 16           qda     FALSE         FALSE
#> 17          cart     FALSE          TRUE
#> 18         ferns      TRUE          TRUE
#> 19           hal     FALSE         FALSE
#> 20        tabpfn      TRUE          TRUE
```
