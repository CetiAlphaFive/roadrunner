# Random ferns classifier

Fits an ensemble of random ferns (Ozuysal et al. 2010) in the
general-purpose form of Kursa (2014): each fern is a depth-`depth` stack
of random binary tests trained on a bootstrap sample, leaf scores are
smoothed log class ratios, and out-of-bag scores are computed during the
fit.

## Usage

``` r
ferns(x, ...)

# Default S3 method
ferns(
  x,
  y,
  ferns = 500L,
  depth = 5L,
  ordered = c("subset", "threshold"),
  seed = NULL,
  nthreads = 0L,
  tune = NULL,
  ...
)

# S3 method for class 'formula'
ferns(formula, data = NULL, ...)
```

## Arguments

- x:

  A data frame of predictors (numeric, integer, logical, factor,
  ordered-factor or character columns) or a numeric matrix; for
  `ferns()` itself, also a formula.

- ...:

  Passed to methods; ignored by the fitting methods.

- y:

  Class labels: a factor (or a vector coerced with
  [`factor()`](https://rdrr.io/r/base/factor.html)) of length `nrow(x)`
  with at least two classes.

- ferns:

  Number of ferns.

- depth:

  Depth of each fern, from 1 to 16. Time and memory grow as `2^depth`.

- ordered:

  How ordered factors are split: `"subset"` (the default, as in
  'rFerns') by a random level subset, `"threshold"` by a threshold on
  the level order. See Details.

- seed:

  Seed of the fit: a whole number. With `NULL` (the default) a seed is
  drawn from R's random number generator, so
  [`set.seed()`](https://rdrr.io/r/base/Random.html) reproduces the fit;
  a given `seed` leaves R's generator untouched.

- nthreads:

  Number of threads. `0` (the default, taken from
  `getOption("roadrunner.nthreads")` when set) uses
  [`RcppParallel::defaultNumThreads()`](https://rdrr.io/pkg/RcppParallel/man/setThreadOptions.html).
  Ferns are grown in parallel and out-of-bag sums are added in fern
  order, so the fit does not depend on `nthreads`.

- tune:

  `TRUE`, the name of a search method or
  [`rr_tune_control()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune_control.md)
  to choose the settings you leave at their defaults by
  [`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md);
  an argument you supply keeps your value. The search is returned in
  `$tuning`. `NULL` (default): no tuning.

- formula:

  A model formula: the class on the left, predictors on the right. Only
  the variables are used (a term such as `a:b` adds nothing).

- data:

  A data frame (or environment) holding the formula variables.

## Value

An object of class `"ferns"`: a list with

- `classes`:

  class labels (the used levels of `y`).

- `ferns`, `depth`, `ordered`:

  ensemble size, fern depth and the rule for ordered factors.

- `splits`:

  a list of three `depth` x `ferns` matrices: `var`, the column of `x`
  tested at each level of each fern; `threshold`, the threshold of a
  threshold test (`NA` for a subset test, and for a test on a predictor
  with no observed value, which every row fails); `subset`, the level
  subset of a subset test as a bit mask (bit `k - 1` set when level `k`
  is in the subset; `0` for a threshold test).

- `leaf_scores`:

  a `C` x `2^depth` x `ferns` array of leaf scores.

- `oob_scores`:

  an `n` x `C` matrix of out-of-bag scores.

- `oob_n`:

  for each training row, the number of ferns for which it was out of
  bag.

- `oob_class`:

  out-of-bag predicted classes (`NA` where `oob_n` is 0).

- `oob_error`:

  out-of-bag error rate over rows with an out-of-bag prediction.

- `y`:

  the training classes, as a factor.

- `seed`, `nthreads_used`, `call`:

  the seed used, the number of threads used and the call.

## Details

**Algorithm.** Each fern draws `depth` predictors uniformly at random,
with replacement, and one random test per predictor:

- numeric (double) column: `x < (x[i] + x[j]) / 2` for two rows `i`, `j`
  drawn uniformly from the training rows (those where `x` is observed);

- integer or logical column: `x < x[r]` for one such random row `r`;

- unordered factor (or character) column with `L` levels: membership in
  a random level subset, drawn uniformly from the `2^(L-1) - 1` two-way
  partitions of all levels, including levels absent from the data;

- ordered factor: as an unordered factor with `ordered = "subset"` (the
  default), or `x < x[r]` on the level codes with
  `ordered = "threshold"`.

Bit `d` of a row's leaf index is the outcome of test `d`, so a fern has
`2^depth` leaves. The fern is trained on a bootstrap sample of `n`
draws. With \\c\_{ly}\\ the number of draws of class \\y\\ in leaf \\l\\
(repeated draws counted), \\c_l = \sum_y c\_{ly}\\, \\n_y\\ the draws of
class \\y\\ and \\C\\ the number of classes, the leaf score is
\$\$S\_{ly} = \log\frac{1 + c\_{ly}}{c_l + C} - \log\frac{1 + n_y}{n +
C},\$\$ a smoothed class probability in the leaf divided by the smoothed
class share of the sample (Kursa 2014, section 2.4). Scores for new rows
are the **mean** of the leaf scores over all ferns; out-of-bag scores of
a training row are the **sum** over the ferns that did not draw it, and
are `NA` for a row that every fern drew. The predicted class is the one
with the largest score (the first such class on ties). These are the
score scales of the 'rFerns' package.

**Ordered factors.** With `ordered = "subset"` an ordered factor is
split by a random level subset, ignoring the order, which is what the
'rFerns' package does (established by black-box runs of rFerns 6.0.0).
Subsets find signal that is not monotone in the level order, such as odd
levels against even ones, which no threshold can split. An ordered
factor with more than 30 levels has too many levels for a subset and is
split by threshold in either mode. `ordered = "threshold"` splits on the
level order instead, like an integer: the better choice when the signal
is monotone in the order, since every threshold split then separates low
levels from high ones, and for factors with many levels.

**Inputs.** Factors and ordered factors are used directly; there is no
`encoding` argument. Unordered factors may have at most 30 levels;
convert a factor with more levels to an ordered factor. Character
columns are treated as unordered factors. Infinite values are allowed.
Unused levels of `y` are dropped; a missing class in `y` is an error.

**Missing values.** Predictors may contain `NA` (or `NaN`), in `x` and
in `newdata`; nothing is imputed and there is no `na.action` argument. A
missing value fails every test: the row takes the side of
`x >= threshold` of a threshold test and the side of "level not in the
subset" of a subset test, so missingness itself can carry signal.
Thresholds are drawn from the rows where the predictor is observed, and
a predictor with no observed value in `x` gives tests that every row
fails. A factor level not seen in training is not treated as missing:
[`predict.ferns()`](https://cetialphafive.github.io/roadrunner/reference/predict.ferns.md)
stops with an error. The documentation of 'rFerns' does not allow
missing values, so this rule has no reference to match.

A fit with a given `seed` is identical for any `nthreads`.

## References

Ozuysal M, Calonder M, Lepetit V, Fua P (2010). Fast keypoint
recognition using random ferns. *IEEE Transactions on Pattern Analysis
and Machine Intelligence* 32(3), 448-461.
[doi:10.1109/TPAMI.2009.23](https://doi.org/10.1109/TPAMI.2009.23)

Kursa MB (2014). rFerns: An implementation of the random ferns method
for general-purpose machine learning. *Journal of Statistical Software*
61(10), 1-13.
[doi:10.18637/jss.v061.i10](https://doi.org/10.18637/jss.v061.i10)

## Examples

``` r
fit <- ferns(Species ~ ., data = iris, ferns = 200, seed = 1, nthreads = 1)
fit
#> Random ferns: 200 ferns of depth 5, 3 classes
#> OOB error: 6.00%
head(predict(fit, type = "scores"))          # out-of-bag scores
#>        setosa versicolor virginica
#> [1,] 73.34977  -155.0708 -174.0768
#> [2,] 75.08245  -138.5485 -177.9173
#> [3,] 57.03134  -118.5452 -125.7258
#> [4,] 76.62263  -153.1612 -182.4968
#> [5,] 69.96490  -147.5350 -168.1311
#> [6,] 69.34945  -136.1917 -161.4260
predict(fit, iris[c(1, 51, 101), ])           # classes for new rows
#> [1] setosa     versicolor virginica 
#> Levels: setosa versicolor virginica
```
