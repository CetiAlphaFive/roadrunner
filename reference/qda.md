# Quadratic discriminant analysis

Quadratic discriminant analysis with plug-in (moment) estimates
(Venables & Ripley 2002, ch. 12; Ripley 1996): each class is modelled as
Gaussian with its own mean and its own covariance matrix, and posterior
class probabilities follow from Bayes' rule with the given prior.

## Usage

``` r
qda(x, ...)

# Default S3 method
qda(
  x,
  y,
  prior = NULL,
  na.action = c("impute", "omit"),
  encoding = c("onehot", "means", "integer", "auto"),
  encoding_spec = NULL,
  nthreads = 0L,
  ...
)

# S3 method for class 'formula'
qda(formula, data = NULL, ...)
```

## Arguments

- x:

  A numeric matrix or data frame of predictors, or a model formula for
  the formula method.

- ...:

  Passed to the default method from the formula method; otherwise
  ignored.

- y:

  The class labels: a factor, or a vector coerced to one, of length
  `nrow(x)`. Missing labels are an error.

- prior:

  Prior class probabilities in the order of the levels of `y`; `NULL`
  (default) uses the class proportions.

- na.action:

  How missing predictor values are handled. `"impute"` (default)
  replaces a missing numeric value with its column median and a missing
  factor, character or logical value with the column's most frequent
  level; `"omit"` drops the incomplete rows. Either way a warning is
  given. A fit that imputed stores a fill value for every predictor and
  [`predict()`](https://rdrr.io/r/stats/predict.html) reapplies them to
  `newdata`; after any other fit a row of `newdata` with a missing value
  gets an `NA` prediction. `NaN` and infinite values are an error, and
  so is a missing response.

- encoding:

  How factor and character columns of a data-frame `x` become numeric
  predictors: `"onehot"` (default) uses the indicator columns of
  `model.matrix(~ ., x)` without the intercept; `"means"`, `"integer"`
  and `"auto"` are passed to
  [`rr_encode_factors()`](https://cetialphafive.github.io/roadrunner/reference/rr_encode_factors.md).
  The recipe is replayed by
  [`predict()`](https://rdrr.io/r/stats/predict.html). Ignored for a
  numeric matrix and for the formula method.

- encoding_spec:

  Optional per-column encoding recipe passed to
  [`rr_encode_factors()`](https://cetialphafive.github.io/roadrunner/reference/rr_encode_factors.md)
  as `spec`.

- nthreads:

  Number of threads, used across classes by the fit (when the classes
  are large) and across row blocks by
  [`predict()`](https://rdrr.io/r/stats/predict.html). `0` (default)
  takes `getOption("roadrunner.nthreads")` when set, else
  [`RcppParallel::defaultNumThreads()`](https://rdrr.io/pkg/RcppParallel/man/setThreadOptions.html).
  Results do not depend on it.

- formula:

  A model formula `class ~ predictors`.

- data:

  A data frame (or environment) holding the formula variables.

## Value

An object of class `"qda_rr"`: a list with `prior`, `counts`, `means`
(classes by predictors), `scaling` (a predictors by predictors by
classes array holding each `R_g^-1`, upper triangular), `ldet` (each
class's half log-determinant of its covariance matrix), `classes`,
`lev`, `N`, `nthreads`, `call` and the encoding and missing-value
recipes replayed by
[`predict.qda_rr()`](https://cetialphafive.github.io/roadrunner/reference/predict.lda_rr.md).

## Details

For each class the centred rows, divided by `sqrt(n_g - 1)`, are reduced
to an upper-triangular factor `R_g` with `t(R_g) %*% R_g` equal to the
class covariance matrix (divisor `n_g - 1`). A new row `x` is assigned
the posterior probability proportional to
`prior[g] * exp(-||(x - m_g) R_g^-1||^2 / 2) / |det R_g|`.

Every class needs at least `p + 1` rows, so a factor level of `y` with
no rows is an error too. A class whose covariance matrix is singular
stops the fit: while the class's centred columns are reduced in order, a
column whose part not explained by the earlier columns has norm at most
`1e-7` times its own norm (for example a predictor constant within the
class) makes the class rank deficient. The rules for `prior` are those
of
[`lda()`](https://cetialphafive.github.io/roadrunner/reference/lda.md).

Arithmetic is done by plain loops in a fixed order (no BLAS), so fits
and predictions are bitwise reproducible and do not depend on
`nthreads`.

## References

Venables, W. N. and Ripley, B. D. (2002). *Modern Applied Statistics
with S*, 4th ed., ch. 12. Springer.

Ripley, B. D. (1996). *Pattern Recognition and Neural Networks*.
Cambridge University Press.

## See also

[`lda()`](https://cetialphafive.github.io/roadrunner/reference/lda.md),
[`predict.qda_rr()`](https://cetialphafive.github.io/roadrunner/reference/predict.lda_rr.md)

## Examples

``` r
fit <- qda(Species ~ ., data = iris)
fit
#> Quadratic discriminant analysis (plug-in estimates)
#>   Rows: 150, predictors: 4, classes: 3
#>   Prior: setosa 0.3333, versicolor 0.3333, virginica 0.3333
head(predict(fit, iris))
#>      setosa   versicolor    virginica
#> [1,]      1 4.918517e-26 2.981541e-41
#> [2,]      1 7.655808e-19 1.311032e-34
#> [3,]      1 1.552279e-21 3.380440e-36
#> [4,]      1 8.300396e-19 8.541858e-32
#> [5,]      1 3.365614e-27 2.010147e-41
#> [6,]      1 1.472533e-26 1.271928e-40
table(predict(fit, iris, type = "class"), iris$Species)
#>             
#>              setosa versicolor virginica
#>   setosa         50          0         0
#>   versicolor      0         48         1
#>   virginica       0          2        49
```
