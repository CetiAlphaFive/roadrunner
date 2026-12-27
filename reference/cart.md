# Classification tree (CART)

Grows a binary classification tree by recursive partitioning (Breiman,
Friedman, Olshen and Stone 1984) and prunes it by cost complexity at the
complexity parameter `cp`. The rules are those of
`rpart(method = "class")` with its defaults for classification: splits
are chosen by the Gini index, the class priors are the observed class
frequencies and all misclassification losses are equal, so a node's
class probabilities are its class proportions and its risk is the number
of training observations it misclassifies. On complete data `cart()`
grows the same tree as `rpart::rpart(method = "class")` with the same
`cp`, `minsplit`, `minbucket` and `maxdepth`, apart from rare cases
described under Ties in Details.

## Usage

``` r
cart(x, ...)

# S3 method for class 'formula'
cart(formula, data = NULL, ...)

# Default S3 method
cart(
  x,
  y,
  cp = 0.01,
  minsplit = 20L,
  minbucket = round(minsplit/3),
  maxdepth = 30L,
  na.action = c("impute", "omit"),
  nthreads = 0L,
  tune = NULL,
  ...
)
```

## Arguments

- x:

  A data frame of predictors, a numeric (or logical) matrix, or a
  formula for the formula method.

- ...:

  For the formula method, arguments passed to `cart.default()`. Unknown
  arguments are an error.

- formula:

  A model formula with the class labels on the left. The right-hand side
  lists the predictors (interactions are not used; `.` means all other
  columns of `data`).

- data:

  A data frame containing the formula variables.

- y:

  Class labels, a factor (or a vector coerced with
  [`factor()`](https://rdrr.io/r/base/factor.html)) of length `nrow(x)`.
  Empty levels are kept as classes with zero probability.

- cp:

  Complexity parameter: a split is kept only if it lowers the training
  misclassification count by more than `cp` times that of the root, per
  split. Default `0.01`.

- minsplit:

  Smallest node that is split. Default `20`. If only `minbucket` is
  given, `minsplit` is `3 * minbucket`.

- minbucket:

  Smallest number of observations in a child. Default
  `round(minsplit / 3)`.

- maxdepth:

  Largest depth of any node, the root counted as depth 0; at most 30.
  Default `30`.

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

- nthreads:

  Maximum number of threads for the initial sort and for the split
  search and partition at large nodes (one thread per about 8 000 node
  cells, observations times predictors, so small nodes stay serial) and
  for prediction on 20 000 rows or more. `0` (default) means
  `getOption("roadrunner.nthreads")` when set, else
  [`RcppParallel::defaultNumThreads()`](https://rdrr.io/pkg/RcppParallel/man/setThreadOptions.html).
  The tree is byte-identical for any value.

- tune:

  `TRUE`, the name of a search method or
  [`rr_tune_control()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune_control.md)
  to choose the settings you leave at their defaults by
  [`rr_tune()`](https://cetialphafive.github.io/roadrunner/reference/rr_tune.md);
  an argument you supply keeps your value. The search is returned in
  `$tuning`. `NULL` (default): no tuning.

## Value

An object of class `"cart"`: a list with

- `frame`:

  The tree, one row per node in depth-first order: `node` (node number),
  `var` (split variable, `"<leaf>"` for a leaf), `n`, `loss`
  (observations misclassified), `yval` (predicted class), `left` and
  `right` (the rules sending observations to the left and right child:
  `"< c"` / `">= c"` for a numeric split, otherwise the comma-separated
  levels), `cut` (numeric split point, else `NA`), `improve` (Gini
  improvement, \\n\\ times the impurity decrease), and the matrices
  `counts` and `prob` (class counts and proportions, one column per
  class).

- `classes`:

  The class labels (levels of `y`).

- `where`:

  The row of `frame` (leaf) of each training observation used in the
  fit.

- `control`:

  `cp`, `minsplit`, `minbucket`, `maxdepth`.

and the information [`predict()`](https://rdrr.io/r/stats/predict.html)
needs.

## Details

Predictors may be numeric (or logical), ordered factors or unordered
factors (character columns are treated as unordered factors). A numeric
predictor is split at the midpoint between two adjacent distinct values;
an ordered factor is split between two adjacent levels present in the
node; an unordered factor is split into two sets of levels. With two
classes the levels are ordered by their class proportion and only the
ordered splits are searched, which finds the best subset (Breiman et al.
1984); with three or more classes every subset is tried, which is
limited to factors with at most 30 levels.

**Stopping and pruning.** A node is split only if it holds at least
`minsplit` observations, its depth is below `maxdepth` (the root has
depth 0), and a split exists that leaves at least `minbucket`
observations on each side and lowers the Gini impurity. The tree is then
pruned at the scaled complexity parameter: with risk \\R\\ the number
misclassified, a split survives only if its subtree lowers the risk by
more than `cp * R(root)` per split, so `cp = 1` always gives the root
alone and `cp = 0` keeps every split that lowers the risk at all (a
negative `cp` also keeps splits that lower only the impurity). As in
rpart, this pruning is done while the tree grows: a node's complexity is
the risk decrease per split of its subtree, counting as a leaf any child
whose own complexity is smaller.

**Which side goes left.** The side whose mean class index (classes
numbered in level order) is smaller is the left child. Node numbers
follow rpart: the root is 1 and the children of node \\k\\ are \\2k\\
(left) and \\2k+1\\ (right).

**Ties.** Between equally good splits the earlier predictor (column
order) wins and, within a numeric or ordered predictor, the smaller
split point. Split scores are compared exactly, so mathematically equal
splits are recognised as ties. rpart compares the same scores in
floating point, and in a small fraction of exact ties its rounding
favours a later candidate; those trees then differ from rpart's below
the tied node. Separately, in a few trees with very small nodes
(`minbucket = 1`) rpart prunes a subtree that the rule above keeps.

**Missing values.** Surrogate splits are not implemented. Missing
predictor values are handled by `na.action` before the tree is grown:
`"impute"` (default) replaces a missing numeric value with its column
median and a missing factor value with the column's most frequent level
(both stored on the fit and reapplied by
[`predict.cart()`](https://cetialphafive.github.io/roadrunner/reference/predict.cart.md));
`"omit"` drops incomplete rows. Either way a warning is given. `NaN` and
infinite values are an error, and so is a missing class label.

## References

Breiman, L., Friedman, J. H., Olshen, R. A. and Stone, C. J. (1984).
*Classification and Regression Trees*. Wadsworth.

Therneau, T. M. and Atkinson, E. J. *An Introduction to Recursive
Partitioning Using the RPART Routines*. Vignette of the rpart package.

## Examples

``` r
fit <- cart(Species ~ ., data = iris)
fit
#> Classification tree (CART): 150 observations, 3 classes, 3 leaves
#> cp = 0.01, minsplit = 20, minbucket = 7, maxdepth = 30
#> 
#> node) rule, n, misclassified, class, (class probabilities); * = leaf
#> 
#> 1) root 150 100 setosa (0.333 0.333 0.333)
#>   2) Petal.Length < 2.45 50 0 setosa (1.000 0.000 0.000) *
#>   3) Petal.Length >= 2.45 100 50 versicolor (0.000 0.500 0.500)
#>     6) Petal.Width < 1.75 54 5 versicolor (0.000 0.907 0.093) *
#>     7) Petal.Width >= 1.75 46 1 virginica (0.000 0.022 0.978) *
head(predict(fit, iris))
#>      setosa versicolor virginica
#> [1,]      1          0         0
#> [2,]      1          0         0
#> [3,]      1          0         0
#> [4,]      1          0         0
#> [5,]      1          0         0
#> [6,]      1          0         0
table(predict(fit, iris, type = "class"), iris$Species)
#>             
#>              setosa versicolor virginica
#>   setosa         50          0         0
#>   versicolor      0         49         5
#>   virginica       0          1        45

# x / y interface, a smaller cp grows a larger tree
fit2 <- cart(iris[1:4], iris$Species, cp = 0.001, minbucket = 3)
fit2$frame[, c("node", "var", "n", "yval", "left", "right")]
#>   node          var   n       yval   left   right
#> 1    1 Petal.Length 150     setosa < 2.45 >= 2.45
#> 2    2       <leaf>  50     setosa   <NA>    <NA>
#> 3    3  Petal.Width 100 versicolor < 1.75 >= 1.75
#> 4    6 Petal.Length  54 versicolor < 4.95 >= 4.95
#> 5   12       <leaf>  48 versicolor   <NA>    <NA>
#> 6   13       <leaf>   6  virginica   <NA>    <NA>
#> 7    7       <leaf>  46  virginica   <NA>    <NA>
```
