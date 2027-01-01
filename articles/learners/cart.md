# Classification tree: cart()

Twenty questions with your data. One tree of yes-or-no questions that
anybody can follow on paper.

Classification and regression trees (CART) partition the predictor space
by recursive binary splits. cart() grows a classification tree with the
Gini index and prunes it by cost complexity.

Can you beat cart()? Click in the plot to cut a region in two, and sort
the penguins with as few cuts as you can.

Grow a partition by hand: each click splits the rectangle under the
pointer. Compare training misclassifications and number of leaves with
those of cart().

## How it works

Try every possible yes-or-no question about every column, and ask the
one that leaves the two groups most pure. Then do the same inside each
group, and keep going.

A tree that keeps asking ends up memorising the data. So
[`cart()`](https://cetialphafive.github.io/roadrunner/reference/cart.md)
cuts back every branch that does not improve the sorting by at least
`cp`, a small share of the whole.

For a node t with n_t observations and class proportions \hat p\_{tk},
the Gini impurity is i(t) = 1 - \sum_k \hat p\_{tk}^2. Among all splits
of t into t_L and t_R, the tree takes the one with the largest decrease

\Delta = n_t\\ i(t) - n\_{t_L} i(t_L) - n\_{t_R} i(t_R) .

Numeric predictors split at x_j \< c, and unordered factors into two
sets of levels. Nodes with fewer than 20 observations are not split, and
every leaf keeps at least 7.

**Pruning.** With R(T) the number of training errors of a subtree and
\lvert T \rvert its number of leaves, the retained tree minimises the
cost-complexity criterion

R\_\alpha(T) = R(T) + \alpha \lvert T \rvert, \qquad \alpha =
\texttt{cp} \cdot R(\text{root}),

with `cp = 0.01` by default. Among minimisers the smallest tree is
taken, up to rare differences in rpart’s recursion that
[`cart()`](https://cetialphafive.github.io/roadrunner/reference/cart.md)
follows. The prediction in a leaf is its vector of class proportions,
and its majority class.

## Real data: whose arrowhead is it?

Ninety-one stone points from Fort Hood, Texas, sorted by archaeologists
into five types.

Dart points from Fort Hood, Texas, in five archaeological types,
described by six size measurements. One of the 91 has a missing value
and is dropped.

``` r

library(roadrunner)
data(DartPoints, package = "archdata")
sizes <- c("Name", "Length", "Width", "Thickness", "J.Width", "H.Length", "Weight")
points <- na.omit(DartPoints[sizes])

fit <- cart(Name ~ ., data = points)
fit
#> Classification tree (CART): 90 observations, 5 classes, 5 leaves
#> cp = 0.01, minsplit = 20, minbucket = 7, maxdepth = 30
#> 
#> node) rule, n, misclassified, class, (class probabilities); * = leaf
#> 
#> 1) root 90 59 Pedernales (0.311 0.111 0.344 0.122 0.111)
#>   2) Width < 20.75 38 12 Darl (0.684 0.105 0.026 0.105 0.079)
#>     4) H.Length < 14.45 31 6 Darl (0.806 0.129 0.000 0.032 0.032) *
#>     5) H.Length >= 14.45 7 4 Travis (0.143 0.000 0.143 0.429 0.286) *
#>   3) Width >= 20.75 52 22 Pedernales (0.038 0.115 0.577 0.135 0.135)
#>     6) H.Length < 10.6 7 1 Ensor (0.000 0.857 0.143 0.000 0.000) *
#>     7) H.Length >= 10.6 45 16 Pedernales (0.044 0.000 0.644 0.156 0.156)
#>       14) Width >= 22.5 31 7 Pedernales (0.032 0.000 0.774 0.000 0.194) *
#>       15) Width < 22.5 14 7 Travis (0.071 0.000 0.357 0.500 0.071) *
```

Each line is one question, and a star marks a final answer. Measure the
width first, then the length of the haft (the part that was tied to the
shaft).

Each row gives the split, node size, training errors, majority class and
class proportions; an asterisk marks a terminal node. Maximum width is
split first, then haft length.

## Real data: who quits?

1470 employees, 30 facts about each. IBM made this dataset up to teach
with, so read it as an exercise.

1470 simulated employee records (IBM), 30 predictors, 400 held out. The
positive class is rare.

``` r

data(attrition, package = "modeldata")
set.seed(1)
test <- sample(nrow(attrition), 400)

tree   <- cart(Attrition ~ ., data = attrition[-test, ])
forest <- frf(Attrition ~ ., data = attrition[-test, ], seed = 1)

wrong <- function(p) mean(p != attrition$Attrition[test])
c(`always say no` = wrong("No"),
  tree            = wrong(predict(tree, attrition[test, ], type = "class")),
  forest          = wrong(predict(forest, attrition[test, ])$predictions))
#> always say no          tree        forest 
#>        0.1575        0.1750        0.1325
```

The single tree does worse than saying “nobody quits”, because its
deeper questions picked up noise. The forest does better than both.
Lower accuracy is the price of a model you can read.

The pruned tree has a higher test error than the majority-class rule, so
its splits do not generalise here. The forest, which averages over
trees, does slightly better than the rule. With a class this unbalanced,
a proper scoring rule would be more informative than the error rate.

## On every dataset we tried

Each dot is one real dataset. Point at a dot to see which.

Out-of-sample error on each dataset, against the reference
implementation. Point at a dot for details.

On complete data
[`cart()`](https://cetialphafive.github.io/roadrunner/reference/cart.md)
grows the same tree as rpart, so the dots sit on the line.

On complete data both grow the same tree, except for rare exact ties in
the split criterion. Surrogate splits for missing values are not
implemented in
[`cart()`](https://cetialphafive.github.io/roadrunner/reference/cart.md).

## Does tuning help?

Add `tune = TRUE` and
[`cart()`](https://cetialphafive.github.io/roadrunner/reference/cart.md)
tries other sizes of tree for you. On 25 real datasets, that cut the
error by more than 5% on 8 and raised it by more than 5% on 2. [Replay
the
searches](https://cetialphafive.github.io/roadrunner/articles/learners/tuning.md).

`cart(..., tune = TRUE)` searches `cp`, `minsplit` and `maxdepth` by
cross-validation. On 25 benchmark datasets, held-out error fell by more
than 5% on 8 and rose by more than 5% on 2; the geometric mean of the
ratio of tuned to default error is 0.96. Method and results:
[hyperparameter
tuning](https://cetialphafive.github.io/roadrunner/articles/learners/tuning.md).

## When to use it

- **Good for** rules people must follow by hand, and a first look at
  messy data with many factors.
- **Look elsewhere** when accuracy matters most. A single tree jumps
  around when the data change a little; a
  [forest](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md)
  averages that away.

- **Suited to** problems that need an explicit decision rule, and to
  describing interactions. Splits on numeric predictors are invariant to
  monotone transformations of them, apart from where between two values
  the cut falls.
- **Consider alternatives** when prediction is the goal. Trees have high
  variance, which
  [`frf()`](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md)
  reduces by averaging.

## Sources

- Breiman, L., Friedman, J. H., Olshen, R. A. and Stone, C. J. (1984).
  *Classification and Regression Trees*. Wadsworth.
  [doi:10.1201/9781315139470](https://doi.org/10.1201/9781315139470)
- Penguins: Gorman, K. B., Williams, T. D. and Fraser, W. R. (2014).
  Ecological sexual dimorphism and environmental variability within a
  community of Antarctic penguins. *PLoS ONE*, 9(3), e90081.
  [doi:10.1371/journal.pone.0090081](https://doi.org/10.1371/journal.pone.0090081)

- Therneau, T. and Atkinson, E. *An introduction to recursive
  partitioning using the rpart routines*. Vignette of the R package
  [rpart](https://cran.r-project.org/package=rpart).

- Help page:
  [`?cart`](https://cetialphafive.github.io/roadrunner/reference/cart.md)
