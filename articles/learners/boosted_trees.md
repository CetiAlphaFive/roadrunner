# Boosted trees: boosted_trees()

A long line of small trees, each one fixing a little of what the earlier
ones got wrong. Often the most accurate choice for tables, and this one
takes categories as they are.

Gradient boosting fits an additive ensemble of trees by functional
gradient descent. boosted_trees() uses symmetric (oblivious) trees,
Newton leaf values and ordered target statistics for categorical
predictors, following CatBoost.

Press play and watch the trees pile up. The blue error keeps falling,
but the gold one, on points held back, stops falling and creeps back up.
That is overfitting.

Least-squares gradient boosting with ordinary regression trees. Training
error falls steadily, while held-out error passes through a minimum; the
gap measures overfitting.

## How it works

Begin with the average. Fit a small tree to the errors, add a small
share of it, work out the new errors, and repeat hundreds of times. The
share is the *learning rate*: smaller steps need more trees but usually
end up better.

The figure above uses plain trees.
[`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md)
follows CatBoost and differs in two ways:

- **Symmetric trees.** Every branch at the same depth asks the same
  question. That makes each tree weaker but steadier, and very quick to
  use.
- **Categories without cheating.** A category such as a verb is replaced
  by the average outcome of the rows with that verb. Done carelessly, a
  row would see its own answer. So the rows are put in random order, and
  each one only uses the rows before it.

The model is a sum of trees, F_M(x) = F_0 + \eta \sum\_{m=1}^{M} h_m(x),
with learning rate \eta. At step m the loss L gives every row a negative
gradient and a curvature,

g_i = - \frac{\partial L(y_i, F)}{\partial F} \bigg\|\_{F\_{m-1}(x_i)},
\qquad H_i = \frac{\partial^2 L(y_i, F)}{\partial F^2}
\bigg\|\_{F\_{m-1}(x_i)} .

For squared error g_i = y_i - F\_{m-1}(x_i) and H_i = 1. For the
logistic loss g_i = y_i - p_i and H_i = p_i (1 - p_i).

**Symmetric trees.** Every node at a given depth shares one split, so a
tree of depth D (six by default) is a lookup table with 2^D leaves.
Splits are chosen greedily by a cosine similarity between the gradients
and the regularised leaf values.

**Leaf values.** A regularised Newton step, with \lambda equal to
`l2_leaf_reg` (three by default):

h_m(x) = \frac{\sum\_{i \in \ell(x)} g_i}{\sum\_{i \in \ell(x)} H_i +
\lambda} .

**Ordered target statistics.** A category is encoded by the mean of a
binary target t among earlier rows of a random permutation \pi,

\hat x_i = \frac{\sum\_{\pi(j) \< \pi(i)} \mathbf{1}\\x_j = x_i\\\\
t_j + a}{\sum\_{\pi(j) \< \pi(i)} \mathbf{1}\\x_j = x_i\\ + 1}, \qquad a
\in \\0, \tfrac12, 1\\,

which keeps the row’s own response out of its encoding. Here t_j
indicates the class, or a numeric response above its median.
Combinations of categorical predictors are encoded in the same way.

## Real data: “give him the book” or “give the book to him”?

English offers both, and speakers choose without thinking. Linguists
recorded 3,263 choices, with the verb (75 of them), the lengths of the
phrases and more.

3,263 realisations of the dative: a noun phrase (*give him the book*) or
a prepositional phrase (*give the book to him*). The predictor for the
verb has 75 levels. Speaker identifiers are removed. Test
misclassification rate:

``` r

library(roadrunner)
data(dative, package = "languageR")
talk <- droplevels(subset(dative, select = -Speaker))
set.seed(1)
test <- sample(nrow(talk), 800)

fit <- boosted_trees(RealizationOfRecipient ~ ., data = talk[-test, ], seed = 1)
guess <- predict(fit, talk[test, ], type = "class")
truth <- talk$RealizationOfRecipient[test]
# share wrong
c(`always the commoner form` = mean(truth != "NP"), boosted_trees = mean(guess != truth))
#> always the commoner form            boosted_trees 
#>                  0.24750                  0.06375
```

![Bars for the most important predictors of the
choice.](boosted_trees_files/figure-html/unnamed-chunk-3-1.png)

## Real data: house prices

``` r

data(ames, package = "modeldata")
ames <- as.data.frame(ames); ames$Sale_Price <- log(ames$Sale_Price)
set.seed(1)
test <- sample(nrow(ames), 700)
off <- function(p) sqrt(mean((p - ames$Sale_Price[test])^2))

forest <- frf(Sale_Price ~ ., data = ames[-test, ], seed = 1)
boost  <- boosted_trees(Sale_Price ~ ., data = ames[-test, ], seed = 1)
c(frf = off(predict(forest, ames[test, ])$predictions), boosted_trees = off(predict(boost, ames[test, ])))
#>           frf boosted_trees 
#>        0.1411        0.1246
```

These are errors on the log scale, so 0.10 means roughly 10% of the
price.

Root mean squared error of log price on 700 held-out sales.

## On every dataset we tried

Each dot is one real dataset. Point at a dot to see which.

Out-of-sample error on each dataset, against the reference
implementation. Point at a dot for details.

Read this one with care.
[`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md)
ran with its defaults, 1,000 trees. xgboost ran untuned with 100 trees
at a learning rate of 0.1, and with categories turned into 0/1 columns.
A tuned xgboost would do better.

Not a like-for-like comparison.
[`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md)
ran with its defaults (1,000 trees). xgboost ran untuned, with 100 trees
at \eta = 0.1 and one-hot encoded factors. A tuned xgboost would do
better.

## Does tuning help?

Add `tune = TRUE` and
[`boosted_trees()`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md)
tries other learning rates, tree depths and penalties for you. On 50
real datasets, that cut the error by more than 5% on 24 and raised it by
more than 5% on 5. [Replay the
searches](https://cetialphafive.github.io/roadrunner/articles/learners/tuning.md).

`boosted_trees(..., tune = TRUE)` searches the learning rate, depth,
`l2_leaf_reg`, `random_strength`, `subsample` and `rsm` by
cross-validation; the number of trees is found within each trial. On 50
benchmark datasets, held-out error fell by more than 5% on 24 and rose
by more than 5% on 5; the geometric mean of the ratio of tuned to
default error is 0.87. Method and results: [hyperparameter
tuning](https://cetialphafive.github.io/roadrunner/articles/learners/tuning.md).

## When to use it

- **Good for** accuracy on tables with a few hundred rows or more, and
  for categories with many levels.
- **Look elsewhere** for very small data
  ([`krls()`](https://cetialphafive.github.io/roadrunner/articles/learners/krls.md),
  [`bart()`](https://cetialphafive.github.io/roadrunner/articles/learners/bart.md))
  or a model to read aloud
  ([`cart()`](https://cetialphafive.github.io/roadrunner/articles/learners/cart.md)).

- **Suited to** prediction with interactions, and with high-cardinality
  categorical predictors. Tune the number of iterations, the learning
  rate and the depth on held-out data.
- **Consider alternatives** for very small n
  ([`krls()`](https://cetialphafive.github.io/roadrunner/articles/learners/krls.md),
  [`bart()`](https://cetialphafive.github.io/roadrunner/articles/learners/bart.md)),
  for interval estimates
  ([`bart()`](https://cetialphafive.github.io/roadrunner/articles/learners/bart.md))
  or for an explicit rule
  ([`cart()`](https://cetialphafive.github.io/roadrunner/articles/learners/cart.md)).
  Like all trees with constant leaves, it does not extrapolate.

## Sources

- Friedman, J. H. (2001). Greedy function approximation: a gradient
  boosting machine. *Annals of Statistics*, 29(5), 1189–1232.
  [doi:10.1214/aos/1013203451](https://doi.org/10.1214/aos/1013203451)
- Prokhorenkova, L., Gusev, G., Vorobev, A., Dorogush, A. V. and
  Gulin, A. (2018). CatBoost: unbiased boosting with categorical
  features. *Advances in Neural Information Processing Systems*, 31.
  [arXiv:1706.09516](https://arxiv.org/abs/1706.09516)
- Data: Bresnan, J., Cueni, A., Nikitina, T. and Baayen, R. H. (2007).
  Predicting the dative alternation. In *Cognitive Foundations of
  Interpretation*, 69–94. Royal Netherlands Academy of Arts and
  Sciences.
- Help page:
  [`?boosted_trees`](https://cetialphafive.github.io/roadrunner/reference/boosted_trees.md)
