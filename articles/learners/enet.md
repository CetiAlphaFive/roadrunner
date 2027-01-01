# Ridge, lasso and elastic net: ridge(), lasso(), enet()

Linear regression with a price on every coefficient. It keeps models
steady when columns are many or nearly copies of each other, and the
lasso throws out the ones it does not need.

Guess the fat in meat from infrared light. Turn up the penalty and watch
the lasso drop channels one by one, while ridge keeps them all.

## How it works

Plain least squares will use any column that helps a little, even by
luck. These three add a price to the thing being minimised:

- **[`ridge()`](https://cetialphafive.github.io/roadrunner/reference/lasso.md)**
  charges for the *square* of each coefficient. All of them shrink, none
  reaches zero, and near-copies share the credit.
- **[`lasso()`](https://cetialphafive.github.io/roadrunner/reference/lasso.md)**
  charges for the *size* of each coefficient. Weak ones hit exactly
  zero, so you get a short list.
- **[`enet()`](https://cetialphafive.github.io/roadrunner/reference/enet.md)**
  mixes the two, which helps when useful columns come in groups.

How high should the price be? All three try about 100 values, hold out
part of the data for each, and keep the price that predicted best.

## Real data: what makes an email spam?

The data have 4,601 emails to one office, with the share of each word
and symbol.

``` r

library(roadrunner)
data(spam, package = "kernlab")
set.seed(1)
test <- sample(nrow(spam), 1000)

fit <- lasso(type ~ ., data = spam[-test, ], seed = 1)
mean(predict(fit, spam[test, ], type = "class") != spam$type[test])   # share wrong
#> [1] 0.08
```

`lambda.1se` is a stronger penalty that predicts about as well. These
are its heaviest words, after putting the columns on one scale:

![Bars for the ten strongest signs of spam and of normal
mail.](enet_files/figure-html/unnamed-chunk-3-1.png)

“George” and “hp” mark real mail because George Forman, who gave the
data, worked at Hewlett-Packard. Dollar signs and “remove” mark spam.

## Real data: 100 channels, 215 samples

Neighbouring infrared channels are almost identical, which makes plain
least squares wobble. Predicting fat in the samples held out of the fit,
the typical error in percentage points is:

``` r

data(meats, package = "modeldata")
x <- as.matrix(meats[1:100])
set.seed(3)
train <- sample(nrow(x), 160)
rmse <- function(fit) sqrt(mean((predict(fit, x[-train, ]) - meats$fat[-train])^2))

c(ols   = rmse(ols(x[train, ], meats$fat[train])),
  ridge = rmse(ridge(x[train, ], meats$fat[train], seed = 1)),
  lasso = rmse(lasso(x[train, ], meats$fat[train], seed = 1)))
#>   ols ridge lasso 
#> 2.734 4.193 2.971
```

Here the lasso needs 10 channels to come close to least squares on all
100. Ridge does worst: the signal sits in small differences between
neighbours, and ridge irons those out. The right penalty depends on the
data, so try more than one.

## On every dataset we tried

Each dot is one real dataset. Point at a dot to see which.

This is
[`lasso()`](https://cetialphafive.github.io/roadrunner/reference/lasso.md)
against glmnet with the same folds. The two agree closely on most
datasets.

## When to use it

- **Good for** many columns, near-duplicate columns, and short lists of
  what matters. It also fits counts, several classes and survival times
  (`family =`).
- **Look elsewhere** when the pattern bends. Try
  [`hal()`](https://cetialphafive.github.io/roadrunner/articles/learners/hal.md),
  which is a lasso over thousands of small pieces, or a
  [forest](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md).

## Sources

- Hoerl, A. E. and Kennard, R. W. (1970). Ridge regression: biased
  estimation for nonorthogonal problems. *Technometrics*, 12(1), 55–67.
  [doi:10.1080/00401706.1970.10488634](https://doi.org/10.1080/00401706.1970.10488634)
- Tibshirani, R. (1996). Regression shrinkage and selection via the
  lasso. *Journal of the Royal Statistical Society, Series B*, 58(1),
  267–288.
  [doi:10.1111/j.2517-6161.1996.tb02080.x](https://doi.org/10.1111/j.2517-6161.1996.tb02080.x)
- Zou, H. and Hastie, T. (2005). Regularization and variable selection
  via the elastic net. *Journal of the Royal Statistical Society, Series
  B*, 67(2), 301–320.
  [doi:10.1111/j.1467-9868.2005.00503.x](https://doi.org/10.1111/j.1467-9868.2005.00503.x)
- Friedman, J., Hastie, T. and Tibshirani, R. (2010). Regularization
  paths for generalized linear models via coordinate descent. *Journal
  of Statistical Software*, 33(1).
  [doi:10.18637/jss.v033.i01](https://doi.org/10.18637/jss.v033.i01)
- Help pages:
  [`?enet`](https://cetialphafive.github.io/roadrunner/reference/enet.md),
  [`?lasso`](https://cetialphafive.github.io/roadrunner/reference/lasso.md)
