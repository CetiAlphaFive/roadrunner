# Support vector machine: svm()

Draw the border between two groups so that the gap on both sides is as
wide as it can be. Only the points nearest the border hold it in place.

The support vector machine finds the maximum-margin separating
hyperplane in the feature space of a kernel, allowing violations at a
linear cost. The same idea gives a regression with an error-insensitive
tube.

Ringed penguins hold the border up. The dashed lines mark the edge of
the gap. Click anywhere to add a penguin and see whether the border
moves.

Support vectors are ringed; the thick line is *f*(*x*) = 0 and the
dashed lines are *f*(*x*) = ±1. The dual problem is solved again in your
browser after every change. Click to add an observation.

## How it works

Many lines can separate two groups. The support vector machine picks the
one with the most room on both sides, because it is the least likely to
trip over a new case.

Real groups overlap, so points may sit inside the gap or on the wrong
side, at a price. That price is the *cost*. A low cost gives a wide gap
and a calm border. A high cost makes the border work hard to get every
point right.

To bend the border,
[`svm()`](https://cetialphafive.github.io/roadrunner/reference/svm.md)
compares cases by *similarity* instead of by straight-line position. New
cases are judged by how much they resemble the points that hold the
border, the *support vectors*. All other points could be thrown away and
nothing would change.

With more than two groups, every pair gets its own border and they vote.
For numbers, the gap turns into a tube: errors smaller than the tube’s
width are free.

Predictors are standardised. With y_i \in \\-1, 1\\ and a feature map
\varphi, the soft-margin problem is

\min\_{w,\\ b,\\ \xi}\\ \tfrac12 \lVert w \rVert^2 + C \sum\_{i=1}^{n}
\xi_i \quad \text{subject to} \quad y_i \big( w^\top \varphi(x_i) + b
\big) \ge 1 - \xi_i, \quad \xi_i \ge 0 .

Its dual needs only the kernel k(x, x') = \varphi(x)^\top \varphi(x'):

\min\_{0 \le \alpha_i \le C,\\ y^\top \alpha = 0}\\ \tfrac12 \sum\_{i,j}
\alpha_i \alpha_j\\ y_i y_j\\ k(x_i, x_j) - \sum_i \alpha_i, \qquad f(x)
= \sum\_{i:\\ \alpha_i \> 0} \alpha_i y_i\\ k(x_i, x) + b .

Rows with \alpha_i \> 0 are the support vectors.

**Kernels.** Gaussian \exp(-\gamma \lVert x - x' \rVert^2) by default,
with \gamma = 1/p; also linear, x^\top x', and polynomial, (\gamma\\
x^\top x' + c_0)^d.

**Several classes.** One machine for each of the K(K-1)/2 pairs,
combined by voting.

**Regression.** The loss is \max(0, \|y - f(x)\| - \varepsilon), with
\varepsilon = 0.1 on the standardised response.

**Algorithm.** Sequential minimal optimisation: each step solves exactly
for two multipliers, chosen by second-order information (Fan, Chen and
Lin 2005), until the largest violation of the optimality conditions is
at most `tol`. The problem, its defaults and its stopping rule are those
of LIBSVM. The decrease at every step and the bound on the remaining gap
are [proved in
Lean](https://github.com/CetiAlphaFive/roadrunner/blob/main/dev/lean/core/README-svm.md).

**Probabilities.** `probability = TRUE` fits a logistic curve to
cross-validated decision values (Platt scaling), for two classes.

## Real data: which letter is it?

20,000 capital letters in 20 fonts, squashed and stretched at random.
Each one is described by 16 numbers, such as its width and where the ink
sits. We learn from 5,000 and read the other 15,000.

Sixteen integer features of 20,000 distorted images of capital letters
in 20 fonts (Frey and Slate 1991). Training on 5,000 rows, with 26 \cdot
25 / 2 = 325 pairwise machines. Misclassification rate on the other
15,000:

``` r

library(roadrunner)
data(LetterRecognition, package = "mlbench")
set.seed(1)
train <- sample(nrow(LetterRecognition), 5000)
test  <- LetterRecognition[-train, ]

fit   <- svm(lettr ~ ., data = LetterRecognition[train, ])
sharp <- svm(lettr ~ ., data = LetterRecognition[train, ], cost = 10, gamma = 0.1)
lines <- lda(lettr ~ ., data = LetterRecognition[train, ])

# share of letters read wrong
c(lda = mean(predict(lines, test, type = "class") != test$lettr),
  `svm, default` = mean(predict(fit, test) != test$lettr),
  `svm, higher cost` = mean(predict(sharp, test) != test$lettr))
#>              lda     svm, default svm, higher cost 
#>          0.30107          0.10553          0.05973
```

![Bars for the pairs of letters most often
confused.](svm_files/figure-html/unnamed-chunk-3-1.png)

Straight borders get almost a third of the letters wrong. Curved ones,
with a higher cost and sharper similarity, miss about one in seventeen.
The leftover mistakes are ones you might make too.

Linear boundaries are inadequate here. The values C = 10 and \gamma =
0.1 were picked by hand for illustration; the search in `tune = TRUE` is
the principled way to set them.

## Real data: the fat in meat

The same infrared scans as on the [lasso
page](https://cetialphafive.github.io/roadrunner/articles/learners/enet.md),
with the same samples held out. The task is to guess the fat.

The near-infrared spectra of the [penalised regression
page](https://cetialphafive.github.io/roadrunner/articles/learners/enet.md),
with the same split. Root mean squared error on 55 held-out samples, in
percentage points of fat:

``` r

data(meats, package = "modeldata")
x <- as.matrix(meats[1:100])
set.seed(3)
train <- sample(nrow(x), 160)
rmse <- function(fit) sqrt(mean((predict(fit, x[-train, ]) - meats$fat[-train])^2))

first    <- svm(x[train, ], meats$fat[train])
searched <- svm(x[train, ], meats$fat[train], tune = rr_tune_control(seed = 1))
c(default = rmse(first), tuned = rmse(searched))
#> default   tuned 
#>   8.401   2.923

str(searched$tuning$best)
#> List of 3
#>  $ cost   : num 300
#>  $ gamma  : num 0.00809
#>  $ epsilon: num 0.01
```

The defaults do badly here and tuning rescues them, mostly by raising
the cost. The right cost and bendiness depend on the data, so make a
habit of `tune = TRUE`.

The signal lies in small contrasts between highly correlated channels.
At C = 1 the fit is heavily over-smoothed. The search keeps \gamma near
its default of 1/p, raises the cost to its upper limit and narrows the
tube. This is one split and 55 test samples.

## On every dataset we tried

Each dot is one real dataset. Point at a dot to see which.

Out-of-sample error on each dataset, against the reference
implementation. Point at a dot for details.

The `e1071` package wraps LIBSVM, the standard program for this job. The
two solve the same problem with the same settings, so the dots should
sit on the line. Nearly all of them do.

Both solve the same convex problem with the same defaults, so the errors
should coincide up to the stopping tolerance and the resolution of tied
votes.

## Does tuning help?

Add `tune = TRUE` and
[`svm()`](https://cetialphafive.github.io/roadrunner/reference/svm.md)
tries other values for the cost, the bendiness and, for numbers, the
width of the tube for you. On 60 real datasets, that cut the error by
more than 5% on 30 and raised it by more than 5% on 7. [Replay the
searches](https://cetialphafive.github.io/roadrunner/articles/learners/tuning.md).

`svm(..., tune = TRUE)` searches C, \gamma and, for a numeric response,
\varepsilon. On 60 benchmark datasets, held-out error fell by more than
5% on 30 and rose by more than 5% on 7; the geometric mean of the ratio
of tuned to default error is 0.72. Method and results: [hyperparameter
tuning](https://cetialphafive.github.io/roadrunner/articles/learners/tuning.md).

## When to use it

- **Good for** telling groups apart when the border is curved, with up
  to some tens of thousands of rows, and for tables with more columns
  than rows.
- **Look elsewhere** for a model you can read, try
  [`ares()`](https://cetialphafive.github.io/roadrunner/articles/learners/ares.md)
  or
  [`cart()`](https://cetialphafive.github.io/roadrunner/articles/learners/cart.md).
  For chances rather than yes or no,
  [`logreg()`](https://cetialphafive.github.io/roadrunner/articles/learners/logreg.md)
  and
  [`frf()`](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md)
  are more direct. Useless columns blur the similarity, and a
  [forest](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md)
  minds them less.

- **Suited to** classification with smooth nonlinear boundaries, and to
  p \> n with a linear kernel. Memory grows with the number of support
  vectors, and time faster than linearly in n.
- **Consider alternatives** when calibrated probabilities are the
  target, since the hinge loss does not estimate them, or when there are
  many irrelevant predictors, as an isotropic kernel weights all of them
  equally.
  [`krls()`](https://cetialphafive.github.io/roadrunner/articles/learners/krls.md)
  uses the same kernel with squared error and adds marginal effects.

## Sources

- Cortes, C. and Vapnik, V. (1995). Support-vector networks. *Machine
  Learning*, 20(3), 273–297.
  [doi:10.1007/BF00994018](https://doi.org/10.1007/BF00994018)
- Chang, C.-C. and Lin, C.-J. (2011). LIBSVM: a library for support
  vector machines. *ACM Transactions on Intelligent Systems and
  Technology*, 2(3), 27.
  [doi:10.1145/1961189.1961199](https://doi.org/10.1145/1961189.1961199)
- Frey, P. W. and Slate, D. J. (1991). Letter recognition using
  Holland-style adaptive classifiers. *Machine Learning*, 6(2), 161–182.
  [doi:10.1007/BF00114162](https://doi.org/10.1007/BF00114162)

- Boser, B. E., Guyon, I. M. and Vapnik, V. N. (1992). A training
  algorithm for optimal margin classifiers. *Proceedings of the Fifth
  Annual Workshop on Computational Learning Theory*, 144–152.
  [doi:10.1145/130385.130401](https://doi.org/10.1145/130385.130401)
- Fan, R.-E., Chen, P.-H. and Lin, C.-J. (2005). Working set selection
  using second order information for training support vector machines.
  *Journal of Machine Learning Research*, 6, 1889–1918.
  [jmlr.org/papers/v6/fan05a](https://www.jmlr.org/papers/v6/fan05a.html)
- Lin, H.-T., Lin, C.-J. and Weng, R. C. (2007). A note on Platt’s
  probabilistic outputs for support vector machines. *Machine Learning*,
  68(3), 267–276.
  [doi:10.1007/s10994-007-5018-6](https://doi.org/10.1007/s10994-007-5018-6)

- Help page:
  [`?svm`](https://cetialphafive.github.io/roadrunner/reference/svm.md)
