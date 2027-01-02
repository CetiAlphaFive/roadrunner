# Neural network: mlp()

Take a handful of simple bends, add them up, and nudge every one of
them, over and over, until the sum fits the data. That is a small neural
network.

A multilayer perceptron composes affine maps with a fixed nonlinearity.
All weights are estimated jointly by minimising a penalised loss, with
gradients from back-propagation.

Press play to watch the network learn. The thin curves are its units,
and the blue curve is their sum. It learns from the solid points; the
hollow ones are held back.

One hidden layer trained by L-BFGS in your browser. Thin curves are the
weighted hidden units, the blue curve their sum plus the output bias.
Solid points are the training set, hollow points the held-out half.

## How it works

Each *unit* takes a weighted sum of the columns and bends it: flat up to
some point, then a slope. One unit can’t do much. Add up a hundred, each
bending somewhere else and in another direction, and you can draw almost
any shape.

Training starts from small random weights. Then it repeats two steps:
see how the error would change if each weight moved a little, and move
them all a bit the right way. The first step has a famous shortcut,
*back-propagation*, which gets every answer in one sweep.

A small penalty on large weights keeps the shape calm. Because the start
is random, two runs give slightly different networks, so set a `seed`.

With L hidden layers, h_0 = x and activation \sigma applied to each
element,

h_l = \sigma\big( W_l h\_{l-1} + b_l \big), \quad l = 1, \dots, L,
\qquad \eta(x) = W\_{L+1} h_L + b\_{L+1} .

The default is one layer of 100 rectified linear units, \sigma(z) =
\max(0, z); also tanh, logistic and identity. The output \eta is the
mean for a numeric response, the log-odds for two classes, and the input
of a softmax for more. The weights minimise

J(W, b) = \frac1n \left\[ \sum\_{i=1}^{n} \ell\big( y_i, \eta(x_i)
\big) + \frac{\alpha}{2} \sum\_{l} \lVert W_l \rVert_F^2 \right\],

where \ell is half the squared error or the negative log-likelihood, and
\alpha = 1 by default (with Adam, the batch size over n, which acts on a
row as strongly, because Adam applies the penalty once per batch).
Biases are not penalised. Predictors and a numeric response are
standardised.

**Algorithm.** J is not convex, so the fit is a low point that depends
on the random starting weights (Glorot and Bengio’s uniform rule).
Gradients come from back-propagation. Up to 20,000 rows the optimiser is
L-BFGS with a backtracking line search and at most 200 iterations;
beyond that it is Adam on mini-batches, with early stopping on the
training loss.

**What is proved.** In
[Lean](https://github.com/CetiAlphaFive/roadrunner/blob/main/dev/lean/core/README-mlp.md):
back-propagation returns the gradient of J (for rectified units, away
from the kink), and every L-BFGS direction points downhill. Neither says
that the minimum found is the lowest one.

## Real data: a mine or a rock?

One of the first practical tests of these networks. In 1988, Gorman and
Sejnowski bounced sonar off a metal cylinder, standing in for a mine,
and off rocks. Each echo became 60 numbers. They asked how many hidden
units it takes to tell them apart, and so can we.

Gorman and Sejnowski (1988): 208 sonar returns from a metal cylinder or
rocks, as energies in 60 frequency bands. As in their study, 13 folds
and a varying number of hidden units. Zero hidden units is penalised
logistic regression.

``` r

library(roadrunner)
data(Sonar, package = "mlbench")
set.seed(1)
fold <- sample(rep_len(1:13, nrow(Sonar)))

# share of echoes named wrong when each fold is hidden in turn
wrong <- function(units, seed) mean(unlist(lapply(1:13, function(k) {
  net <- mlp(Class ~ ., data = Sonar[fold != k, ], hidden = units, seed = seed)
  predict(net, Sonar[fold == k, ], type = "class") != Sonar$Class[fold == k]
})))
units <- c(0, 2, 3, 6, 12, 24, 100)
error <- sapply(units, function(u)
  sapply(1:5, function(s) wrong(if (u) u else integer(0), s)))
round(setNames(colMeans(error), units), 3)
#>     0     2     3     6    12    24   100 
#> 0.221 0.178 0.160 0.125 0.124 0.114 0.118
```

![The error falls as hidden units are added, and levels off at about two
dozen.](mlp_files/figure-html/unnamed-chunk-3-1.png)

The dots are five random starts. With no hidden units the network can
only draw a straight border, and it does worst. A dozen or two are
enough here. A hundred do no harm.

Points are five sets of starting weights on the same folds; the line is
their mean. Most of the gain comes with the first dozen units. Extra
width does not raise the error noticeably, though the folds are small:
one return is about half a percentage point.

## Real data: who rents a bike, and when?

Hourly bike rentals in Washington, D.C., over a year. On workdays people
ride to work and back. On days off they sleep in. Nobody tells the
network about that.

Hourly counts from the Capital Bikeshare system. The effect of the hour
depends strongly on whether it is a working day. No interaction is
specified:

``` r

data(Bikeshare, package = "ISLR2")
bikes <- transform(Bikeshare, hour = as.numeric(as.character(hr)),
                   month = as.integer(mnth))
bikes <- bikes[c("bikers", "hour", "workingday", "month", "temp",
                 "hum", "windspeed")]
set.seed(1)
test <- sample(nrow(bikes), 2000)

net  <- mlp(bikers ~ ., data = bikes[-test, ], seed = 1)
line <- ols(bikers ~ ., data = bikes[-test, ])

truth <- bikes$bikers[test]
rmse <- function(fit) sqrt(mean((predict(fit, bikes[test, ]) - truth)^2))
c(ols = rmse(line), mlp = rmse(net))   # bikes per hour
#>   ols   mlp 
#> 100.8  44.4
```

![On workdays the predicted rentals peak at 8 in the morning and around
5 in the afternoon; on days off there is one broad hump after
noon.](mlp_files/figure-html/unnamed-chunk-5-1.png)

The lines are the network, the dots are the true averages. It found the
two rush hours on workdays and the lazy afternoon on days off by itself.

Lines are predictions at the mean weather in June, points the observed
hourly means for that month. The network recovers the interaction of
hour and working day from main inputs alone.

## On every dataset we tried

Each dot is one real dataset. Point at a dot to see which.

Out-of-sample error on each dataset, against the reference
implementation. Point at a dot for details.

`nnet` is the small neural network package that comes with R. Both got
20 units, the same penalty and the same number of steps. They start from
different random weights, so the dots scatter around the line.

Both with one hidden layer of 20 logistic units, the same penalty
(\alpha = 1, which is `decay = 0.5`, or `decay = 1` for a numeric
response as `nnet` does not halve the squared error) and at most 200
iterations. `nnet` received standardised data. It also penalises the
biases, uses full BFGS and draws uniform starting weights on (-0.7,
0.7), so the two can stop at different minima. These are not the
defaults of
[`mlp()`](https://cetialphafive.github.io/roadrunner/reference/mlp.md).

## Does tuning help?

Add `tune = TRUE` and
[`mlp()`](https://cetialphafive.github.io/roadrunner/reference/mlp.md)
tries other numbers of units, penalties and shapes of the bend for you.
On 60 real datasets, that cut the error by more than 5% on 54 and raised
it by more than 5% on 2. [Replay the
searches](https://cetialphafive.github.io/roadrunner/articles/learners/tuning.md).

`mlp(..., tune = TRUE)` searches the width of one hidden layer, \alpha
and the activation. On 60 benchmark datasets, held-out error fell by
more than 5% on 54 and rose by more than 5% on 2; the geometric mean of
the ratio of tuned to default error is 0.38. Method and results:
[hyperparameter
tuning](https://cetialphafive.github.io/roadrunner/articles/learners/tuning.md).

No other learner gains this much. These runs used the network as it came
up to version 0.0.0.9119: a hundred units and hardly any penalty, so on
a small table it learned the noise too and was far too sure of itself.
The penalty it comes with is now much stronger (`alpha = 1` in place of
`0.0001`), which on 815 prediction tasks from real datasets cut its
error by about two fifths on average.

The gain is the largest of all learners. These training sets have at
most 700 rows, and the runs used the default up to version 0.0.0.9119,
\alpha = 10^{-4} (scikit-learn’s value), which leaves 100 hidden units
close to unregularised: the fit interpolates and its class probabilities
are overconfident, which the log loss punishes. The default is now
\alpha = 1; on 815 tasks from real datasets (three 70/30 splits each)
that lowered the test loss by 39% in the geometric mean, by more than 5%
on 79% of the tasks and raised it by more than 5% on 6%.

## When to use it

- **Good for** smooth patterns where columns work together, with a few
  thousand rows or more, and with `tune = TRUE` on fewer. It also adds a
  different kind of voice to a blend such as
  [`meep()`](https://cetialphafive.github.io/roadrunner/articles/learners/meep.md).
- **Look elsewhere** for a model you can read, or when you don’t want to
  fiddle.
  [`frf()`](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md)
  and
  [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/articles/learners/boosted_trees.md)
  are safer first picks on most tables. For pictures, sound and text you
  need a deep learning package.

- **Suited to** smooth regression functions with interactions, as one
  member of a stacked ensemble, and as a nuisance estimator.
- **Consider alternatives** when predictors are heavy-tailed or mostly
  irrelevant; tree ensembles are less sensitive to both. With small n,
  tuning \alpha can still help. Results vary with `seed`, and averaging
  several fits reduces that variance. There are no convolutional or
  recurrent layers, and no dropout.

## Sources

- Rumelhart, D. E., Hinton, G. E. and Williams, R. J. (1986). Learning
  representations by back-propagating errors. *Nature*, 323, 533–536.
  [doi:10.1038/323533a0](https://doi.org/10.1038/323533a0)
- Gorman, R. P. and Sejnowski, T. J. (1988). Analysis of hidden units in
  a layered network trained to classify sonar targets. *Neural
  Networks*, 1(1), 75–89.
  [doi:10.1016/0893-6080(88)90023-8](https://doi.org/10.1016/0893-6080(88)90023-8)
- Fanaee-T, H. and Gama, J. (2014). Event labeling combining ensemble
  detectors and background knowledge. *Progress in Artificial
  Intelligence*, 2, 113–127.
  [doi:10.1007/s13748-013-0040-3](https://doi.org/10.1007/s13748-013-0040-3)
  (the bike data)

- Hornik, K., Stinchcombe, M. and White, H. (1989). Multilayer
  feedforward networks are universal approximators. *Neural Networks*,
  2(5), 359–366.
  [doi:10.1016/0893-6080(89)90020-8](https://doi.org/10.1016/0893-6080(89)90020-8)
- Liu, D. C. and Nocedal, J. (1989). On the limited memory BFGS method
  for large scale optimization. *Mathematical Programming*, 45, 503–528.
  [doi:10.1007/BF01589116](https://doi.org/10.1007/BF01589116)
- Glorot, X. and Bengio, Y. (2010). Understanding the difficulty of
  training deep feedforward neural networks. *Proceedings of the 13th
  International Conference on Artificial Intelligence and Statistics*,
  249–256.
  [proceedings.mlr.press/v9/glorot10a](https://proceedings.mlr.press/v9/glorot10a.html)
- Kingma, D. P. and Ba, J. (2015). Adam: a method for stochastic
  optimization. *International Conference on Learning Representations*.
  [arXiv:1412.6980](https://arxiv.org/abs/1412.6980)

- Help page:
  [`?mlp`](https://cetialphafive.github.io/roadrunner/reference/mlp.md)
