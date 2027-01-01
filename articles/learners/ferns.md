# Random ferns: ferns()

Hundreds of tiny random quizzes, each asking a handful of questions
picked with no thought at all. It sounds silly, it is extremely quick,
and it often works.

Random ferns are an ensemble of semi-naive Bayes classifiers. Each fern
is a full joint distribution over a few random binary tests, and the
ferns are combined as if they were conditionally independent given the
class.

One fern asks the same few random questions of every penguin. The dashed
lines are its questions. Add more ferns.

Each fern partitions the plane by a few random axis-aligned thresholds
(dashed for up to three ferns) and stores class scores per cell. The
ensemble averages the scores over ferns.

## How it works

A tree works hard to find a good question and asks different questions
in each branch. A *fern* picks, say, five questions at random and asks
all of them of everybody. Five yes-or-no answers sort the rows into 32
boxes, and the fern notes how common each class is in each box.

One fern is hopeless. To combine hundreds, add up their log-odds, as if
each were an independent witness. There is no searching, so fitting
takes almost no time.

Ferns were invented to recognise points in video as it plays.

A fern k of depth D consists of D binary tests, each on a random
predictor at a random threshold (or a random subset of levels), chosen
without reference to the response. Together they send x to one of 2^D
leaves, \ell_k(x). By default there are 500 ferns with D = 5.

Under equal class priors and conditional independence of the ferns given
the class,

\log \Pr(Y = c \mid x) = \text{const} + \sum\_{k} \log \Pr\big(
\ell_k(x) \mid Y = c \big).

Independence is assumed between ferns but not among the tests within
one, hence *semi-naive* Bayes. With n\_{\ell c} the bootstrap rows of
class c in leaf \ell, n\_\ell and n_c the margins, n the total and C the
number of classes, the leaf scores are

S_k(\ell, c) = \log \frac{n\_{\ell c} + 1}{n\_\ell + C} - \log
\frac{n_c + 1}{n + C}, \qquad \hat y(x) = \operatorname\*{arg\\max}\_{c}
\frac{1}{K} \sum\_{k=1}^{K} S_k\big( \ell_k(x), c \big).

The second term divides out the class frequencies, so the classifier
acts as if all classes were equally likely. Each fern is fitted to a
bootstrap sample, and the rows it omits give an out-of-bag error.
Nothing is optimised, so the cost of fitting is linear in n K D.

## Real data: what ails this soybean plant?

683 plants, 35 symptoms, 19 diseases, and plenty of gaps.

683 plants, 35 categorical predictors with missing values, 19 diseases.
Test misclassification rate, and that of the majority-class rule:

``` r

library(roadrunner)
data(Soybean, package = "mlbench")
set.seed(1)
test <- sample(nrow(Soybean), 200)

fit <- ferns(Class ~ ., data = Soybean[-test, ], seed = 1)
mean(predict(fit, Soybean[test, ]) != Soybean$Class[test])   # share wrong
#> [1] 0.26

commonest <- names(which.max(table(Soybean$Class[-test])))
mean(Soybean$Class[test] != commonest)                       # always naming that one
#> [1] 0.875
```

Longer quizzes are not better here. This is the share wrong on rows that
each fern never saw:

Out-of-bag error as a function of the depth D:

``` r

sapply(c(`3` = 3, `5` = 5, `8` = 8, `11` = 11), function(d)
  ferns(Class ~ ., data = Soybean[-test, ], depth = d, seed = 1)$oob_error)
#>      3      5      8     11 
#> 0.1263 0.1677 0.2795 0.5176
```

Eleven questions make 2,048 boxes for fewer than 500 plants. Most boxes
are empty, and an empty box knows nothing.

At D = 11 there are 2,048 leaves for fewer than 500 rows. Most counts
n\_{\ell c} are zero, and the add-one smoothing dominates the scores.

## Real data: reading radar echoes

Antennas in Labrador listened for structure in the ionosphere. Is an
echo “good” or “bad”?

Returns from a phased-array radar in Goose Bay, Labrador. The classes
are “good” (evidence of structure in the ionosphere) and “bad”.
Out-of-bag misclassification rates:

``` r

data(Ionosphere, package = "mlbench")
d <- Ionosphere[-(1:2)]
fit <- ferns(Class ~ ., data = d, seed = 1)
forest <- frf(Class ~ ., data = d, seed = 1)
c(ferns = fit$oob_error, forest = forest$prediction.error)   # on rows each part never saw
#>   ferns  forest 
#> 0.06553 0.06553
```

## On every dataset we tried

Each dot is one real dataset. Point at a dot to see which.

Out-of-sample error on each dataset, against the reference
implementation. Point at a dot for details.

## Does tuning help?

Add `tune = TRUE` and
[`ferns()`](https://cetialphafive.github.io/roadrunner/reference/ferns.md)
tries other numbers of questions per fern for you. On 25 real datasets,
that cut the error by more than 5% on 7 and raised it by more than 5% on
2. [Replay the
searches](https://cetialphafive.github.io/roadrunner/articles/learners/tuning.md).

`ferns(..., tune = TRUE)` searches the depth D from 1 to 10 on the
out-of-bag error. On 25 benchmark datasets, held-out error fell by more
than 5% on 7 and rose by more than 5% on 2; the geometric mean of the
ratio of tuned to default error is 0.92. Method and results:
[hyperparameter
tuning](https://cetialphafive.github.io/roadrunner/articles/learners/tuning.md).

## When to use it

- **Good for** many classes, many columns and little time, or as a quick
  check that there is any signal.
- **Look elsewhere** when a few columns carry all the signal, since
  random questions will mostly miss them. Use a
  [forest](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md).

- **Suited to** many classes and many moderately informative predictors
  when speed matters.
- **Consider alternatives** when the signal is sparse, since random
  tests rarely hit the relevant predictors
  ([`frf()`](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md)),
  or when class frequencies are unequal and overall accuracy is the
  target, because of the implied uniform prior.

## Sources

- Özuysal, M., Calonder, M., Lepetit, V. and Fua, P. (2010). Fast
  keypoint recognition using random ferns. *IEEE Transactions on Pattern
  Analysis and Machine Intelligence*, 32(3), 448–461.
  [doi:10.1109/TPAMI.2009.23](https://doi.org/10.1109/TPAMI.2009.23)
- Kursa, M. B. (2014). rFerns: an implementation of the random ferns
  method for general-purpose machine learning. *Journal of Statistical
  Software*, 61(10).
  [doi:10.18637/jss.v061.i10](https://doi.org/10.18637/jss.v061.i10)
- Help page:
  [`?ferns`](https://cetialphafive.github.io/roadrunner/reference/ferns.md)
