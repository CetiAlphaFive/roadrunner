# Random ferns: ferns()

Hundreds of tiny random quizzes, each asking a handful of questions
picked with no thought at all. It sounds silly, it is extremely quick,
and it often works.

One fern asks the same few random questions of every penguin. The dashed
lines are its questions. Add more ferns.

## How it works

A tree works hard to find a good question and asks different questions
in each branch. A *fern* picks, say, five questions at random and asks
all of them of everybody. Five yes-or-no answers sort the rows into 32
boxes, and the fern notes how common each class is in each box.

One fern is hopeless. To combine hundreds, add up their log-odds, as if
each were an independent witness. There is no searching, so fitting
takes almost no time.

Ferns were invented to recognise points in video as it plays.

## Real data: what ails this soybean plant?

683 plants, 35 symptoms, 19 diseases, and plenty of gaps.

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

``` r

sapply(c(`3` = 3, `5` = 5, `8` = 8, `11` = 11), function(d)
  ferns(Class ~ ., data = Soybean[-test, ], depth = d, seed = 1)$oob_error)
#>      3      5      8     11 
#> 0.1263 0.1677 0.2795 0.5176
```

Eleven questions make 2,048 boxes for fewer than 500 plants. Most boxes
are empty, and an empty box knows nothing.

## Real data: reading radar echoes

Antennas in Labrador listened for structure in the ionosphere. Is an
echo “good” or “bad”?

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

## When to use it

- **Good for** many classes, many columns and little time, or as a quick
  check that there is any signal.
- **Look elsewhere** when a few columns carry all the signal, since
  random questions will mostly miss them. Use a
  [forest](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md).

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
