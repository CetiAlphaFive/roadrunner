# Classification tree: cart()

Twenty questions with your data. One tree of yes-or-no questions that
anybody can follow on paper.

Can you beat cart()? Click in the plot to cut a region in two, and sort
the penguins with as few cuts as you can.

## How it works

Try every possible yes-or-no question about every column, and ask the
one that leaves the two groups most pure. Then do the same inside each
group, and keep going.

A tree that keeps asking ends up memorising the data. So
[`cart()`](https://cetialphafive.github.io/roadrunner/reference/cart.md)
cuts back every branch that does not improve the sorting by at least
`cp`, a small share of the whole.

## Real data: whose arrowhead is it?

Ninety-one stone points from Fort Hood, Texas, sorted by archaeologists
into five types.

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

## Real data: who quits?

1470 employees, 30 facts about each. IBM made this dataset up to teach
with, so read it as an exercise.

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

## On every dataset we tried

Each dot is one real dataset. Point at a dot to see which.

On complete data
[`cart()`](https://cetialphafive.github.io/roadrunner/reference/cart.md)
grows the same tree as rpart, so the dots sit on the line.

## When to use it

- **Good for** rules people must follow by hand, and a first look at
  messy data with many factors.
- **Look elsewhere** when accuracy matters most. A single tree jumps
  around when the data change a little; a
  [forest](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md)
  averages that away.

## Sources

- Breiman, L., Friedman, J. H., Olshen, R. A. and Stone, C. J. (1984).
  *Classification and Regression Trees*. Wadsworth.
  [doi:10.1201/9781315139470](https://doi.org/10.1201/9781315139470)
- Penguins: Gorman, K. B., Williams, T. D. and Fraser, W. R. (2014).
  Ecological sexual dimorphism and environmental variability within a
  community of Antarctic penguins. *PLoS ONE*, 9(3), e90081.
  [doi:10.1371/journal.pone.0090081](https://doi.org/10.1371/journal.pone.0090081)
- Help page:
  [`?cart`](https://cetialphafive.github.io/roadrunner/reference/cart.md)
