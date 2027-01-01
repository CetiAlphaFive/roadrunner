# MARS: ares()

A line that is allowed to bend, and finds for itself where to bend. You
still get a formula you can read.

A simulated motorcycle crash, used to test helmets. Where should the
line bend? Drag the round handles, then see what ares() found.

## How it works

The building block is a *hinge*: flat on one side of a knot, sloped on
the other.
[`ares()`](https://cetialphafive.github.io/roadrunner/reference/ares.md)
starts with a flat line and searches every column and every possible
knot for the pair of hinges that helps most. It adds them and repeats.

That leaves too many pieces, so a second pass removes the least useful
ones, as long as the fit gets better for its size. With `degree = 2`
hinges can be multiplied, so the effect of one column may depend on
another.

## Real data: how strong is this concrete?

1030 batches, with the recipe, the age, and the pressure at which a
sample broke.

``` r

library(roadrunner)
data(concrete, package = "modeldata")
set.seed(1)
test <- sample(nrow(concrete), 250)
truth <- concrete$compressive_strength[test]
rmse <- function(fit) sqrt(mean((predict(fit, concrete[test, ]) - truth)^2))   # typical error, MPa

fit <- ares(compressive_strength ~ ., data = concrete[-test, ])
pairs <- ares(compressive_strength ~ ., data = concrete[-test, ], degree = 2)
line <- ols(compressive_strength ~ ., data = concrete[-test, ])

c(`straight line` = rmse(line), ares = rmse(fit), `ares, degree 2` = rmse(pairs))
#>  straight line           ares ares, degree 2 
#>          9.856          5.560          6.147
```

Bends help a great deal. Multiplying them (`degree = 2`) did not help on
this split. Here is what the simpler model learned about age, holding
the recipe at its average:

![Concrete strength rises fast for the first weeks, then levels
off.](ares_files/figure-html/unnamed-chunk-3-1.png)

Most of the strength comes in the first weeks, and after that little
changes. Nobody told the model that; a straight line cannot say it.

## Real data: counting mackerel eggs

A survey in 1992 counted mackerel eggs at 634 stations. Which conditions
matter, and where do they stop mattering?

``` r

data(mack, package = "gamair")
eggs <- ares(log1p(egg.count) ~ b.depth + c.dist + temp.surf + lat + lon, data = mack)
summary(eggs)
#> Call:
#> ares.formula(x = log1p(egg.count) ~ b.depth + c.dist + temp.surf + 
#>     lat + lon, data = mack)
#> 
#> MARS summary:  family = gaussian 
#>   Selected: 16 of 20 forward-pass terms
#>   RSS = 318.1   GCV = 0.5546   degree = 1 
#> 
#>                term       coef
#>         (Intercept)  5.8698675
#>         h(lon--2.7)  0.5529194
#>      h(790-b.depth) -0.0018040
#>        h(lat-48.25) -0.1299626
#>        h(48.25-lat) -0.6077301
#>   h(0.25126-c.dist)  2.2192294
#>        h(lon--4.83)  0.7553391
#>        h(lat-53.25)  1.3313662
#>      h(b.depth-236) -0.0001749
#>   h(12.2-temp.surf) -2.5124541
#>        h(lat-55.73) -0.9398586
#>        h(lat-51.73) -0.6484438
#>  h(c.dist-0.449533) -0.7788521
#>       h(lon--11.73)  0.7609297
#>        h(lon--6.73) -0.4377746
#>       h(lon--13.28) -0.9288814
```

Each term reads as “from this knot on, the slope is this”.

## On every dataset we tried

Each dot is one real dataset. Point at a dot to see which.

Both follow Friedman’s recipe, with small differences in which knots
they allow, so most dots sit near the line.

## When to use it

- **Good for** patterns that bend or level off, when you still want to
  read the model.
- **Look elsewhere** for smooth curves
  ([`krls()`](https://cetialphafive.github.io/roadrunner/articles/learners/krls.md),
  [`bgam()`](https://cetialphafive.github.io/roadrunner/articles/learners/bgam.md))
  or deep mixes of many columns
  ([`boosted_trees()`](https://cetialphafive.github.io/roadrunner/articles/learners/boosted_trees.md)).

For tuning, intervals and weights, see the longer [`ares()`
guide](https://cetialphafive.github.io/roadrunner/articles/ares.md).

## Sources

- Friedman, J. H. (1991). Multivariate adaptive regression splines.
  *Annals of Statistics*, 19(1), 1–67.
  [doi:10.1214/aos/1176347963](https://doi.org/10.1214/aos/1176347963)
- Data: Yeh, I.-C. (1998). Modeling of strength of high-performance
  concrete using artificial neural networks. *Cement and Concrete
  Research*, 28(12), 1797–1808.
  [doi:10.1016/S0008-8846(98)00165-3](https://doi.org/10.1016/S0008-8846(98)00165-3)
- Crash data: Silverman, B. W. (1985). Some aspects of the spline
  smoothing approach to non-parametric regression curve fitting.
  *Journal of the Royal Statistical Society, Series B*, 47(1).
  [doi:10.1111/j.2517-6161.1985.tb01327.x](https://doi.org/10.1111/j.2517-6161.1985.tb01327.x)
- Help page:
  [`?ares`](https://cetialphafive.github.io/roadrunner/reference/ares.md)
