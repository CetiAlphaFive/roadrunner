# Discriminant analysis: lda(), qda()

Picture each class as a cloud of points. A new case goes to the cloud it
most likely came from. Ninety years old and still hard to beat on small,
tidy data.

Linear and quadratic discriminant analysis assign a case by the Bayes
rule under Gaussian class-conditional densities. The linear version
assumes one common covariance matrix, the quadratic version one per
class.

Drag the big round centres. Then switch to qda() and see the straight
borders bend.

Simulated Gaussian classes. Ellipses are contours at Mahalanobis
distance 2 under the estimated covariance. Move the class means, and
compare the pooled with the class-specific covariance.

## How it works

Give every class a bell-shaped cloud, with its own centre. For a new
case, work out how likely each cloud is to produce it, count how common
the class is, and name the winner.

- **[`lda()`](https://cetialphafive.github.io/roadrunner/reference/lda.md)**
  gives all clouds the same shape. The borders between classes come out
  as straight lines, and there is little to estimate.
- **[`qda()`](https://cetialphafive.github.io/roadrunner/reference/qda.md)**
  lets each cloud have its own shape. The borders curve, but every class
  needs enough rows to pin its shape down.

Let \pi_g be the prior probability of class g and X \mid G = g \sim
\mathcal{N}(\mu_g, \Sigma_g). The Bayes rule assigns x to the class with
the largest discriminant score.

**Linear**, with \Sigma_g = \Sigma for all g: the quadratic terms in x
cancel between classes, so the boundaries are hyperplanes.

\delta_g(x) = \log \hat\pi_g - \tfrac12 (x - \hat\mu_g)^\top
\hat\Sigma^{-1} (x - \hat\mu_g), \qquad \hat\Sigma = \frac{1}{n - G}
\sum\_{g=1}^{G} \sum\_{i : g_i = g} (x_i - \hat\mu_g)(x_i -
\hat\mu_g)^\top .

**Quadratic**, with a covariance matrix for each class, \hat\Sigma_g
with divisor n_g - 1:

\delta_g(x) = \log \hat\pi_g - \tfrac12 \log \lvert \hat\Sigma_g
\rvert - \tfrac12 (x - \hat\mu_g)^\top \hat\Sigma_g^{-1} (x -
\hat\mu_g).

Posterior probabilities are e^{\delta_g(x)} / \sum_h e^{\delta_h(x)}.
The priors default to the class proportions. Covariances take p(p+1)/2
parameters in
[`lda()`](https://cetialphafive.github.io/roadrunner/reference/lda.md)
and G\\p(p+1)/2 in
[`qda()`](https://cetialphafive.github.io/roadrunner/reference/qda.md),
which needs n_g \> p in every class.

**Fisher’s view.** The linear discriminants maximise between-class
relative to within-class variance, \beta^\top S_b\\ \beta / \beta^\top
S_w\\ \beta, and need no normality assumption. They span at most \min(p,
G - 1) dimensions.

## Real data: who wrote the Federalist Papers?

In 1787 and 1788, 85 essays argued for the US Constitution, all signed
“Publius”. Hamilton and Madison later both claimed twelve of them. In
1963 Mosteller and Wallace settled it by counting dull little words,
which writers use without noticing. Here are 12 of those words.

Eighty-five essays appeared in 1787–88 under the name Publius. Hamilton
and Madison both claimed twelve of them. Following Mosteller and Wallace
(1963), the predictors are the rates of 12 function words per 1,000
words. First, leave-one-out classification of the essays of known
authorship:

``` r

library(roadrunner)
essays <- HistData::Federalist_corpus
counts <- xtabs(n ~ essay + word, HistData::Federalist_markers)
rate   <- as.data.frame.matrix(1000 * counts / essays$n_words)   # per 1,000 words

known  <- essays$author %in% c("Hamilton", "Madison")
author <- factor(essays$author[known])

# check the method first: leave out each known essay in turn
words <- rate[known, ]
found <- sapply(seq_along(author), function(i) {
  fit <- lda(words[-i, ], author[-i])
  as.character(predict(fit, words[i, ], type = "class"))
})
table(written_by = author, lda_says = found)
#>           lda_says
#> written_by Hamilton Madison
#>   Hamilton       51       0
#>   Madison         0      17
```

``` r

fit <- lda(words, author)
disputed <- essays$author == "Disputed"
p <- predict(fit, rate[disputed, ])
data.frame(essay = essays$essay[disputed], Madison = round(p[, "Madison"], 3))
#>    essay Madison
#> 1     49   1.000
#> 2     50   1.000
#> 3     51   1.000
#> 4     52   1.000
#> 5     53   1.000
#> 6     54   0.999
#> 7     55   0.003
#> 8     56   1.000
#> 9     57   1.000
#> 10    58   1.000
#> 11    62   1.000
#> 12    63   1.000
```

11 of the 12 go to Madison. Historians and Mosteller and Wallace give
him all twelve, so number 55 is probably our small model’s mistake.

The rule assigns 11 of the 12 to Madison; number 55 is the exception.
Mosteller and Wallace, and most historians, attribute all twelve to
Madison. Word rates are skewed with many zeros, so the Gaussian
posterior probabilities are overconfident.

![Hamilton uses upon about three times per thousand words; Madison and
the disputed essays almost never
do.](lda_files/figure-html/unnamed-chunk-5-1.png)

One word nearly does it alone.

The rate of “upon” alone nearly separates the two authors.

## Real data: penguins

``` r

penguins <- na.omit(as.data.frame(palmerpenguins::penguins))
x <- penguins[c("bill_length_mm", "bill_depth_mm", "flipper_length_mm", "body_mass_g")]
set.seed(1)
test <- sample(nrow(x), 100)

wrong <- function(fit) sum(predict(fit, x[test, ], type = "class") != penguins$species[test])
c(lda = wrong(lda(x[-test, ], penguins$species[-test])),
  qda = wrong(qda(x[-test, ], penguins$species[-test])))
#> lda qda 
#>   0   0
```

Neither gets a single one of these 100 penguins wrong.

Both have zero misclassifications on this test set of 100; the upper
limit of an exact 95% interval for the error rate is still 3.6%.

## On every dataset we tried

Each dot is one real dataset. Point at a dot to see which.

Out-of-sample error on each dataset, against the reference
implementation. Point at a dot for details.

The same for
[`qda()`](https://cetialphafive.github.io/roadrunner/reference/qda.md):

Quadratic discriminant analysis:

Each dot is one real dataset. Point at a dot to see which.

Out-of-sample error on each dataset, against the reference
implementation. Point at a dot for details.

The methods are the same as in MASS, so the dots sit on the line.

The estimators are identical to those in MASS, so the points lie on the
diagonal.

## When to use it

- **Good for** several classes, numeric columns, and little data.
- **Look elsewhere** with more columns than rows
  ([`plda()`](https://cetialphafive.github.io/roadrunner/articles/learners/plda.md)),
  or when the classes are not cloud-shaped
  ([`frf()`](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md)).

- **Suited to** multi-class problems with numeric predictors, n \gg p,
  and roughly elliptical classes. The pooled version often does well
  even when covariances differ, since it has lower variance.
- **Consider alternatives** when p \ge n - G and \hat\Sigma is singular
  ([`plda()`](https://cetialphafive.github.io/roadrunner/articles/learners/plda.md)),
  or for strongly non-Gaussian classes
  ([`frf()`](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md)).

## Sources

- Fisher, R. A. (1936). The use of multiple measurements in taxonomic
  problems. *Annals of Eugenics*, 7(2), 179–188.
  [doi:10.1111/j.1469-1809.1936.tb02137.x](https://doi.org/10.1111/j.1469-1809.1936.tb02137.x)
- Mosteller, F. and Wallace, D. L. (1963). Inference in an authorship
  problem. *Journal of the American Statistical Association*, 58(302),
  275–309.
  [doi:10.1080/01621459.1963.10500849](https://doi.org/10.1080/01621459.1963.10500849)
- Venables, W. N. and Ripley, B. D. (2002). *Modern Applied Statistics
  with S*, 4th ed. Springer.
- Help pages:
  [`?lda`](https://cetialphafive.github.io/roadrunner/reference/lda.md),
  [`?qda`](https://cetialphafive.github.io/roadrunner/reference/qda.md)
