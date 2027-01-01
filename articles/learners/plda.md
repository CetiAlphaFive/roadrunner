# Penalised LDA: plda()

Discriminant analysis for when columns outnumber rows, as with genes. It
finds the direction that separates the classes and drops the columns
that do not help.

Penalised linear discriminant analysis maximises Fisher's criterion with
a diagonal estimate of the within-class covariance and an L1 or
fused-lasso penalty on the discriminant vectors. It is defined for more
predictors than observations.

2,000 genes, 62 tissue samples. Turn up the penalty and see how many
genes it takes to tell tumour from healthy tissue.

2,000 genes, 62 tissue samples. Increase the L1 penalty and follow the
support of the first discriminant vector and the ten-fold
cross-validated error.

## How it works

Ordinary
[`lda()`](https://cetialphafive.github.io/roadrunner/articles/learners/lda.md)
needs to know how every pair of columns moves together. With 2,000 genes
and 62 samples there is no hope of that.

[`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md)
simplifies in two ways. It treats the columns as if they moved
independently, and it puts a price on every weight, as the
[lasso](https://cetialphafive.github.io/roadrunner/articles/learners/enet.md)
does. Columns that separate the classes only weakly get a weight of
exactly zero.

If the columns have an order, such as positions on a chromosome,
`penalty = "fused"` also keeps the weights of neighbours alike.

When p \> n the pooled within-class covariance is singular and Fisher’s
criterion is undefined.
[`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md)
keeps only its diagonal, \tilde\Sigma_w = \operatorname{diag}(s_1^2,
\dots, s_p^2), and penalises the coefficients. With \hat\Sigma_b the
between-class covariance, the first discriminant vector solves

\max\_{\beta}\\ \beta^\top \hat\Sigma_b\\ \beta - d \lambda
\sum\_{j=1}^{p} s_j \lvert \beta_j \rvert \quad \text{subject to} \quad
\beta^\top \tilde\Sigma_w\\ \beta \le 1 ,

where d is the largest eigenvalue of \tilde\Sigma_w^{-1/2}\\
\hat\Sigma_b\\ \tilde\Sigma_w^{-1/2}, which puts \lambda on a common
scale. Later vectors solve the same problem after the between-class
variation captured by earlier ones is projected out of \hat\Sigma_b.

`penalty = "fused"`, for ordered predictors, adds d \lambda_2 \sum_j
\lvert s\_{j+1} \beta\_{j+1} - s_j \beta_j \rvert.

**Computation.** The objective is a difference of convex functions. A
minorisation–maximisation algorithm replaces \beta^\top \hat\Sigma_b
\beta by its tangent at the current iterate. Each step is then a
soft-thresholding operation (or a fused-lasso fit) followed by
rescaling, and never lowers the objective. The limit is a stationary
point, not always the global maximum.

**Classification.** Cases go to the nearest class centroid in the space
of the K discriminants, adjusted by the log prior. Unless given, \lambda
and K are chosen by cross-validation.

## Real data: colon tumours

Alon and colleagues measured gene activity in 40 tumours and 22 samples
of healthy tissue. First put each sample on a common scale, because some
arrays are brighter than others.

Expression of 2,000 genes in 40 tumours and 22 normal tissues. The log
intensities of each array are centred and scaled to remove array
effects.

``` r

library(roadrunner)
data(Colon, package = "plsgenomics")
x <- t(scale(t(log10(Colon$X))))
tissue <- factor(ifelse(Colon$Y == 2, "tumour", "healthy"))

set.seed(1)
fit <- plda(x, tissue, nfold = 10)   # the penalty comes from cross-validation
fit
#> Penalized LDA (L1 penalty)
#>   Classes:      healthy, tumour
#>   Discriminants: 1 
#>   lambda:       0.0304
#>   Nonzero feats per discriminant: 833
min(fit$cv$errors)                   # share wrong on samples held out
#> [1] 0.1613
mean(tissue == "healthy")            # share wrong if you always say tumour
#> [1] 0.3548
```

## Real data: eight kinds of cancer

The NCI60 panel has 64 cell lines and 6,830 genes. We keep the types
with at least five cell lines.

Sixty-four cell lines and 6,830 genes, restricted to cancer types with
at least five lines. Two discriminant vectors with \lambda = 0.02.

``` r

data(NCI60, package = "ISLR2")
keep <- NCI60$labs %in% names(which(table(NCI60$labs) >= 5))
type <- factor(NCI60$labs[keep])

set.seed(1)
fit <- plda(NCI60$data[keep, ], type, K = 2, lambda = 0.02)
z <- predict(fit, NCI60$data[keep, ], type = "projection")
```

![Cell lines plotted on the first two discriminants; leukaemia, colon
and melanoma lines stand apart, the others
overlap.](plda_files/figure-html/unnamed-chunk-4-1.png)

3308 of the 6,830 genes are in use. Leukaemia, colon cancer and melanoma
stand apart; the others overlap in this view. These are the same cell
lines the model learned from, so the picture flatters it.

3308 of 6,830 genes have a non-zero coefficient in at least one vector.
These are projections of the training data, so the separation is
optimistic.

## On every dataset we tried

Each dot is one real dataset. Point at a dot to see which.

Out-of-sample error on each dataset, against the reference
implementation. Point at a dot for details.

Both chose their penalty by cross-validation, over different lists of
values.

Both select the penalty by cross-validation, over different grids.

## Does tuning help?

Add `tune = TRUE` and
[`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md)
tries 40 penalties for you. On 25 real datasets, that cut the error by
more than 5% on 7 and raised it by more than 5% on none. [Replay the
searches](https://cetialphafive.github.io/roadrunner/articles/learners/tuning.md).

`plda(..., tune = TRUE)` searches \lambda by cross-validation. On 25
benchmark datasets, held-out error fell by more than 5% on 7 and rose by
more than 5% on none; the geometric mean of the ratio of tuned to
default error is 0.89. Method and results: [hyperparameter
tuning](https://cetialphafive.github.io/roadrunner/articles/learners/tuning.md).

## When to use it

- **Good for** far more columns than rows, and when a list of the
  columns that matter is part of the answer.
- **Look elsewhere** when there are plenty of rows. Then
  [`lda()`](https://cetialphafive.github.io/roadrunner/articles/learners/lda.md)
  uses what the columns say together, which
  [`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md)
  ignores.

- **Suited to** p \gg n classification where a sparse, interpretable
  discriminant is wanted.
- **Consider alternatives** when n \gg p: ignoring the within-class
  correlations costs accuracy, and
  [`lda()`](https://cetialphafive.github.io/roadrunner/articles/learners/lda.md)
  estimates them. A multinomial
  [`lasso()`](https://cetialphafive.github.io/roadrunner/articles/learners/enet.md)
  is a natural competitor.

## Sources

- Witten, D. M. and Tibshirani, R. (2011). Penalized classification
  using Fisher’s linear discriminant. *Journal of the Royal Statistical
  Society, Series B*, 73(5), 753–772.
  [doi:10.1111/j.1467-9868.2011.00783.x](https://doi.org/10.1111/j.1467-9868.2011.00783.x)
- Data: Alon, U. and others (1999). Broad patterns of gene expression
  revealed by clustering analysis of tumor and normal colon tissues
  probed by oligonucleotide arrays. *PNAS*, 96(12), 6745–6750.
  [doi:10.1073/pnas.96.12.6745](https://doi.org/10.1073/pnas.96.12.6745)
- Help page:
  [`?plda`](https://cetialphafive.github.io/roadrunner/reference/plda.md)
