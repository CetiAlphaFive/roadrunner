# Penalised LDA: plda()

Discriminant analysis for when columns outnumber rows, as with genes. It
finds the direction that separates the classes and drops the columns
that do not help.

2,000 genes, 62 tissue samples. Turn up the penalty and see how many
genes it takes to tell tumour from healthy tissue.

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

## Real data: colon tumours

Alon and colleagues measured gene activity in 40 tumours and 22 samples
of healthy tissue. First put each sample on a common scale, because some
arrays are brighter than others.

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

## On every dataset we tried

Each dot is one real dataset. Point at a dot to see which.

Both chose their penalty by cross-validation, over different lists of
values.

## When to use it

- **Good for** far more columns than rows, and when a list of the
  columns that matter is part of the answer.
- **Look elsewhere** when there are plenty of rows. Then
  [`lda()`](https://cetialphafive.github.io/roadrunner/articles/learners/lda.md)
  uses what the columns say together, which
  [`plda()`](https://cetialphafive.github.io/roadrunner/reference/plda.md)
  ignores.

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
