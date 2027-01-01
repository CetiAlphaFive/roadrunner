# Discriminant analysis: lda(), qda()

Picture each class as a cloud of points. A new case goes to the cloud it
most likely came from. Ninety years old and still hard to beat on small,
tidy data.

Drag the big round centres. Then switch to qda() and see the straight
borders bend.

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

## Real data: who wrote the Federalist Papers?

In 1787 and 1788, 85 essays argued for the US Constitution, all signed
“Publius”. Hamilton and Madison later both claimed twelve of them. In
1963 Mosteller and Wallace settled it by counting dull little words,
which writers use without noticing. Here are 12 of those words.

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

![Hamilton uses upon about three times per thousand words; Madison and
the disputed essays almost never
do.](lda_files/figure-html/unnamed-chunk-5-1.png)

One word nearly does it alone.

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

## On every dataset we tried

Each dot is one real dataset. Point at a dot to see which.

The same for
[`qda()`](https://cetialphafive.github.io/roadrunner/reference/qda.md):

Each dot is one real dataset. Point at a dot to see which.

The methods are the same as in MASS, so the dots sit on the line.

## When to use it

- **Good for** several classes, numeric columns, and little data.
- **Look elsewhere** with more columns than rows
  ([`plda()`](https://cetialphafive.github.io/roadrunner/articles/learners/plda.md)),
  or when the classes are not cloud-shaped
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
