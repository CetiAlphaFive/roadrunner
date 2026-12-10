# Tree information in ranger's format

ranger's `treeInfo`: one tree as a data frame; and `getTerminalNodeIDs`,
each row's leaf in each tree.

## Usage

``` r
getTerminalNodeIDs(rf, dat)

treeInfo(object, tree = 1)
```

## Arguments

- dat:

  New data (as `predict`'s `data`).

- object, rf:

  An `"frf"` fit.

- tree:

  The tree's number.

## Value

`treeInfo`: a data frame with one row per node and ranger's columns
`nodeID`, `leftChild`, `rightChild` (0-based, `NA` at leaves),
`splitvarID` (0-based), `splitvarName`, `splitval`, `terminal` and
`prediction` (the leaf's class or mean; `NA` at split nodes and empty
leaves; for a probability forest, as ranger, one column `pred.<level>`
per class with the leaf's class proportions instead), and frf's `naLeft`
(whether a missing value goes left). A rule `x <= splitval` sends a row
left. At a factor split `splitval` lists, as ranger, the 1-based indices
of the training levels sent right, comma separated; the column is then
character.

`getTerminalNodeIDs`:
`predict(rf, dat, type = "terminalNodes")$predictions`.

## See also

[`get_tree()`](https://cetialphafive.github.io/roadrunner/reference/get_tree.md),
[`export_graphviz()`](https://cetialphafive.github.io/roadrunner/reference/export_graphviz.md),
[`predict.frf()`](https://cetialphafive.github.io/roadrunner/reference/predict.frf.md)

## Examples

``` r
f <- frf(Species ~ ., data = iris, num.trees = 5, num.threads = 1, seed = 1)
treeInfo(f, 1)
#>    nodeID leftChild rightChild splitvarID splitvarName splitval terminal
#> 1       0         1          2          2 Petal.Length     2.45    FALSE
#> 2       1        NA         NA         NA         <NA>       NA     TRUE
#> 3       2         3          4          2 Petal.Length     4.95    FALSE
#> 4       3         5          6          3  Petal.Width     1.70    FALSE
#> 5       4         9         10          0 Sepal.Length     6.10    FALSE
#> 6       5        NA         NA         NA         <NA>       NA     TRUE
#> 7       6         7          8          2 Petal.Length     4.85    FALSE
#> 8       7        NA         NA         NA         <NA>       NA     TRUE
#> 9       8        NA         NA         NA         <NA>       NA     TRUE
#> 10      9        11         12          3  Petal.Width     1.70    FALSE
#> 11     10        NA         NA         NA         <NA>       NA     TRUE
#> 12     11        NA         NA         NA         <NA>       NA     TRUE
#> 13     12        NA         NA         NA         <NA>       NA     TRUE
#>    prediction naLeft
#> 1        <NA>  FALSE
#> 2      setosa     NA
#> 3        <NA>   TRUE
#> 4        <NA>   TRUE
#> 5        <NA>  FALSE
#> 6  versicolor     NA
#> 7        <NA>  FALSE
#> 8  versicolor     NA
#> 9   virginica     NA
#> 10       <NA>  FALSE
#> 11  virginica     NA
#> 12 versicolor     NA
#> 13  virginica     NA
getTerminalNodeIDs(f, iris[1:3, ])
#>      [,1] [,2] [,3] [,4] [,5]
#> [1,]    1    1    1    1    3
#> [2,]    1    1    1    1    3
#> [3,]    1    1    1    1    3
```
