# Retrieve one tree, and the leaf of new rows in it

grf's tree introspection: `get_tree` returns one tree as a list of nodes
in breadth-first order, and `get_leaf_node` finds the leaf of each row
of new data in such a tree.

## Usage

``` r
get_tree(forest, index)

get_leaf_node(tree, newdata, node.id = TRUE)

# S3 method for class 'frf_tree'
print(x, ...)
```

## Arguments

- forest:

  An `"frf"`, `"quantile_frf"`, `"multi_regression_frf"` or
  `"ll_regression_frf"` fit.

- index:

  The tree's number, 1 to `num.trees`.

- tree, x:

  A tree from `get_tree`.

- newdata:

  Rows to send down the tree (as `predict`'s `data`).

- node.id:

  `TRUE`: each row's leaf (its position in `tree$nodes`); `FALSE`: the
  rows grouped by leaf.

- ...:

  Ignored.

## Value

`get_tree`: an object of class `"frf_tree"` with `num_samples` and
`drawn_samples` (the tree's in-bag rows), `columns` (predictor names),
`has.missing.values`, `index`, `node.id` (each entry's 0-based node id
in the forest, as in
[`treeInfo()`](https://cetialphafive.github.io/roadrunner/reference/treeInfo.md))
and `nodes`. The root is node 1 and the children of the k-th split node
are 2k and 2k + 1. A split node has `split_variable`, `split_value`,
`send_missing_left`, `left_child`, `right_child`, and at a factor split
`split_value = NA` and `levels_left` (the levels sent left). A leaf has
`value` (its prediction; `NA` if empty), `samples` (its estimation rows,
a row repeated by its in-bag count; needs the training data:
`keep.data = TRUE`) and `leaf_stats` (grf's leaf average of Y; `NaN` for
an empty leaf). Multi-output fits have vector leaves: their `value` is
`NA` and they have no `leaf_stats`.

`get_leaf_node`: an integer vector of leaf numbers, or a list of row
indices per leaf.

## See also

[`export_graphviz()`](https://cetialphafive.github.io/roadrunner/reference/export_graphviz.md),
[`treeInfo()`](https://cetialphafive.github.io/roadrunner/reference/treeInfo.md),
[`get_forest_weights()`](https://cetialphafive.github.io/roadrunner/reference/get_forest_weights.md),
[`split_frequencies()`](https://cetialphafive.github.io/roadrunner/reference/split_frequencies.md)

## Examples

``` r
f <- frf(mpg ~ ., data = mtcars, num.trees = 5, keep.data = TRUE, num.threads = 1, seed = 1)
tr <- get_tree(f, 1)
tr
#> frf tree object 
#> Number of training samples: 20 
#> Variable splits: 
#> (1) split_variable: disp  split_value: 142.9 
#>   (2) split_variable: carb  split_value: 1.5 
#>     (4) split_variable: am  split_value: 0.5 
#>       (8) * num_samples: 1  avg_Y: 21.5 
#>       (9) split_variable: drat  split_value: 3.965 
#>         (14) * num_samples: 1  avg_Y: 22.8 
#>         (15) * num_samples: 5  avg_Y: 29.34 
#>     (5) split_variable: drat  split_value: 4.27 
#>       (10) split_variable: am  split_value: 0.5 
#>         (16) * num_samples: 5  avg_Y: 22.8 
#>         (17) * num_samples: 2  avg_Y: 21.4 
#>       (11) * num_samples: 1  avg_Y: 26 
#>   (3) split_variable: wt  split_value: 4.66 
#>     (6) split_variable: carb  split_value: 2.5 
#>       (12) split_variable: disp  split_value: 332 
#>         (18) * num_samples: 2  avg_Y: 16.65 
#>         (19) * num_samples: 4  avg_Y: 18.95 
#>       (13) split_variable: wt  split_value: 3.505 
#>         (20) * num_samples: 4  avg_Y: 17.62 
#>         (21) * num_samples: 4  avg_Y: 14.93 
#>     (7) * num_samples: 3  avg_Y: 11.83 
get_leaf_node(tr, mtcars[1:5, ])
#> [1] 20 20 14 18 19
```
