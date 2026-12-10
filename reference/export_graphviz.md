# Plot a tree, or export it as DOT

Draw one tree with base graphics, from
[`get_tree()`](https://cetialphafive.github.io/roadrunner/reference/get_tree.md)
or from a
[`treeInfo()`](https://cetialphafive.github.io/roadrunner/reference/treeInfo.md)
data frame (frf's or ranger's), or write it in Graphviz's DOT language
as grf's tree plot does.

## Usage

``` r
export_graphviz(tree, include.na.path = NULL)

# S3 method for class 'frf_tree'
plot(x, include.na.path = NULL, cex = 0.8, main = NULL, ...)

plot_treeinfo(x, include.na.path = NULL, cex = 0.8, main = NULL, ...)
```

## Arguments

- tree:

  A tree from
  [`get_tree()`](https://cetialphafive.github.io/roadrunner/reference/get_tree.md)
  or a
  [`treeInfo()`](https://cetialphafive.github.io/roadrunner/reference/treeInfo.md)
  data frame.

- include.na.path:

  Whether to show where missing values go (an empty arrowhead in DOT, a
  dashed edge in the plot). `NULL`: whether the training data had
  missing values (`FALSE` for a `treeInfo` data frame).

- x:

  `plot`: a tree from
  [`get_tree()`](https://cetialphafive.github.io/roadrunner/reference/get_tree.md);
  `plot_treeinfo`: a
  [`treeInfo()`](https://cetialphafive.github.io/roadrunner/reference/treeInfo.md)
  data frame.

- cex:

  The size of the node labels.

- main:

  An optional title.

- ...:

  Further arguments to
  [`graphics::text()`](https://rdrr.io/r/graphics/text.html) for the
  labels.

## Value

`export_graphviz`: a character string. The plots: invisibly, a data
frame with one row per node in breadth-first order (`node`, `x`, `y`,
`label`, `is_leaf`, `parent`).

## Details

For a `get_tree` tree, `export_graphviz` gives grf's DOT text exactly;
render it with, for example, `DiagrammeR::grViz`. A factor split reads
`var in {a, b}` (the levels going left). From a `treeInfo` data frame, a
factor split reads `var not in {i, j}`, ranger's 1-based indices of the
levels going right, and leaves show the prediction.

The plot places the leaves left to right and each split above its
children; the root's left edge (the rule is true) and right edge are
labelled.

## See also

[`get_tree()`](https://cetialphafive.github.io/roadrunner/reference/get_tree.md),
[`treeInfo()`](https://cetialphafive.github.io/roadrunner/reference/treeInfo.md)

## Examples

``` r
f <- frf(mpg ~ ., data = mtcars, num.trees = 5, max.depth = 3, keep.data = TRUE,
         num.threads = 1, seed = 1)
tr <- get_tree(f, 1)
plot(tr)

plot_treeinfo(treeInfo(f, 1))

cat(export_graphviz(tr))
#> digraph nodes { 
#>  node [shape=box] ;
#> 0 [label=" disp <= 142.9 "] ;
#> 0 -> 1 [labeldistance=2.5, labelangle=45, headlabel="True", arrowhead=normal];
#> 0 -> 2 [labeldistance=2.5, labelangle=-45, headlabel="False", arrowhead=normal];
#> 1 [label=" carb <= 1.5 "] ;
#> 1 -> 3 [ arrowhead=normal];
#> 1 -> 4 [ arrowhead=normal];
#> 3 [label=" am <= 0.5 "] ;
#> 3 -> 7 [ arrowhead=normal];
#> 3 -> 8 [ arrowhead=normal];
#> 7  [shape=box,style=filled,color=".7 .3 1.0" , label="size =  1 
#>  avg_Y = 21.5 "];
#> 8  [shape=box,style=filled,color=".7 .3 1.0" , label="size =  6 
#>  avg_Y = 28.25 "];
#> 4 [label=" drat <= 4.27 "] ;
#> 4 -> 9 [ arrowhead=normal];
#> 4 -> 10 [ arrowhead=normal];
#> 9  [shape=box,style=filled,color=".7 .3 1.0" , label="size =  7 
#>  avg_Y = 22.4 "];
#> 10  [shape=box,style=filled,color=".7 .3 1.0" , label="size =  1 
#>  avg_Y = 26 "];
#> 2 [label=" wt <= 4.66 "] ;
#> 2 -> 5 [ arrowhead=normal];
#> 2 -> 6 [ arrowhead=normal];
#> 5 [label=" carb <= 2.5 "] ;
#> 5 -> 11 [ arrowhead=normal];
#> 5 -> 12 [ arrowhead=normal];
#> 11  [shape=box,style=filled,color=".7 .3 1.0" , label="size =  6 
#>  avg_Y = 18.18 "];
#> 12  [shape=box,style=filled,color=".7 .3 1.0" , label="size =  8 
#>  avg_Y = 16.27 "];
#> 6  [shape=box,style=filled,color=".7 .3 1.0" , label="size =  3 
#>  avg_Y = 11.83 "];
#> }
```
