# frf tree plots and DOT export.

test_that("export_graphviz() writes grf's DOT text for a get_tree() tree", {
  fit <- frf(mpg ~ ., data = mtcars, num.trees = 3, max.depth = 1, keep.data = TRUE,
             seed = 1, num.threads = 1)
  tr <- get_tree(fit, 1)
  dot <- export_graphviz(tr)
  lines <- strsplit(dot, "\n", fixed = TRUE)[[1]]
  expect_identical(lines[1:2], c("digraph nodes { ", " node [shape=box] ;"))
  expect_identical(lines[length(lines)], "}")
  root <- tr$nodes[[1]]
  expect_match(dot, paste0('0 [label=" ', tr$columns[root$split_variable], " <= ",
                           round(root$split_value, 2), ' "]'), fixed = TRUE)
  expect_match(dot, '0 -> 1 [labeldistance=2.5, labelangle=45, headlabel="True", arrowhead=normal];',
               fixed = TRUE)
  ## a leaf: its in-bag size and grf's average outcome (by hand)
  s <- tr$nodes[[2]]$samples
  expect_match(dot, paste(1, ' [shape=box,style=filled,color=".7 .3 1.0" , label="size = ',
                          length(s), "\n", paste("avg_Y", round(mean(mtcars$mpg[s]), 2),
                                                  sep = " = ")), fixed = TRUE)
  expect_false(grepl("arrowhead=empty", dot, fixed = TRUE))
  expect_true(grepl("arrowhead=empty", export_graphviz(tr, include.na.path = TRUE), fixed = TRUE))
  expect_error(export_graphviz(tr, include.na.path = "yes"), "include.na.path")
  expect_error(export_graphviz(list(a = 1)), "get_tree")
})

test_that("a treeInfo() data frame plots and exports, factor splits included", {
  set.seed(31)
  d <- data.frame(y = rnorm(60), f = factor(sample(c("p", "q", "r", "s"), 60, TRUE)))
  d$y <- d$y + 2 * (d$f %in% c("q", "s"))
  fit <- frf(y ~ f, data = d, num.trees = 2, max.depth = 2, seed = 2, num.threads = 1)
  ti <- treeInfo(fit, 1)
  expect_type(ti$splitval, "character")
  expect_match(export_graphviz(ti), "f not in {", fixed = TRUE)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  lay <- plot_treeinfo(ti)
  expect_identical(nrow(lay), nrow(ti))
  expect_identical(sum(lay$is_leaf), sum(ti$terminal))
  expect_match(lay$label[!lay$is_leaf][1], "f not in {", fixed = TRUE)
  expect_error(plot_treeinfo(list()), "treeInfo")
  expect_error(export_graphviz(ti[, c("nodeID", "terminal")]), "needs the columns")
})

test_that("plot() of a tree returns its layout", {
  fit <- frf(mpg ~ ., data = mtcars, num.trees = 3, max.depth = 2, keep.data = TRUE,
             seed = 1, num.threads = 1)
  tr <- get_tree(fit, 2)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  lay <- plot(tr, main = "tree 2")
  expect_s3_class(lay, "data.frame")
  expect_identical(nrow(lay), length(tr$nodes))
  ## leaves at ranks 1..L, a split at the mean of its children's positions
  expect_identical(sort(lay$x[lay$is_leaf]), as.numeric(seq_len(sum(lay$is_leaf))))
  root <- tr$nodes[[1]]
  expect_equal(lay$x[1], mean(lay$x[c(root$left_child, root$right_child)]))
  expect_identical(lay$y[c(root$left_child, root$right_child)], c(-1L, -1L))
})
