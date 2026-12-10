## Random forests: ported from the frf package's R/plot.R (see dev/frf/README.md).
## "SPEC n.m" comments cite sections of frf's engine specification.

## SPEC 28.3: tree plots (base graphics) and DOT export (grf 2.6.1's R/plot.R).

#' Plot a tree, or export it as DOT
#'
#' Draw one tree with base graphics, from [get_tree()] or from a [treeInfo()] data frame
#' (frf's or ranger's), or write it in Graphviz's DOT language as grf's tree plot does.
#'
#' @param tree A tree from [get_tree()] or a [treeInfo()] data frame.
#' @param x `plot`: a tree from [get_tree()]; `plot_treeinfo`: a [treeInfo()] data
#' frame.
#' @param include.na.path Whether to show where missing values go (an empty arrowhead in
#' DOT, a dashed edge in the plot). `NULL`: whether the training data had missing values
#' (`FALSE` for a `treeInfo` data frame).
#' @param cex The size of the node labels.
#' @param main An optional title.
#' @param ... Further arguments to [graphics::text()] for the labels.
#'
#' @details For a `get_tree` tree, `export_graphviz` gives grf's DOT text exactly;
#' render it with, for example, `DiagrammeR::grViz`. A factor split reads
#' `var in {a, b}` (the levels going left). From a `treeInfo` data frame, a factor split
#' reads `var not in {i, j}`, ranger's 1-based indices of the levels going right, and
#' leaves show the prediction.
#'
#' The plot places the leaves left to right and each split above its children; the
#' root's left edge (the rule is true) and right edge are labelled.
#'
#' @return `export_graphviz`: a character string. The plots: invisibly, a data frame
#' with one row per node in breadth-first order (`node`, `x`, `y`, `label`, `is_leaf`,
#' `parent`).
#'
#' @seealso [get_tree()], [treeInfo()]
#'
#' @examples
#' f <- frf(mpg ~ ., data = mtcars, num.trees = 5, max.depth = 3, keep.data = TRUE,
#'          num.threads = 1, seed = 1)
#' tr <- get_tree(f, 1)
#' plot(tr)
#' plot_treeinfo(treeInfo(f, 1))
#' cat(export_graphviz(tr))
#' @export
export_graphviz <- function(tree, include.na.path = NULL) {
  tree <- plot_tree_input(tree)
  na <- resolve_na_path(tree, include.na.path)
  header <- "digraph nodes { \n node [shape=box] ;"
  footer <- "}"
  body <- dot_body(tree, 1L, na)
  paste(header, body, footer, sep = "\n")
}

## grf's create_dot_body, paste for paste, with frf's extra cases (SPEC 28.3).
dot_body <- function(tree, index, include.na.path) {
  node <- tree$nodes[[index]]
  if (node$is_leaf) {
    if (!is.null(node$prediction)) {  # rebuilt from treeInfo
      lab <- paste(leaf_lines(node), collapse = "\n")
      return(paste0(index - 1, ' [shape=box,style=filled,color=".7 .3 1.0" , label="',
                    dot_escape(lab), '"];'))
    }
    num_samples <- if (is.null(node$samples)) "NA" else length(node$samples)
    leaf_stats_text <- ""
    if (!is.null(node$leaf_stats)) {
      leaf_stats_text <- paste("\n", paste(names(node$leaf_stats), unname(node$leaf_stats),
                                           sep = " = ", collapse = "\n"))
    } else if (!is.null(node$value)) {
      leaf_stats_text <- paste("\n", paste("value", dot_escape(fmt_value(node$value)),
                                           sep = " = "))
    }
    return(paste(index - 1, ' [shape=box,style=filled,color=".7 .3 1.0" , label="size = ',
                 num_samples, leaf_stats_text, '"];'))
  }
  sml <- isTRUE(node$send_missing_left)
  arrow_l <- if (include.na.path && sml) "arrowhead=empty];" else "arrowhead=normal];"
  arrow_r <- if (include.na.path && !sml) "arrowhead=empty];" else "arrowhead=normal];"
  edge <- paste(index - 1, "->", node$left_child - 1)
  edge_info_left <- if (index == 1)
    paste(edge, '[labeldistance=2.5, labelangle=45, headlabel="True",') else paste(edge, "[")
  edge_info_left <- paste(edge_info_left, arrow_l)
  edge <- paste(index - 1, "->", node$right_child - 1)
  edge_info_right <- if (index == 1)
    paste(edge, '[labeldistance=2.5, labelangle=-45, headlabel="False",') else paste(edge, "[")
  edge_info_right <- paste(edge_info_right, arrow_r)
  variable_name <- dot_escape(tree$columns[node$split_variable])
  node_info <- if (!is.null(node$levels_left)) {
    paste(index - 1, '[label="', variable_name, "in",
          dot_escape(paste0("{", paste(node$levels_left, collapse = ", "), "}")), '"] ;')
  } else if (!is.null(node$levels_right)) {
    paste(index - 1, '[label="', variable_name, "not in",
          dot_escape(paste0("{", paste(node$levels_right, collapse = ", "), "}")), '"] ;')
  } else {
    split_value <- node$split_value
    paste(index - 1, '[label="', variable_name, ifelse(is.na(split_value), "=", "<="),
          round(split_value, 2), '"] ;')
  }
  this_lines <- paste(node_info, edge_info_left, edge_info_right, sep = "\n")
  paste(this_lines, dot_body(tree, node$left_child, include.na.path),
        dot_body(tree, node$right_child, include.na.path), sep = "\n")
}

dot_escape <- function(s) gsub('"', '\\\\"', s)

fmt_value <- function(v) {
  if (is.factor(v)) v <- as.character(v)
  if (is.numeric(v)) as.character(round(v, 2)) else as.character(v)
}

## Plain-text labels for the base-graphics plot.
leaf_lines <- function(node) {
  if (!is.null(node$prediction))
    return(c(if (!is.null(node$size)) paste("size =", node$size),
             if (isTRUE(node$proportions)) node$prediction else
               paste("prediction =", node$prediction)))
  ns <- if (is.null(node$samples)) "NA" else length(node$samples)
  extra <- if (!is.null(node$leaf_stats))
    paste(names(node$leaf_stats), unname(node$leaf_stats), sep = " = ")
  else if (!is.null(node$value)) paste("value =", fmt_value(node$value))
  c(paste("size =", ns), extra)
}

node_label <- function(tree, node) {
  if (node$is_leaf) return(paste(leaf_lines(node), collapse = "\n"))
  nm <- tree$columns[node$split_variable]
  if (!is.null(node$levels_left))
    return(paste0(nm, " in {", paste(node$levels_left, collapse = ", "), "}"))
  if (!is.null(node$levels_right))
    return(paste0(nm, " not in {", paste(node$levels_right, collapse = ", "), "}"))
  paste(nm, if (is.na(node$split_value)) "=" else "<=", round(node$split_value, 2))
}

resolve_na_path <- function(tree, include.na.path) {
  if (is.null(include.na.path)) include.na.path <- tree$has.missing.values
  if (is.null(include.na.path)) include.na.path <- FALSE
  if (!is.logical(include.na.path) || length(include.na.path) != 1L)
    stop("frf: 'include.na.path' must be TRUE, FALSE or NULL", call. = FALSE)
  isTRUE(include.na.path)
}

## A get_tree() tree, any grf-shaped tree list, or a treeInfo() data frame.
plot_tree_input <- function(tree) {
  if (is.data.frame(tree)) return(tree_from_info(tree))
  if (!is.list(tree) || !is.list(tree$nodes) || !length(tree$nodes) || is.null(tree$columns))
    stop("frf: expected a tree from get_tree() or a treeInfo() data frame", call. = FALSE)
  tree
}

## SPEC 28.3: rebuild a treeInfo() data frame (frf's or ranger's) as a breadth-first
## grf-shaped tree.  A partition (a character splitval with a comma, or any split of a
## variable that has one) keeps ranger's 1-based levels going right.
tree_from_info <- function(df) {
  need <- c("nodeID", "leftChild", "rightChild", "terminal", "splitvarName", "splitval")
  if (!all(need %in% names(df)))
    stop("frf: a treeInfo() data frame needs the columns ", paste(need, collapse = ", "),
         call. = FALSE)
  row_of <- match(0L, df$nodeID)
  if (is.na(row_of)) stop("frf: the treeInfo() data frame has no root (nodeID 0)", call. = FALSE)
  vars <- unique(df$splitvarName[!df$terminal & !is.na(df$splitvarName)])
  sv <- df$splitval
  part <- rep(FALSE, nrow(df))
  if (is.character(sv)) {
    comma <- !df$terminal & grepl(",", sv, fixed = TRUE)
    part <- !df$terminal & df$splitvarName %in% df$splitvarName[comma]
  }
  props <- !("prediction" %in% names(df)) && length(grep("^pred\\.", names(df))) > 0L
  pcols <- grep("^pred\\.", names(df), value = TRUE)
  pred <- if ("prediction" %in% names(df)) fmt_value(df$prediction) else if (length(pcols)) {
    ## ranger's probability trees: the class proportions, one per line
    apply(as.matrix(df[pcols]), 1L, function(v)
      paste0(paste(sub("^pred\\.", "", pcols), round(v, 2), sep = ": "), collapse = "\n"))
  } else rep(NA_character_, nrow(df))
  has_na <- "naLeft" %in% names(df)
  has_ns <- "numSamples" %in% names(df)
  nodes <- list()
  queue <- row_of
  next_pos <- 1L
  while (length(queue)) {
    r <- queue[1L]
    queue <- queue[-1L]
    if (isTRUE(df$terminal[r])) {
      node <- list(is_leaf = TRUE, samples = NULL, prediction = pred[r])
      if (has_ns) node$size <- df$numSamples[r]
      if (props) node$proportions <- TRUE
    } else {
      node <- list(is_leaf = FALSE, split_variable = match(df$splitvarName[r], vars),
                   split_value = if (part[r]) NA_real_ else as.numeric(sv[r]),
                   send_missing_left = if (has_na) isTRUE(df$naLeft[r]) else TRUE,
                   left_child = next_pos + 1L, right_child = next_pos + 2L)
      if (part[r]) node$levels_right <- strsplit(sv[r], ",", fixed = TRUE)[[1L]]
      next_pos <- next_pos + 2L
      kids <- match(c(df$leftChild[r], df$rightChild[r]), df$nodeID)
      if (anyNA(kids)) stop("frf: the treeInfo() data frame has a missing child", call. = FALSE)
      queue <- c(queue, kids)
    }
    nodes[[length(nodes) + 1L]] <- node
  }
  list(nodes = nodes, columns = vars, has.missing.values = FALSE)
}

## Layout: leaves at their left-to-right rank, internal nodes at the mean of their
## children's x, y = -depth.  Nodes are in breadth-first order (1-based children).
tree_layout <- function(tree) {
  nd <- tree$nodes
  N <- length(nd)
  parent <- integer(N)
  depth <- integer(N)
  for (k in seq_len(N)) {
    if (!nd[[k]]$is_leaf) {
      ch <- c(nd[[k]]$left_child, nd[[k]]$right_child)
      parent[ch] <- k
      depth[ch] <- depth[k] + 1L
    }
  }
  x <- rep(NA_real_, N)
  rank <- 0
  stack <- 1L
  post <- integer(0)
  while (length(stack)) {  # left-first depth-first walk; leaves in order
    k <- stack[1L]
    stack <- stack[-1L]
    if (nd[[k]]$is_leaf) {
      rank <- rank + 1
      x[k] <- rank
    } else {
      post <- c(k, post)
      stack <- c(nd[[k]]$left_child, nd[[k]]$right_child, stack)
    }
  }
  for (k in post) x[k] <- (x[nd[[k]]$left_child] + x[nd[[k]]$right_child]) / 2
  data.frame(node = seq_len(N), x = x, y = -depth,
             label = vapply(nd, function(z) node_label(tree, z), ""),
             is_leaf = vapply(nd, `[[`, logical(1), "is_leaf"), parent = parent,
             stringsAsFactors = FALSE)
}

draw_tree <- function(tree, include.na.path, cex, main, ...) {
  na <- resolve_na_path(tree, include.na.path)
  lay <- tree_layout(tree)
  nd <- tree$nodes
  op <- graphics::par(mar = c(0.5, 0.5, if (is.null(main)) 0.5 else 2.5, 0.5))
  on.exit(graphics::par(op))
  graphics::plot.new()
  graphics::plot.window(xlim = c(0.4, max(lay$x) + 0.6), ylim = c(min(lay$y) - 0.6, 0.6))
  if (!is.null(main)) graphics::title(main = main)
  for (k in which(!lay$is_leaf)) {
    sml <- isTRUE(nd[[k]]$send_missing_left)
    ch <- c(nd[[k]]$left_child, nd[[k]]$right_child)
    lty <- if (na) c(if (sml) 2L else 1L, if (sml) 1L else 2L) else c(1L, 1L)
    graphics::segments(lay$x[k], lay$y[k], lay$x[ch], lay$y[ch], lty = lty)
    if (k == 1L)
      graphics::text((lay$x[k] + lay$x[ch]) / 2, (lay$y[k] + lay$y[ch]) / 2,
                     c("True", "False"), pos = c(2, 4), cex = cex * 0.9)
  }
  w <- graphics::strwidth(lay$label, cex = cex) * 1.15
  h <- graphics::strheight(lay$label, cex = cex) + graphics::strheight("M", cex = cex) * 0.8
  graphics::rect(lay$x - w / 2, lay$y - h / 2, lay$x + w / 2, lay$y + h / 2,
                 col = ifelse(lay$is_leaf, "#C2B3FF", "white"))
  graphics::text(lay$x, lay$y, lay$label, cex = cex, ...)
  invisible(lay)
}

#' @rdname export_graphviz
#' @method plot frf_tree
#' @export
plot.frf_tree <- function(x, include.na.path = NULL, cex = 0.8, main = NULL, ...) {
  draw_tree(plot_tree_input(x), include.na.path, cex, main, ...)
}

#' @rdname export_graphviz
#' @export
plot_treeinfo <- function(x, include.na.path = NULL, cex = 0.8, main = NULL, ...) {
  if (!is.data.frame(x)) stop("frf: plot_treeinfo needs a treeInfo() data frame", call. = FALSE)
  draw_tree(tree_from_info(x), include.na.path, cex, main, ...)
}
