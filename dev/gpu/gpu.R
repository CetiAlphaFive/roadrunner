dyn.load(file.path(HERE, "gpuforest.so"))
gpu_forest <- function(x, y, trees = 500, mtry = max(floor(ncol(x)/3), 1), min.node = 5, seed = 1, bins = 256,
                       S = 256, L = 128, entries = 32e6, hist = 1.5e9, prof = FALSE, draws.per.bin = 4)
  .Call("C_grow", x, as.double(y), as.double(c(trees, mtry, min.node, seed, bins, S, L, entries, hist, prof, draws.per.bin)), file.path(HERE, "forest.cl"))
gpu_pred <- function(f, x, vote = FALSE) .Call("C_pred", f, x, vote)
gpu_nodes <- function(f) .Call("C_size", f)
