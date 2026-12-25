# GPU random forest prototype

An experiment, not part of the package: a random forest (regression, and binary
classification as a 0/1 response) grown in OpenCL.

- `forest.cl`: the GPU code. Large nodes are searched with histograms over the node's own
  code range (single codes at both ends, wider bins in the middle), level by level for many trees at once. Once a node has at most `S` = 256 draws, one
  work-group grows its whole subtree, splitting exactly on the codes.
- `gpuforest.cpp`, `gpu.R`: the host code and its R interface. Predictors are coded by
  the forest engine's own `build_codes()`.
- `build.sh <roadrunner checkout>` builds it; `edge.R` checks repeatability and small or odd
  data; `bench.R` times it against `frf()`; `accuracy.R` compares errors over many data sets;
  `tune.R` times the work-group settings.

Sums are integers, so a seed gives the same forest whatever the batch size. It uses a GPU if
there is one and otherwise any OpenCL device, such as PoCL on the CPU.

Not covered: missing values, factors, more than two classes, out-of-bag error.
