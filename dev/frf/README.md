# The frf forest engine in roadrunner

roadrunner's random forests (`frf()` and its methods) run on the C++ engine of the
frf package. The engine's sources are copied into
roadrunner unchanged; the R code that drives them was ported from frf and is maintained
here. A forest grown by `roadrunner::frf()` is identical, bit for bit, to the one
`frf::frf()` grows from the same arguments.

## Layout

| Where | What |
|---|---|
| `src/frf/*.h` | frf's headers, byte-identical to `src/*.h` in frf |
| `src/frf_<name>.cpp` | frf's `src/<name>.cpp`, byte-identical (R compiles only `src/*.cpp`) |
| `src/frf_exports.cpp` | generated shims that register the engine's entry points with Rcpp |
| `src/rr_forest_many.cpp` | roadrunner's own: the engine of `frf_many()`, written on the copied headers; a re-sync does not touch it |
| `src/frf/vendor/` | the cpp11 0.5.5 headers the engine is written against, unchanged, with cpp11's MIT licence |
| `R/frf.R`, `R/frf_<name>.R` | the R side, ported from frf's `R/frf.R` and `R/<name>.R` |
| `dev/frf/UPSTREAM` | the frf commit the C++ was copied from |

The copied sources keep their `#include "…"` lines; `src/Makevars` and `src/Makevars.win`
add `-Ifrf -Ifrf/vendor` so that they resolve. The engine's code lives in `namespace frf`.
Each engine source includes `fpcontract.h` first, which turns off floating-point
contraction (fused multiply-add) for that translation unit, so results do not depend on the
platform's FMA support.

cpp11 is not a dependency of roadrunner: its headers are only needed at compile time, and
the copy in `src/frf/vendor/` is the one the engine was tested with.

## What is built

frf can be built without its causal forests. Its `tools/dev/nocausal_manifest.txt` lists
the files that build needs (`[shared]`), the generated glue (`[generated]`) and the files
that belong to the causal forests only (`[causal]`). roadrunner copies every `[shared]`
C++ file and builds with `-DFRF_NO_CAUSAL`; the `[causal]` files are never copied.

frf's own registration glue (`src/cpp11.cpp`, `R/cpp11.R`) is not copied either. Instead,
`dev/frf/make_exports.R` reads frf's `src/cpp11.cpp` and writes `src/frf_exports.cpp`: one
function `frf_<entry point>` per non-causal entry point, marked
`// [[Rcpp::export(rng = false)]]`, whose body is exactly frf's cpp11 wrapper. The shims take
and return `SEXP`, so Rcpp passes values through untouched and the conversions are
cpp11's, as in frf. `Rcpp::compileAttributes()` then registers them as
`_roadrunner_frf_cpp_*`, with R wrappers `frf_cpp_*()` in `R/RcppExports.R`.

All 29 non-causal entry points are registered, and the exported R functions reach them.
Some code inside the shared engine files exists only for the causal forests (for example the
multi-arm causal arms of `frf_multi.cpp`); without the causal entry points it is compiled but
unreachable.

## Re-syncing the engine

From roadrunner's package root:

```sh
dev/frf/sync.sh <path to an frf git checkout> <commit>
```

The script exports the commit with `git archive` (so the working tree's state does not
matter), copies the `[shared]` C++ files, rewrites `src/frf_exports.cpp`, runs
`Rcpp::compileAttributes()` and records the commit hash in `dev/frf/UPSTREAM`. Review the
diff, rebuild, and run the identity check below. If frf's entry points changed, the R call
sites in `R/frf*.R` must follow by hand.

The cpp11 headers are refreshed separately, by copying `inst/include/cpp11.hpp` and
`inst/include/cpp11/` of the cpp11 version frf builds against into `src/frf/vendor/` and
updating the version in `src/frf/vendor/LICENSE`.

Never edit the copied C++ in roadrunner. A fix to the engine goes into frf first and comes
back with a re-sync.

## The R side

The R files were ported from frf nearly verbatim, then trimmed:

- only what `frf()`, `predict()`, `print()`, `importance()`, `predictions()`,
  `timepoints()`, tuning and the `as.data.frame()` method need was taken first; then the
  grf-style fitters (`probability_frf()`, `quantile_frf()`, `survival_frf()`,
  `multi_regression_frf()`, `ll_regression_frf()`, `boosted_regression_frf()`), the
  introspection tools (`get_tree()`, `get_forest_weights()`, `treeInfo()`, `deforest()`,
  `merge_forests()` and the others), the tree plots, `importance_pvalues()` and ranger's
  `holdoutRF()`, `csrf()` and `hshrink()`. frf's causal forests and the estimators built
  on them are not part of roadrunner;
- every branch that served frf's causal forests was removed;
- calls to the engine use the registered names (`frf_cpp_train()`,
  `.Call(\`_roadrunner_frf_cpp_train\`, …)`).

From here on roadrunner owns this R code; it is not kept identical to frf's. Comments of
the form `SPEC n.m` refer to sections of frf's engine specification (`SPEC.md` in frf) and
were kept, in the copied C++ and in the ported R alike.

### The forest's interface

roadrunner's other fitters take `nthreads`, `na.action = c("impute", "omit")` and
`encoding =`. The forest deliberately keeps frf's (and ranger's) interface instead:
`num.threads`, `na.action = "na.learn"` (missing values are learned at each split), native
factor handling, and ranger's field names on the fit. Code written for frf or ranger
therefore runs on roadrunner by changing only the package name.

## Checking identity with frf

```sh
Rscript dev/frf/parity.R <library with frf> <library with roadrunner>
```

`parity.R` loads both packages, fits a fixed set of forests with each (calling every
function through its namespace, since both packages define methods for class `"frf"`),
predicts with each, applies the introspection tools and the other utilities to each fit,
and compares every result with `identical()`, at 1 and 4 threads and after a `saveRDS()`
round trip. It prints `PARITY OK` and the number of comparisons, or
the comparisons that differ. Build frf at the commit in `UPSTREAM` for the check.
