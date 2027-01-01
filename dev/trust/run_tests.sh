#!/usr/bin/env bash
# Runs every test file against the installed package, each in an R process of
# its own and several at a time, so that a crash in one file cannot hide the
# rest. Fails on a failed test, a crash, or a report from a sanitizer.
#
#   dev/trust/run_tests.sh [processes] [pattern] [--sanitized]
#
# --sanitized: the installed package was built with dev/trust/sanitizers.mk.
set -u
cd "$(dirname "$0")/../../tests/testthat" || exit 1
jobs=${1:-4}; pattern=${2:-.}
export OUT; OUT=$(mktemp -d)
if [ "${3:-}" = "--sanitized" ]; then
  # Stack-use-after-return is off because GCC misaligns AVX-512 variables with it
  # (GCC bug 110027). R never frees everything at exit, hence no leak check.
  export ASAN_OPTIONS=detect_leaks=0:detect_stack_use_after_return=0:allocator_may_return_null=1
  export UBSAN_OPTIONS=print_stacktrace=1
  PRELOAD="$(gcc -print-file-name=libasan.so) $(gcc -print-file-name=libubsan.so)"
fi
export PRELOAD=${PRELOAD:-}
one() {
  LD_PRELOAD="$PRELOAD" timeout 2400 Rscript -e 'f <- commandArgs(TRUE); library(testthat); library(roadrunner)
    r <- as.data.frame(test_file(f, package = "roadrunner", load_package = "installed", reporter = "check"))
    if (any(r$failed > 0 | r$error)) quit(status = 1)' "$1" > "$OUT/$1.log" 2>&1
  code=$?
  if grep -qE "runtime error:|ERROR: AddressSanitizer" "$OUT/$1.log"; then code=99; fi
  if [ $code -ne 0 ]; then
    echo "FAILED $1 (exit $code)"; cp "$OUT/$1.log" "$OUT/$1.failed"
  fi
}
export -f one
ls test-*.R | grep -E "$pattern" | xargs -P "$jobs" -I{} bash -c 'one {}'
n=$(ls "$OUT" | grep -c '[.]log$'); bad=$(ls "$OUT" | grep -c '[.]failed$')
for f in "$OUT"/*.failed; do [ -e "$f" ] && { echo "== $f"; cut -c1-250 "$f" | tail -n 120; }; done
echo "$n test files run, $bad failed"
[ "$n" -gt 0 ] && [ "$bad" -eq 0 ]
