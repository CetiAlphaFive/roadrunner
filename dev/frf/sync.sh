#!/bin/sh
# Copies the frf forest engine's C++ sources into roadrunner and regenerates the shims.
#
# Usage, from roadrunner's package root:
#   dev/frf/sync.sh <frf git checkout> [commit]
#
# The files come from `git archive` of the commit (default HEAD), so they match the hash
# written to dev/frf/UPSTREAM exactly, whatever the state of the checkout's working tree.
# The [shared] list of frf's tools/dev/nocausal_manifest.txt says which files to take:
#   - headers   src/<name>.h   -> src/frf/<name>.h
#   - sources   src/<name>.cpp -> src/frf_<name>.cpp
# Files are copied byte for byte.  frf's Makevars and its R files are not copied: the build
# flags live in roadrunner's src/Makevars*, and the R code is maintained in roadrunner's R/.
# Then dev/frf/make_exports.R rewrites src/frf_exports.cpp from frf's src/cpp11.cpp, and
# Rcpp::compileAttributes() regenerates RcppExports.*.
set -eu

if [ $# -lt 1 ] || [ $# -gt 2 ]; then
  echo "usage: dev/frf/sync.sh <frf git checkout> [commit]" >&2
  exit 2
fi
FRF=$1
REV=${2:-HEAD}
[ -f DESCRIPTION ] && grep -q '^Package: roadrunner$' DESCRIPTION || {
  echo "run from roadrunner's package root" >&2; exit 2; }

HASH=$(git -C "$FRF" rev-parse --verify "$REV^{commit}")
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
git -C "$FRF" archive --format=tar "$HASH" | tar -x -C "$TMP"

MAN="$TMP/tools/dev/nocausal_manifest.txt"
[ -f "$MAN" ] || { echo "no tools/dev/nocausal_manifest.txt at $HASH" >&2; exit 1; }
SHARED=$(awk '/^\[shared\]/{s=1; next} /^\[/{s=0} s && /^src\//' "$MAN")

# Start from a clean slate so that files frf removed do not linger.
rm -f src/frf_*.cpp
[ -d src/frf ] && find src/frf -maxdepth 1 -type f -name '*.h' -exec rm -f {} +
mkdir -p src/frf

n_h=0; n_cpp=0
for f in $SHARED; do
  b=$(basename "$f")
  case "$b" in
    Makevars|Makevars.win) ;;
    *.h)   cp "$TMP/$f" "src/frf/$b"; n_h=$((n_h + 1)) ;;
    *.cpp) cp "$TMP/$f" "src/frf_$b"; n_cpp=$((n_cpp + 1)) ;;
    *) echo "unexpected file in the manifest: $f" >&2; exit 1 ;;
  esac
done

Rscript dev/frf/make_exports.R "$TMP/src/cpp11.cpp"
Rscript -e 'Rcpp::compileAttributes(".")'
echo "$HASH" > dev/frf/UPSTREAM
echo "synced frf $HASH: $n_h headers, $n_cpp sources"
