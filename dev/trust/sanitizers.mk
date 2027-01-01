# Compiler settings for a build that reports memory errors and undefined
# behaviour (reads and writes out of bounds, use after free, integer overflow,
# bad shifts, ...) the moment they happen:
#   R_MAKEVARS_USER=$PWD/dev/trust/sanitizers.mk R CMD INSTALL --no-test-load --no-byte-compile .
# Alignment and vptr checks are off: the first only fires in the vector loads,
# which allow any alignment, the second needs type information R packages lack.
CXX17 = g++ -std=gnu++17 -fsanitize=address,undefined -fno-sanitize=alignment,vptr -fno-omit-frame-pointer
CXX17STD =
CXX17FLAGS = -O1 -g1 -D_GLIBCXX_ASSERTIONS
SHLIB_CXX17LD = g++ -fsanitize=address,undefined
