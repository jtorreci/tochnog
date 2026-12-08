#!/bin/bash
# Build the two distributable binaries of Tochnog GNU (clean builds,
# through scripts/build_safe.sh; see manual-user/solver_build_selection):
#   build/tochnog-minimal  Bi-CG + LAPACK band LU only (no optional solver
#                          library needed at build or run time)
#   build/tochnog-full     every optional solver installed (TN_SOLVERS=auto;
#                          MKL PARDISO never included)
# build/tochnog, the development binary, is not touched.
#
# Usage: scripts/build_variants.sh [minimal|full ...]   (default: both)
#   TN_SKIP_SUITE=1 skips the test suite of each build.

set -uo pipefail
REPO_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$REPO_DIR"

variants=( "$@" )
[ ${#variants[@]} -eq 0 ] && variants=( minimal full )

for v in "${variants[@]}"; do
  case "$v" in
    minimal) solvers=minimal ;;
    full)    solvers=auto ;;
    *) echo "!! unknown variant '$v' (minimal, full)"; exit 1 ;;
  esac
  echo "==> Variant $v: TN_SOLVERS=$solvers -> build/tochnog-$v"
  if ! TN_SOLVERS="$solvers" TN_BIN="tochnog-$v" scripts/build_safe.sh --clean; then
    echo "!! variant $v failed"
    exit 1
  fi
done
# The last clean build left its objects behind: remove them so that the
# next build_safe.sh without --clean cannot link objects of a variant.
rm -f ./*.o
echo "==> Built: ${variants[*]/#/build/tochnog-}"
