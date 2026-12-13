#!/bin/bash
# Fetch the Intel oneMKL runtime (for -matrix_pardiso with TN_SOLVERS
# mkl_pardiso, see manual-user/solver_build_selection) without root into
# external-downloads/mkl-2026.2.2/lib, from the PyPI wheel "mkl".
#
# oneMKL is PROPRIETARY (Intel Simplified Software License, free of
# charge, LICENSE.txt copied next to the libraries). It is never part of
# the GNU binaries: tochnog opens libmkl_rt.so.3 at run time (dlopen) only
# in a build made with TN_SOLVERS=...,mkl_pardiso, and such a build is for
# private use (the ISSL is not compatible with the GPL for distribution).

set -euo pipefail
REPO_DIR="$(cd "$(dirname "$0")/.." && pwd)"
MKL_VERSION="2026.2.2"
MKL_WHEEL="mkl-$MKL_VERSION-py2.py3-none-manylinux_2_28_x86_64.whl"
MKL_SHA256="da6a4d229212bd108929feab917e250bbed701320b84fdec47676e313c4e6152"
DEST="$REPO_DIR/external-downloads/mkl-$MKL_VERSION"

work="$(mktemp -d)"
trap 'rm -rf "${work:?}"' EXIT
echo "==> Downloading the oneMKL $MKL_VERSION wheel (about 230 MB)"
python3 -m pip download --no-deps --only-binary=:all: \
  --platform manylinux_2_28_x86_64 -d "$work" "mkl==$MKL_VERSION"
echo "$MKL_SHA256  $work/$MKL_WHEEL" | sha256sum -c -
python3 -m zipfile -e "$work/$MKL_WHEEL" "$work/x"
src="$work/x/mkl-$MKL_VERSION.data/data/lib"
mkdir -p "$DEST/lib"
# the single dynamic library, its sequential threading layer and the CPU
# kernels it loads by itself
for f in libmkl_rt.so.3 libmkl_core.so.3 libmkl_sequential.so.3 \
         libmkl_intel_lp64.so.3 libmkl_gf_lp64.so.3 libmkl_def.so.3 \
         libmkl_mc3.so.3 libmkl_avx2.so.3 libmkl_avx512.so.3 libmkl_avx10.so.3 \
         libmkl_vml_def.so.3 libmkl_vml_mc3.so.3 libmkl_vml_avx2.so.3 \
         libmkl_vml_avx512.so.3 libmkl_vml_avx10.so.3 libmkl_vml_cmpt.so.3; do
  cp -L "$src/$f" "$DEST/lib/$f"
done
cp "$work/x/mkl-$MKL_VERSION.dist-info/LICENSE.txt" "$DEST/LICENSE.txt"
echo "==> oneMKL runtime installed in $DEST/lib (proprietary, see LICENSE.txt)"
