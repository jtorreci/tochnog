#!/bin/bash
# build_suitesparse.sh - build the SuiteSparse direct solvers used by the
# -matrix_cholmod / -matrix_umfpack solver types (so_linear.cc) WITHOUT root.
#
# Builds the static libraries of SuiteSparse_config, AMD, CAMD, COLAMD,
# CCOLAMD, CHOLMOD and UMFPACK and installs them, with their headers, into
#   external-downloads/suitesparse-$SS_VERSION/{lib,include}
# where scripts/build_safe.sh finds them (it links them only when present).
#
# - cmake: the system one, or a private copy in a Python venv (pip cmake).
# - BLAS / LAPACK: external-downloads/numlib-runtime (reference, 32-bit
#   integers), or the system libblas.so.3 / liblapack.so.3.
# - No OpenMP, no CUDA, no Fortran.
#
# Licenses (all compatible with the GPL-2.0+ of Tochnog): CHOLMOD Core
# LGPL-2.1+, CHOLMOD Supernodal / UMFPACK GPL-2.0+, AMD / CAMD / COLAMD /
# CCOLAMD BSD-3, SuiteSparse_config BSD-3.
#
# Usage: scripts/build_suitesparse.sh        (work dir: $TN_SS_WORK or a
#        fresh mktemp -d under $TMPDIR; the tarball is cached in it when
#        TN_SS_WORK is given)
set -euo pipefail

SS_VERSION=7.14.1
SS_SHA256=81e560e1f74546df139edb765b3f5bc865866da23062312ffe8fd821063c8397
SS_URL="https://github.com/DrTimothyAldenDavis/SuiteSparse/archive/refs/tags/v$SS_VERSION.tar.gz"

REPO_DIR="$(cd "$(dirname "$0")/.." && pwd)"
PREFIX="$REPO_DIR/external-downloads/suitesparse-$SS_VERSION"
WORK="${TN_SS_WORK:-$(mktemp -d "${TMPDIR:-/tmp}/tn-suitesparse.XXXXXX")}"
mkdir -p "$WORK"

# cmake
CMAKE="$(command -v cmake || true)"
if [ -z "$CMAKE" ]; then
  if [ ! -x "$WORK/venv/bin/cmake" ]; then
    echo "==> cmake not found: installing a private copy (pip) in $WORK/venv"
    python3 -m venv "$WORK/venv"
    "$WORK/venv/bin/pip" install -q cmake
  fi
  CMAKE="$WORK/venv/bin/cmake"
fi
echo "==> cmake: $("$CMAKE" --version | head -1)"

# BLAS / LAPACK
NUMLIB="$REPO_DIR/external-downloads/numlib-runtime"
if [ -f "$NUMLIB/libblas.so.3" ] && [ -f "$NUMLIB/liblapack.so.3" ]; then
  BLAS_LIB="$NUMLIB/libblas.so.3"; LAPACK_LIB="$NUMLIB/liblapack.so.3"
  GFORTRAN_LIB="$NUMLIB/libgfortran.so.5"
  export LD_LIBRARY_PATH="$NUMLIB${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
else
  BLAS_LIB="$(ldconfig -p | awk '/libblas.so.3 /{print $NF; exit}')"
  LAPACK_LIB="$(ldconfig -p | awk '/liblapack.so.3 /{print $NF; exit}')"
  GFORTRAN_LIB="$(ldconfig -p | awk '/libgfortran.so.5 /{print $NF; exit}')"
fi
[ -n "$BLAS_LIB" ] && [ -n "$LAPACK_LIB" ] || { echo "!! BLAS / LAPACK not found"; exit 1; }
echo "==> BLAS: $BLAS_LIB  LAPACK: $LAPACK_LIB"

# source
TGZ="$WORK/SuiteSparse-$SS_VERSION.tar.gz"
if [ ! -f "$TGZ" ]; then
  echo "==> downloading $SS_URL"
  curl -sSL -o "$TGZ" "$SS_URL"
fi
echo "$SS_SHA256  $TGZ" | sha256sum -c - >/dev/null || {
  echo "!! checksum mismatch for $TGZ"; exit 1; }
rm -rf "${WORK:?}/src"
mkdir -p "$WORK/src"
tar -xzf "$TGZ" -C "$WORK/src" --strip-components=1

# configure, build, install (static only)
"$CMAKE" -S "$WORK/src" -B "$WORK/build" \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_INSTALL_PREFIX="$PREFIX" \
  -DSUITESPARSE_ENABLE_PROJECTS="suitesparse_config;amd;camd;colamd;ccolamd;cholmod;umfpack" \
  -DBUILD_SHARED_LIBS=OFF -DBUILD_STATIC_LIBS=ON \
  -DSUITESPARSE_USE_OPENMP=OFF -DSUITESPARSE_USE_CUDA=OFF \
  -DSUITESPARSE_USE_FORTRAN=OFF -DSUITESPARSE_DEMOS=OFF \
  -DBUILD_TESTING=OFF -DSUITESPARSE_USE_STRICT=ON \
  -DSUITESPARSE_USE_64BIT_BLAS=OFF \
  -DBLA_VENDOR=Generic \
  -DBLAS_LIBRARIES="$BLAS_LIB;$GFORTRAN_LIB" \
  -DLAPACK_LIBRARIES="$LAPACK_LIB" \
  -DCMAKE_POSITION_INDEPENDENT_CODE=ON > "$WORK/configure.log" 2>&1 || {
  echo "!! cmake configure failed, see $WORK/configure.log"; tail -30 "$WORK/configure.log"; exit 1; }
"$CMAKE" --build "$WORK/build" -j 4 > "$WORK/build.log" 2>&1 || {
  echo "!! build failed, see $WORK/build.log"; tail -30 "$WORK/build.log"; exit 1; }
rm -rf "${PREFIX:?}"
"$CMAKE" --install "$WORK/build" > "$WORK/install.log" 2>&1 || {
  echo "!! install failed, see $WORK/install.log"; tail -30 "$WORK/install.log"; exit 1; }
cat > "$PREFIX/README.txt" <<EOF
SuiteSparse $SS_VERSION (static: SuiteSparse_config, AMD, CAMD, COLAMD,
CCOLAMD, CHOLMOD, UMFPACK), built by scripts/build_suitesparse.sh.
Source: $SS_URL (sha256 $SS_SHA256).
BLAS: $BLAS_LIB  LAPACK: $LAPACK_LIB
EOF
echo "==> installed in $PREFIX"
ls "$PREFIX"/lib*/*.a
