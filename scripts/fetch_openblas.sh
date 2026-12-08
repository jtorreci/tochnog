#!/bin/bash
# Fetch OpenBLAS (optimized BLAS + LAPACK) without root into
# external-downloads/openblas-runtime (see manual-user/solver_build_selection).
#
# The Debian package libopenblas0-pthread ships drop-in libblas.so.3 and
# liblapack.so.3 (same sonames as the reference libraries that tochnog
# links), so no rebuild is needed: build_safe.sh with TN_BLAS=openblas, or
# any run with
#   LD_LIBRARY_PATH=external-downloads/openblas-runtime:external-downloads/numlib-runtime
# uses OpenBLAS. libgfortran.so.5 comes from numlib-runtime (or the system).
#
# OpenBLAS is BSD-3-Clause.

set -euo pipefail
REPO_DIR="$(cd "$(dirname "$0")/.." && pwd)"
OB_VERSION="0.3.29+ds-3"
OB_DEB="libopenblas0-pthread_${OB_VERSION}_amd64.deb"
OB_URL="https://deb.debian.org/debian/pool/main/o/openblas/$OB_DEB"
OB_SHA256="e3541ee2c956c64383054ba116fb6ef86bbaf40035d64e1795185029fdcf0807"
DEST="$REPO_DIR/external-downloads/openblas-runtime"

work="$(mktemp -d)"
trap 'rm -rf "${work:?}"' EXIT
echo "==> Downloading $OB_DEB"
curl -fsSL -o "$work/$OB_DEB" "$OB_URL"
echo "$OB_SHA256  $work/$OB_DEB" | sha256sum -c -
dpkg-deb -x "$work/$OB_DEB" "$work/x"
src="$work/x/usr/lib/x86_64-linux-gnu/openblas-pthread"
mkdir -p "$DEST"
# Real copies (cp -L): the NAS filesystem has no symlinks.
for f in libblas.so.3 liblapack.so.3 libopenblas.so.0; do
  cp -L "$src/$f" "$DEST/$f"
done
cat > "$DEST/README.txt" <<EOF
OpenBLAS $OB_VERSION (Debian $OB_DEB, sha256 $OB_SHA256), BSD-3-Clause.
Drop-in libblas.so.3 / liblapack.so.3 for tochnog: put this directory first
in LD_LIBRARY_PATH (scripts/build_safe.sh does it with TN_BLAS=openblas).
Fetched by scripts/fetch_openblas.sh.
EOF
echo "==> OpenBLAS installed in $DEST"
