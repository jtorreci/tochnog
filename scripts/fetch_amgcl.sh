#!/bin/bash
# Fetch AMGCL (header-only algebraic multigrid, MIT) into
# external-downloads/amgcl-1.5.1 for -matrix_amgcl (TN_SOLVERS amgcl;
# see manual-user/matrix_amgcl). Used without Boost (AMGCL_NO_BOOST).

set -euo pipefail
REPO_DIR="$(cd "$(dirname "$0")/.." && pwd)"
AMGCL_VERSION="1.5.1"
AMGCL_URL="https://github.com/ddemidov/amgcl/archive/refs/tags/$AMGCL_VERSION.tar.gz"
AMGCL_SHA256="46b0dea88ccdcefb2dccd8aabaabbe09f660ca90f1f0290d0169adeb324b679a"
DEST="$REPO_DIR/external-downloads/amgcl-$AMGCL_VERSION"

work="$(mktemp -d)"
trap 'rm -rf "${work:?}"' EXIT
echo "==> Downloading AMGCL $AMGCL_VERSION"
curl -fsSL -o "$work/amgcl.tar.gz" "$AMGCL_URL"
echo "$AMGCL_SHA256  $work/amgcl.tar.gz" | sha256sum -c -
tar -xzf "$work/amgcl.tar.gz" -C "$work"
mkdir -p "$DEST"
cp -r "$work/amgcl-$AMGCL_VERSION/amgcl" "$work/amgcl-$AMGCL_VERSION/LICENSE.md" "$DEST/"
echo "==> AMGCL headers installed in $DEST"
