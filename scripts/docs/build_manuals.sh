#!/usr/bin/env bash
# Build the three GNU-style manuals from their Markdown sources.
set -euo pipefail

ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
TOP="$ROOT/ProjectDocs/texinfo"
OUT="$ROOT/build/docs"
GENERATED="$OUT/texinfo"
HTML="$OUT/html"
LOGS="$OUT/logs"
mkdir -p "$GENERATED" "$HTML" "$LOGS"
export LC_ALL=C

for tool in python3 texi2any texi2pdf; do
    command -v "$tool" >/dev/null || {
        echo "build_manuals.sh: required tool not found: $tool" >&2
        exit 1
    }
done

run_logged() {
    local log=$1
    shift
    if ! "$@" >"$log" 2>&1; then
        cat "$log" >&2
        return 1
    fi
}

copy_figures() {
    local source=$1
    local destination=$2
    if [[ -d "$source/fig" ]]; then
        mkdir -p "$destination/fig"
        cp -R "$source/fig/." "$destination/fig/"
    fi
}

build_one() {
    local manual=$1
    local kind=$2
    shift 2
    local source="$GENERATED/$manual"
    local body="$source/$manual-body.texi"
    local top="$TOP/$manual.texi"
    local html="$HTML/$manual"

    echo "Generating $manual from Markdown"
    rm -rf "$source" "$html" "$HTML/${manual}_html"
    mkdir -p "$source" "$html"
    python3 "$ROOT/scripts/docs/md2texi.py" --manual "$kind" --output "$body" "$@"

    if [[ "$kind" == "verification" ]]; then
        copy_figures "$ROOT/ProjectDocs" "$source"
        copy_figures "$ROOT/validation-suite" "$source"
    else
        copy_figures "$1" "$source"
        # Part I chapters keep their figures in book/fig/; merge them into the
        # same generated fig/ directory so HTML and PDF resolve fig/<name>.
        copy_figures "$1/book" "$source"
    fi

    echo "Building $manual HTML"
    (
        cd "$source"
        run_logged "$LOGS/$manual-html.log" \
            texi2any --html --split=node --css-ref=gnu-manual.css \
            -c HTML_MATH=mathjax -I "$source" -I "$TOP" \
            --output="$html" "$top"
    )
    # Texinfo's cross-manual URLs use the conventional <manual>_html name.
    # Keep the contracted output directory and make those URLs resolve too.
    ln -s "$manual" "$HTML/${manual}_html"
    cp "$TOP/gnu-manual.css" "$html/gnu-manual.css"
    if [[ -d "$source/fig" ]]; then
        cp -R "$source/fig" "$html/fig"
    fi

    echo "Building $manual Info"
    (
        cd "$source"
        run_logged "$LOGS/$manual-info.log" \
            texi2any --info -I "$source" -I "$TOP" \
            --output="$OUT/$manual.info" "$top"
    )

    echo "Building $manual PDF"
    (
        cd "$source"
        run_logged "$LOGS/$manual-pdf.log" \
            texi2pdf --batch --build-dir="$source/pdf-build" \
            -I "$source" -I "$TOP" --output="$OUT/$manual.pdf" "$top"
    )
}

build_one tochnog-user user "$ROOT/ProjectDocs/manual-user"
build_one tochnog-developer developer "$ROOT/ProjectDocs/manual-developer"
build_one tochnog-verification verification \
    "$ROOT/ProjectDocs/VERIFICATION.md" \
    "$ROOT/ProjectDocs/DIVERGENCES-PROFESSIONAL.md" \
    "$ROOT/validation-suite/README.md"

echo "Manual outputs:"
printf '  %s\n' \
    "$OUT/html/tochnog-user/index.html" \
    "$OUT/tochnog-user.pdf" \
    "$OUT/tochnog-user.info" \
    "$OUT/html/tochnog-developer/index.html" \
    "$OUT/tochnog-developer.pdf" \
    "$OUT/tochnog-developer.info" \
    "$OUT/html/tochnog-verification/index.html" \
    "$OUT/tochnog-verification.pdf" \
    "$OUT/tochnog-verification.info"
