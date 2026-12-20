#!/usr/bin/env bash
# C++ unit tests (C209 T2): every tests/unit/*.cc is compiled and linked
# with the objects of the last build except tn.o (main), then run.
# Called by scripts/build_safe.sh right after a successful build, which
# passes the compiler flags of the objects (UT_FLAGS) and the link libraries
# (UT_LIBS). Run by hand after a build:
#   UT_FLAGS="..." UT_LIBS="..." scripts/unit_tests.sh
# The flags are expanded by eval, as the make recipe shell does for
# COMPILER_FLAGS (quoted -D values). Exit 1 when a test fails or does not
# build.
set -u
REPO_DIR=$(cd "$(dirname "$0")/.." && pwd)
cd "$REPO_DIR" || exit 1

[ -f tn.o ] || { echo "unit_tests: no build objects (tn.o) in $REPO_DIR"; exit 1; }
shopt -s nullglob
tests=( tests/unit/*.cc )
[ ${#tests[@]} -gt 0 ] || { echo "unit_tests: no tests"; exit 0; }
objs=()
for o in *.o; do [ "$o" = tn.o ] || objs+=( "$o" ); done

work=$(mktemp -d)
trap 'rm -rf -- "${work:?}"' EXIT
fail=0
for t in "${tests[@]}"; do
  name=$(basename "$t" .cc)
  if ! eval g++ -std=gnu++17 -c -O0 -g -iquote . "${UT_FLAGS:-}" \
       "$t" -o "$work/$name.o" > "$work/$name.build.log" 2>&1 ||
     ! eval g++ "$work/$name.o" "${objs[*]}" "${UT_LIBS:-}" \
       -o "$work/$name" >> "$work/$name.build.log" 2>&1; then
    echo "!! unit test $name does not build:"
    tail -20 "$work/$name.build.log"
    fail=1
    continue
  fi
  ( ulimit -v "${TN_MEMLIMIT_KB:-4000000}" 2>/dev/null
    timeout 120 "$work/$name" ) > "$work/$name.out" 2>&1
  rc=$?
  tail -1 "$work/$name.out"
  if [ "$rc" != 0 ]; then
    grep "^FAIL" "$work/$name.out"
    echo "!! unit test $name failed (rc=$rc)"
    fail=1
  fi
done
exit $fail
