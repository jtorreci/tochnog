#!/usr/bin/env bash
# Factory gate for the C++ port (odd/tasks/cpp-port-factory.md S7).
#
#   scripts/factory/gate.sh <label> [quick|full]
#
# Run it from the root of a team worktree. It builds the COMMITTED state
# (git archive HEAD), never the working tree, so every report names the exact
# commit it checked. Builds and suites are serialised machine-wide through one
# flock: only one clean build and at most 4 tochnog jobs run at a time.
#
#   quick: clean build without the suite or unit tests, plus the buffer audit.
#   full:  clean build with the unit tests (reported as their own "unit tests"
#          step) and the suite, the buffer audit, and the
#          byte-identical comparison of the suite and corpus outputs against the
#          frozen C line (the oracle in $TN_FACTORY_DIR/oracle).
#
# Exit status: 0 when every step passed, 1 otherwise. The report is written to
# $TN_FACTORY_DIR/reports/<label>.txt; its last line is "GATE PASS" or
# "GATE FAIL: <step>".
set -uo pipefail

FACTORY=${TN_FACTORY_DIR:-$HOME/dev/tochnog-factory}
label=${1:-}
mode=${2:-full}
if [[ ! $label =~ ^[A-Za-z0-9._-]+$ ]]; then
  echo "usage: scripts/factory/gate.sh <label> [quick|full]  (label: letters, digits, . _ -)" >&2
  exit 2
fi
if [[ $mode != quick && $mode != full ]]; then
  echo "mode must be quick or full" >&2
  exit 2
fi
repo=$(git rev-parse --show-toplevel) || exit 2
main_repo=$(cd "$(git -C "$repo" rev-parse --git-common-dir)/.." && pwd)
deps="$main_repo/external-downloads"
oracle="$FACTORY/oracle"
work="$FACTORY/work/$label"
report="$FACTORY/reports/$label.txt"
mkdir -p "$FACTORY/work" "$FACTORY/reports" "$FACTORY/logs"

commit=$(git -C "$repo" rev-parse HEAD)
dirty=$(git -C "$repo" status --porcelain --untracked-files=no | wc -l)

exec 9>"$FACTORY/build.lock"
echo "gate $label: waiting for the build lock ($FACTORY/build.lock)"
flock 9
# Every step below runs with fd 9 closed (9>&-): a child that outlives the gate (a hung test killed only
# through its timeout wrapper) must not keep the lock and block every later gate (L17).
echo "gate $label: lock taken, checking commit $commit ($mode)"

export LC_ALL=C
fail() {
  echo "GATE FAIL: $1" >> "$report"
  echo "gate $label: FAIL at $1 (report $report)"
  exit 1
}

{
  echo "label   $label"
  echo "mode    $mode"
  echo "commit  $commit"
  echo "branch  $(git -C "$repo" rev-parse --abbrev-ref HEAD)"
  echo "dirty   $dirty tracked files modified but not committed (not checked)"
  echo "started $(date -Is)"
} > "$report"

rm -rf "${work:?}"
mkdir -p "$work/src"
git -C "$repo" archive "$commit" | tar -x -C "$work/src" || fail "export of $commit"
ln -s "$deps" "$work/src/external-downloads" || fail "external-downloads link"

cd "$work/src" || fail "work dir"
if [[ $mode == quick ]]; then
  TN_SKIP_SUITE=1 TN_SKIP_UNIT=1 scripts/build_safe.sh --clean > "$work/build.log" 2>&1 9>&-
else
  scripts/build_safe.sh --clean > "$work/build.log" 2>&1 9>&-
fi
rc=$?
echo "build   rc=$rc (log $work/build.log)" >> "$report"
tail -15 "$work/build.log" | sed 's/^/  | /' >> "$report"
# build_safe.sh runs the unit tests (tests/unit) right after the compile and
# before the suite; report them as their own step so a test failure is not
# read as a compile failure.
if [[ $mode == full ]]; then
  {
    n_unit=$(grep -cE '^[a-z_0-9]+_test: ' "$work/build.log")
    n_bad=$(grep -cE '^!! unit test [a-z_0-9]+ (failed|does not build)' "$work/build.log")
    echo "unit    $n_unit programs ran, $n_bad failed or did not build"
    grep -E '^!! unit test|^FAIL' "$work/build.log" | head -20 | sed 's/^/  | /'
  } >> "$report"
  grep -qE '^!! unit test' "$work/build.log" && fail "unit tests"
fi
[[ $rc -eq 0 && -x build/tochnog ]] || fail "build"

python3 scripts/audit_db_buffers.py > "$work/audit.log" 2>&1 9>&-
rc=$?
echo "audit   rc=$rc (log $work/audit.log)" >> "$report"
[[ $rc -eq 0 ]] || fail "audit"

if [[ $mode == full ]]; then
  [[ -d $oracle/inputs && -d $oracle/out ]] || fail "oracle missing in $oracle"
  rm -rf "${work:?}/out"
  TN_BASELINE_INPUTS="$oracle/inputs" TN_BASELINE_PROCESSORS=1 TN_BASELINE_JOBS=4 \
    scripts/output_baseline.sh run build/tochnog "$work/out" > "$work/baseline.log" 2>&1 9>&-
  rc=$?
  echo "baseline run rc=$rc (log $work/baseline.log)" >> "$report"
  [[ $rc -eq 0 ]] || fail "baseline run"
  # Differences the owner accepted as deliberate (odd/factory/accepted-diffs.txt in the
  # tree under test: one extended regex per line, then "# reason"). They are listed in
  # the report, never silently dropped.
  accepted=""
  if [[ -f odd/factory/accepted-diffs.txt ]]; then
    accepted=$(sed -E 's/[[:space:]]*#.*$//; /^[[:space:]]*$/d' odd/factory/accepted-diffs.txt | paste -sd'|')
  fi
  TN_BASELINE_IGNORE="$accepted" \
    scripts/output_baseline.sh compare "$oracle/out" "$work/out" > "$work/compare.log" 2>&1
  rc=$?
  if [[ -n $accepted ]]; then
    echo "accepted diffs (odd/factory/accepted-diffs.txt): $accepted" >> "$report"
    TN_BASELINE_IGNORE="" scripts/output_baseline.sh compare "$oracle/out" "$work/out" 2>&1 |
      grep -E "$accepted" | sed 's/^/  | accepted: /' >> "$report"
  fi
  echo "compare rc=$rc (log $work/compare.log)" >> "$report"
  head -40 "$work/compare.log" | sed 's/^/  | /' >> "$report"
  [[ $rc -eq 0 ]] || fail "byte-identical compare"
fi

echo "ended   $(date -Is)" >> "$report"
echo "GATE PASS" >> "$report"
echo "gate $label: PASS (report $report)"
exit 0
