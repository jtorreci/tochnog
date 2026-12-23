#!/usr/bin/env bash
# Documentation gate for factory units that change no code (odd/tasks/docs-audit-gnu-style.md).
#
#   scripts/factory/docs_gate.sh <label>
#
# Run from a team worktree. Checks the committed HEAD of branch port/<unit> against its merge base with
# port/integration:
#   surface  every changed path matches a line of "## Allowed edit surfaces" in odd/factory/<unit>.md
#   code     no source, header, makefile or test-input file changed
#   links    scripts/docs/check_pages.py on every changed .md (broken links are errors)
#   commands every line of "## Gate commands" in the team file, run with bash -c and a 900 s timeout, rc 0
# The report goes to $TN_FACTORY_DIR/reports/<label>.txt and ends with GATE PASS or GATE FAIL.
set -uo pipefail
label=${1:?label}
FACTORY=${TN_FACTORY_DIR:-$HOME/dev/tochnog-factory}
mkdir -p "$FACTORY/reports"
rep="$FACTORY/reports/$label.txt"
branch=$(git rev-parse --abbrev-ref HEAD)
unit=${branch#port/}
team="odd/factory/$unit.md"
status=PASS
fail() { echo "FAIL    $1" >> "$rep"; status=FAIL; }
{
  echo "label   $label"; echo "mode    docs"; echo "commit  $(git rev-parse HEAD)"; echo "branch  $branch"
  echo "started $(date -Iseconds)"
} > "$rep"
[[ -f $team ]] || { fail "no team file $team"; echo "GATE FAIL" >> "$rep"; cat "$rep"; exit 1; }
base=$(git merge-base HEAD port/integration)
echo "base    $base" >> "$rep"
mapfile -t changed < <(git diff --name-only "$base" HEAD)
echo "changed ${#changed[@]} files" >> "$rep"
mapfile -t globs < <(awk '/^## Allowed edit surfaces/{f=1;next} /^## /{f=0} f&&NF{print $1}' "$team")
for p in "${changed[@]}"; do
  ok=0
  for g in "${globs[@]}"; do
    # shellcheck disable=SC2053
    [[ $p == $g ]] && { ok=1; break; }
  done
  (( ok )) || fail "outside allowed surfaces: $p"
  case $p in
    *.cc|*.h|*.f|*.c|makefile*|Makefile*|validation-suite/*.dat|validation-suite/*/*.dat) fail "code or test input changed: $p" ;;
  esac
done
mapfile -t mds < <(printf '%s\n' "${changed[@]}" | grep -E '\.md$' | while read -r f; do [[ -f $f ]] && echo "$f"; done)
if (( ${#mds[@]} )); then
  python3 scripts/docs/check_pages.py "${mds[@]}" > "$FACTORY/reports/$label.pages.txt" 2>&1 || fail "broken links (see $label.pages.txt)"
  echo "pages   $(tail -1 "$FACTORY/reports/$label.pages.txt") (log $FACTORY/reports/$label.pages.txt)" >> "$rep"
fi
i=0
while IFS= read -r cmd; do
  [[ -z $cmd ]] && continue
  i=$((i+1)); log="$FACTORY/reports/$label.cmd$i.txt"
  timeout 900 bash -c "$cmd" > "$log" 2>&1; rc=$?
  echo "command $i rc=$rc: $cmd (log $log)" >> "$rep"
  tail -3 "$log" | sed 's/^/  | /' >> "$rep"
  (( rc == 0 )) || fail "gate command $i"
done < <(awk '/^## Gate commands/{f=1;next} /^## /{f=0} f&&/^    /{sub(/^    /,""); print}' "$team")
echo "ended   $(date -Iseconds)" >> "$rep"
echo "GATE $status" >> "$rep"
cat "$rep"
[[ $status == PASS ]]
