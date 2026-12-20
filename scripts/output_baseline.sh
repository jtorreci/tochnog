#!/usr/bin/env bash
# Byte-identical output baseline for refactors that must not change results
# (C209, odd/tasks/c209-modernization.md S4).
#
#   scripts/output_baseline.sh run <binary> <outdir> [input_dir ...]
#   scripts/output_baseline.sh compare <outdir_a> <outdir_b>
#   scripts/output_baseline.sh normalize <outdir>   (re-apply the file rules)
#   scripts/output_baseline.sh snapshot <snapdir> [input_dir ...]
#
# snapshot: freezes the input directories once (any copy error is fatal);
# runs given TN_BASELINE_INPUTS=<snapdir> start from exactly those files.
# Without it, each run takes its own snapshot of the input directories,
# and compare refuses two baselines whose inputs differ (the suite
# directories hold untracked leftovers that the NAS may change).
#
# run: every *.dat below the input directories (default: the internal suite
# validation-suite/test-2014, validation-suite/test-2026 and the sfnet corpus
# external-downloads/sfnet/extracted) is run with <binary>. Each input
# directory is copied to a scratch area first, so the repository is never
# written. For every input, <outdir> receives:
#   <dir>/<input>/rc          exit status
#   <dir>/<input>/stdout      stdout + stderr, run-dependent lines removed
#   <dir>/<input>/files/...   every file the run created or modified
# compare: lists the inputs whose rc, stdout or files differ and exits 1
# when any does.
#
# Environment:
#   TN_BASELINE_JOBS     parallel shards (default 4, at most 4 locally);
#                        compare only baselines taken with the same value:
#                        the inputs of one shard run in a fixed order in the
#                        same copy, so a later input may read an earlier
#                        output, as in the suite.
#   TN_BASELINE_TIMEOUT  seconds per input (default 300)
#   TN_BASELINE_SCRATCH  scratch area (default: mktemp -d)
#   TN_BASELINE_INPUTS   snapshot dir from the snapshot command
#   TN_BASELINE_IGNORE   extended regex of paths (relative to <outdir>) that
#                        compare skips, for outputs proven run-dependent by
#                        two runs of the same binary
#   TN_BASELINE_PROCESSORS  number of threads (TOCHNOG_OPTIONS_PROCESSORS);
#                        1 gives a run-independent stdout (see cmd_run)
#   TN_MEMLIMIT_KB       ulimit -v per run (default 4000000)
set -u

die() { echo "output_baseline: $*" >&2; exit 2; }

REPO_DIR=$(cd "$(dirname "$0")/.." && pwd)
DEFAULT_DIRS=( "$REPO_DIR/validation-suite/test-2014"
               "$REPO_DIR/validation-suite/test-2026"
               "$REPO_DIR/external-downloads/sfnet/extracted" )

# Lines that change from run to run of the same binary.
filter_stdout() {
  grep -v -E '^(Tochnog GNU executable: |CPU time: )'
}

# Run-dependent content of written files, replaced by a fixed marker:
#  - .dbs: time_at_start / time_calculation (wall clock and CPU seconds,
#    top.cc) and tochnog_version (build date); every other record is kept;
#  - .frd: the 1UDATE / 1UTIME header lines (print_fr.cc);
#  - .gz: the gzip header holds a time stamp; the file is replaced by its
#    decompressed content <name>.gz.unzipped, then normalized as above.
normalize_file() {
  local f="$1" inner
  case "$f" in
    *.gz)
      inner="$f.unzipped"
      gzip -dc -- "$f" > "$inner" 2>/dev/null || cp -p -- "$f" "$inner"
      rm -f -- "$f"
      normalize_text "$inner" "${f%.gz}" ;;
    *.gz.unzipped) normalize_text "$f" "${f%.gz.unzipped}" ;;
    *) normalize_text "$f" "$f" ;;
  esac
}

normalize_text() {
  # $1 file to edit, $2 name that selects the rule
  case "$2" in
    *.dbs)
      grep -Iq . "$1" 2>/dev/null &&
        sed -i -E 's/^(time_at_start|time_calculation|tochnog_version)([[:space:]].*)?$/\1 <run-dependent>/' "$1" ;;
    *.frd)
      sed -i -E 's/^( +1U(DATE|TIME)) .*$/\1 <run-dependent>/' "$1" ;;
  esac
}

normalize_tree() {
  local f
  find "$1" -type f -path '*/files/*' \( -name '*.dbs' -o -name '*.frd' -o -name '*.gz' -o -name '*.gz.unzipped' \) -print0 |
    while IFS= read -r -d '' f; do normalize_file "$f"; done
}

run_shard() {
  # $1 shard copy root, $2 outdir, $3 list file "<dir_key>\t<rel .dat>"
  local root="$1" out="$2" list="$3" key rel dir base dest stamp rc
  stamp="$root/.baseline_stamp"
  while IFS=$'\t' read -r key rel; do
    dir="$root/$key/$(dirname "$rel")"
    base=$(basename "$rel" .dat)
    dest="$out/$key/${rel%.dat}"
    mkdir -p "$dest/files"
    # tn.log is appended by every run in a directory: start it per input
    rm -f "$dir/tn.log"
    touch "$stamp"
    sleep 0.01
    ( cd "$dir" &&
      ulimit -v "${TN_MEMLIMIT_KB:-4000000}" &&
      LC_ALL=C timeout "${TN_BASELINE_TIMEOUT:-300}" "$BIN" "$base.dat" \
        < /dev/null > "$dest/stdout.raw" 2>&1 )
    rc=$?
    echo "$rc" > "$dest/rc"
    filter_stdout < "$dest/stdout.raw" > "$dest/stdout"
    rm -f "$dest/stdout.raw"
    ( cd "$root/$key" &&
      find . -type f -newer "$stamp" ! -name .baseline_stamp -print0 |
        while IFS= read -r -d '' f; do
          mkdir -p "$dest/files/$(dirname "$f")"
          cp -p "$f" "$dest/files/$f"
        done )
    normalize_tree "$dest"
  done < "$list"
}

inputs_hash() {
  ( cd "$1" && find . -type f ! -name INPUTS -print0 | LC_ALL=C sort -z |
      xargs -0 sha256sum ) | sha256sum | cut -d' ' -f1
}

take_snapshot() {
  # $1 snapshot dir (new), rest: input dirs. Copy errors are fatal: a file
  # the NAS fails to deliver would change the start state of the runs.
  local snap="$1" d; shift
  mkdir -p "$snap"
  for d in "$@"; do
    [ -d "$d" ] || die "no such input directory: $d"
    rsync -a "$d/" "$snap/$(basename "$d")/" ||
      die "copy of $d failed (rsync rc $?): snapshot not usable"
  done
  { printf 'dir %s\n' "$@"; echo "sha256 $(inputs_hash "$snap")"; } > "$snap/INPUTS"
}

cmd_snapshot() {
  [ $# -ge 1 ] || die "usage: snapshot <snapdir> [input_dir ...]"
  local snap="$1"; shift
  [ -e "$snap" ] && die "snapshot dir exists, choose a new one: $snap"
  local dirs=( "$@" )
  [ ${#dirs[@]} -gt 0 ] || dirs=( "${DEFAULT_DIRS[@]}" )
  take_snapshot "$snap" "${dirs[@]}"
  echo "output_baseline: snapshot $snap, $(grep '^sha256' "$snap/INPUTS")"
}

cmd_run() {
  [ $# -ge 2 ] || die "usage: run <binary> <outdir> [input_dir ...]"
  BIN=$(readlink -f "$1"); local out="$2"; shift 2
  [ -x "$BIN" ] || die "not an executable: $BIN"
  [ -e "$out" ] && die "outdir exists, choose a new one: $out"
  local dirs=( "$@" )
  local jobs="${TN_BASELINE_JOBS:-4}"
  [ "$jobs" -ge 1 ] && [ "$jobs" -le 4 ] || die "TN_BASELINE_JOBS must be 1..4"
  local scratch="${TN_BASELINE_SCRATCH:-}"
  [ -n "$scratch" ] || scratch=$(mktemp -d)
  mkdir -p "$out" "$scratch"
  out=$(readlink -f "$out")

  local numlib="$REPO_DIR/external-downloads/numlib-runtime"
  [ -d "$numlib" ] && export LD_LIBRARY_PATH="$numlib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
  export BIN
  # TN_BASELINE_PROCESSORS=1: one thread (TOCHNOG_OPTIONS_PROCESSORS, used
  # when the input has no options_processors record): messages printed
  # inside the thread-pool loops then come out in a fixed order. Unset: the
  # program default (all processors); compare stdout only in serial mode.
  if [ -n "${TN_BASELINE_PROCESSORS:-}" ]; then
    export TOCHNOG_OPTIONS_PROCESSORS="$TN_BASELINE_PROCESSORS"
  fi

  # Frozen inputs: TN_BASELINE_INPUTS (a snapshot taken once with the
  # snapshot command, shared by the runs to compare) or a private snapshot.
  local snap="${TN_BASELINE_INPUTS:-}"
  if [ -n "$snap" ]; then
    [ ${#dirs[@]} -eq 0 ] || die "give either input dirs or TN_BASELINE_INPUTS"
    [ -f "$snap/INPUTS" ] || die "not a snapshot (no INPUTS): $snap"
    [ "$(inputs_hash "$snap")" = "$(sed -n 's/^sha256 //p' "$snap/INPUTS")" ] ||
      die "snapshot changed since it was taken: $snap"
  else
    [ ${#dirs[@]} -gt 0 ] || dirs=( "${DEFAULT_DIRS[@]}" )
    snap="$scratch/inputs"
    take_snapshot "$snap" "${dirs[@]}"
  fi
  dirs=()
  for d in "$snap"/*/; do dirs+=( "${d%/}" ); done

  # Input list, sorted, then dealt round-robin to the shards.
  local all="$scratch/inputs.tsv" d key i=0
  : > "$all"
  for d in "${dirs[@]}"; do
    [ -d "$d" ] || die "no such input directory: $d"
    key=$(basename "$d")
    ( cd "$d" && find . -name '*.dat' -type f | sed 's|^\./||' | LC_ALL=C sort ) |
      while read -r rel; do printf '%s\t%s\n' "$key" "$rel"; done >> "$all"
  done
  local s
  for s in $(seq 0 $((jobs-1))); do
    : > "$scratch/shard$s.tsv"
    mkdir -p "$scratch/shard$s"
    for d in "${dirs[@]}"; do
      cp -a "$d" "$scratch/shard$s/$(basename "$d")" ||
        die "copy of $d to shard $s failed"
    done
  done
  while IFS= read -r line; do
    printf '%s\n' "$line" >> "$scratch/shard$((i % jobs)).tsv"
    i=$((i+1))
  done < "$all"
  echo "output_baseline: $i inputs, $jobs shards, binary $BIN"
  { echo "binary $BIN"; sha256sum "$BIN"; echo "jobs $jobs"; echo "inputs $i";
    echo "processors ${TN_BASELINE_PROCESSORS:-default}";
    sed 's/^/inputs /' "$snap/INPUTS"; } > "$out/MANIFEST"

  for s in $(seq 0 $((jobs-1))); do
    run_shard "$scratch/shard$s" "$out" "$scratch/shard$s.tsv" &
  done
  wait
  [ -z "${TN_BASELINE_SCRATCH:-}" ] && rm -rf -- "${scratch:?}"
  echo "output_baseline: done, outputs in $out"
}

# Outputs that differ between two runs of the same binary even with
# TN_BASELINE_PROCESSORS=1 (measured 2026-12-20, 2181 inputs, frozen inputs):
# pool_nested_exit_error1 sets options_processors 4 itself and stops with an
# error inside a pool worker; the "Last routines" trace depends on which
# worker reaches exit first.
KNOWN_RUN_DEPENDENT='^test-2026/pool_nested_exit_error1/stdout$'

cmd_compare() {
  [ $# -eq 2 ] || die "usage: compare <outdir_a> <outdir_b>"
  local a="$1" b="$2" ign="${TN_BASELINE_IGNORE:-}"
  [ -d "$a" ] && [ -d "$b" ] || die "both outdirs must exist"
  local ha hb
  ha=$(grep '^inputs sha256' "$a/MANIFEST" 2>/dev/null)
  hb=$(grep '^inputs sha256' "$b/MANIFEST" 2>/dev/null)
  [ -n "$ha" ] && [ "$ha" = "$hb" ] ||
    die "the two baselines were not taken from the same inputs (MANIFEST 'inputs sha256')"
  local diffs
  diffs=$(LC_ALL=C diff -rq --exclude=MANIFEST "$a" "$b" |
    sed -E "s#^Files $a/(.*) and $b/.* differ\$#\1#; s#^Only in ($a|$b)/?(.*): (.*)\$#\2/\3 (only in \1)#")
  diffs=$(printf '%s\n' "$diffs" | grep -v -E "$KNOWN_RUN_DEPENDENT")
  [ -n "$ign" ] && diffs=$(printf '%s\n' "$diffs" | grep -v -E "$ign")
  diffs=$(printf '%s\n' "$diffs" | sed '/^$/d')
  local n_in
  n_in=$(find "$a" -name rc -type f | wc -l)
  if [ -z "$diffs" ]; then
    echo "output_baseline: identical ($n_in inputs)"
    return 0
  fi
  echo "output_baseline: $(printf '%s\n' "$diffs" | wc -l) differing paths ($n_in inputs):"
  printf '%s\n' "$diffs"
  return 1
}

case "${1:-}" in
  run) shift; cmd_run "$@" ;;
  snapshot) shift; cmd_snapshot "$@" ;;
  compare) shift; cmd_compare "$@" ;;
  normalize) shift; [ $# -eq 1 ] && [ -d "$1" ] || die "usage: normalize <outdir>"
    normalize_tree "$1" ;;
  *) die "usage: run <binary> <outdir> [input_dir ...] | compare <a> <b> | snapshot <snapdir> [input_dir ...] | normalize <outdir>" ;;
esac
