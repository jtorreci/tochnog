# output_baseline (developer tool)

Byte-identical comparison of everything two binaries write, for refactors that must not change any result
(BACKLOG C209, `odd/tasks/c209-modernization.md` S4). Developer tool only: no input record, so there is no user
manual page.

## Where

- `scripts/output_baseline.sh` (bash, no dependencies beyond coreutils, `diff`, `find`).
- The C++ standard is pinned in `scripts/build_safe.sh` (`COMPILER_CPP=g++ -std=gnu++17`, C209 T1).

## Usage

```
scripts/output_baseline.sh run <binary> <outdir> [input_dir ...]
scripts/output_baseline.sh compare <outdir_a> <outdir_b>
scripts/output_baseline.sh normalize <outdir>
scripts/output_baseline.sh snapshot <snapdir> [input_dir ...]
```

- `run`: runs every `*.dat` below the input directories. Default directories: `validation-suite/test-2014`,
  `validation-suite/test-2026`, `external-downloads/sfnet/extracted`. Each input directory is copied to a scratch
  area once per shard, so the repository is never written.
- `compare`: lists the inputs whose exit status, stdout or files differ; exit 0 when identical, 1 otherwise. It
  refuses (exit 2) two baselines whose `inputs sha256` lines in `MANIFEST` differ.
- `snapshot`: freezes the input directories once; runs with `TN_BASELINE_INPUTS=<snapdir>` start from exactly
  those files (the hash is re-checked before each run).

Typical refactor check (the byte-identity gate is the one-thread mode):

```
scripts/output_baseline.sh snapshot /tmp/x/snap
export TN_BASELINE_INPUTS=/tmp/x/snap
TN_BASELINE_PROCESSORS=1 scripts/output_baseline.sh run old/tochnog /tmp/x/serA
TN_BASELINE_PROCESSORS=1 scripts/output_baseline.sh run new/tochnog /tmp/x/serB
scripts/output_baseline.sh compare /tmp/x/serA /tmp/x/serB
```

For changes to the thread-pool loops, also compare the default (all processors) mode; there only the written
files and the exit status are expected to match, with `TN_BASELINE_IGNORE='/stdout$'` and the known round-off
reduction below.

## Implementation details

- Per input, `<outdir>/<dir>/<input>/` holds `rc`, `stdout` (stdout and stderr) and `files/` (every file the run
  created or modified, found with `find -newer` against a stamp touched before the run).
- Run-dependent stdout lines are removed: `Tochnog GNU executable: <path>. Build date ...` (`top.cc`) and
  `CPU time: ...` (`time.cc`).
- Run-dependent file content is replaced by `<run-dependent>` (`normalize_tree`, also available as the
  `normalize` command): the `time_at_start` and `time_calculation` records of a `.dbs` (wall clock and CPU seconds,
  `top.cc`) and its `tochnog_version` record (build date), the `1UDATE` / `1UTIME` header lines of a `.frd` (`print_fr.cc`); a `.gz` (time stamp in the gzip
  header) is replaced by its decompressed content `<name>.gz.unzipped`, normalized by the rule of `<name>`.
- `TN_BASELINE_PROCESSORS=n` exports `TOCHNOG_OPTIONS_PROCESSORS` (`miscel.cc`, used only when the input has no
  `options_processors` record). Measured 2026-12-20 on 2181 inputs, two runs of the same binary with all
  processors: after the file rules, 10 inputs differ in stdout (error and warning messages printed by several
  threads at once interleave) and one in a file: `post_materi_inertia_summed` of `post_materi_inertia_summed1`
  (9.94891e-17 against 9.95257e-17, a parallel sum of round-off values). With one thread and frozen inputs, the
  old and the `-std=gnu++17` binary (byte-identical) give identical outputs except the stdout of
  `test-2026/pool_nested_exit_error1`: it sets `options_processors 4` itself (so the environment does not apply)
  and stops with an error inside a pool worker, and the `Last routines` trace depends on which worker exits first.
  `compare` always skips that path (`KNOWN_RUN_DEPENDENT`).
- Frozen inputs: the suite directories hold untracked leftovers of earlier runs (for example `test-2014/disx.30`)
  that some inputs append to, and a copy from the NAS once missed such files (shown with mode `----------`).
  Each run therefore starts from a snapshot (`rsync`, any error fatal) whose sha256 is written to `MANIFEST`; the
  shards copy from the snapshot.
- `tn.log` is appended by every run in a directory; it is deleted before each input so it holds only that run.
- Inputs are sorted (`LC_ALL=C`) and dealt round-robin to `TN_BASELINE_JOBS` shards (default 4, at most 4: the
  memory rule of AGENTS.md). The inputs of one shard run in order in the same copy, as in the suite, so a later input
  may read an earlier output: compare only baselines taken with the same `TN_BASELINE_JOBS`. `MANIFEST` records the
  binary, its sha256, the shard count and the directories.
- Every run uses `ulimit -v ${TN_MEMLIMIT_KB:-4000000}`, `timeout ${TN_BASELINE_TIMEOUT:-300}`, `LC_ALL=C`, stdin
  from `/dev/null`, and `external-downloads/numlib-runtime` on `LD_LIBRARY_PATH`.
- `TN_BASELINE_IGNORE` (extended regex on paths relative to the outdir) lets `compare` skip outputs proven
  run-dependent by two runs of the same binary.
- `diff` runs with `LC_ALL=C` so its messages can be parsed in any locale.

## Hardcoded parameters

- Filtered stdout prefixes: `Tochnog GNU executable: `, `CPU time: `.
- Always skipped by `compare`: `test-2026/pool_nested_exit_error1/stdout`.
- Normalized records: `time_at_start`, `time_calculation`, `tochnog_version` (`.dbs`); `1UDATE`, `1UTIME` (`.frd`).
- Shard limit 4, default timeout 300 s, default memory limit 4000000 kB.

## Pending

- The scratch copy holds the snapshot plus every input directory once per shard (about 400 MB each for the
  defaults); a full run with the defaults takes about 9 minutes with all processors and 12 with one thread.
