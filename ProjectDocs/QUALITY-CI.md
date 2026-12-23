# Quality / CI — make audit/asan/ubsan targets + GitHub Actions

Status: implemented (PLAN.md item 2, DECISIONES.md "Build/Quality").

## Make targets (makefile, linux-gcc section)

Each target delegates to `scripts/build_safe.sh` (the SAME dependency
resolution and the SAME suite runner as the canonical build) and ONLY
adds compilation and link flags via `TN_EXTRA_FLAGS`:

| Target  | Added flags                                                        | Resulting binary      |
|-----------|-----------------------------------------------------------------------|-------------------------|
| `make audit` | `-Wall -Wextra -Wpedantic` (without sanitizers)                        | `build/tochnog-audit`   |
| `make asan`  | `-fsanitize=address,undefined -fno-omit-frame-pointer -g -O1` (ASan+UBSan together, PLAN.md decision) | `build/tochnog-asan` |
| `make ubsan` | `-fsanitize=undefined -fno-omit-frame-pointer -g -O1`              | `build/tochnog-ubsan`  |

All three recompile EVERYTHING from scratch (`--clean` deletes `*.o` before
compiling) and leave their newly compiled `*.o` files in the repository root:
after a `make audit/asan/ubsan`, to return to the default build run
`./scripts/build_safe.sh --clean` (only clean builds are reliable in this tree,
see AGENTS.md). `makefile` also provides `make minimal` (`build/tochnog-minimal`)
and `make full` (`build/tochnog-full`) via `scripts/build_variants.sh`, which
does remove `./*.o` afterwards. The default binary `build/tochnog` is never
overwritten: the quality targets write to `build/tochnog-<modo>`.

The frozen C line (`c-line`, tag `c-freeze-2026-12-22`) is legacy C-style C++
(`.cc`), and the C++ main line ports it to modern procedural C++17
(`g++ -std=gnu++17` for `.cc`, `gcc` for `.c`): `-Wextra -Wpedantic` still produce
MANY expected warnings. They are not fixed in the target: the objective is
for the build to COMPILE and for the warnings to remain visible. The canonical
build (`scripts/build_safe.sh`) already compiles with `-Wall`; `audit` adds
`-Wextra` and `-Wpedantic` on top of that base.

### Verification

```bash
# 1) Quality build + unit tests + internal suite (226 loop runs, scripts/build_safe_tests.txt):
make audit        # warning summary at the end; log in /tmp/tn_build_safe.log
# For ASan+UBSan, call scripts/build_safe.sh directly with the full AGENTS.md ASAN_OPTIONS
# (`make asan` at makefile:261-266 hardcodes ASAN_OPTIONS=detect_leaks=0, overwriting any
# caller ASAN_OPTIONS and omitting hard_rss_limit_mb=4000 and allocator_may_return_null=1):
TN_EXTRA_FLAGS="-fsanitize=address,undefined -fno-omit-frame-pointer -g -O1" \
TN_BIN=tochnog-asan \
TN_MEMLIMIT_KB=unlimited \
ASAN_OPTIONS=hard_rss_limit_mb=4000:detect_leaks=0:allocator_may_return_null=1 \
  ./scripts/build_safe.sh --clean
make ubsan
# Complete warnings:
grep -iE "warning:" /tmp/tn_build_safe.log

# 2) Committed smoke (also what CI runs; locally, cap virtual memory at 4 GB with
#    ulimit -v 4000000, or hard_rss_limit_mb=4000 for ASan, per AGENTS.md):
( ulimit -v 4000000 && \
  LD_LIBRARY_PATH=external-downloads/numlib-runtime${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH} \
  .github/ci/run_smoke.sh build/tochnog-audit )
ASAN_OPTIONS=hard_rss_limit_mb=4000:detect_leaks=0:allocator_may_return_null=1 \
UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1 \
LD_LIBRARY_PATH=external-downloads/numlib-runtime${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH} \
  .github/ci/run_smoke.sh build/tochnog-asan
( ulimit -v 4000000 && \
  LD_LIBRARY_PATH=external-downloads/numlib-runtime${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH} \
  .github/ci/run_smoke.sh build/tochnog-ubsan )

# 3) Non-regression (default build intact):
./scripts/build_safe.sh --clean                # unit tests + 226/226 runs; rc=0 when there is no FALLO
TN_CHECK_ONLY=1 ./scripts/build_safe.sh        # suite only without rebuild, with build/tochnog
```

All three targets run the C++ unit tests (`scripts/unit_tests.sh`, unless
`TN_SKIP_UNIT=1`) and the complete internal suite (`scripts/build_safe_tests.txt`,
226 loop runs in `validation-suite/test-2014` plus checks across `test-2014`
and `test-2026`; the reduced 16-test mode and its switch through `msf_beam2d.dat`
were removed in `365ec1e`) with their binary. Details:
`manual-developer/build_safe_suite.md`. `make asan` (`makefile:261-266`) sets
`TN_MEMLIMIT_KB=unlimited` and hardcodes `ASAN_OPTIONS=detect_leaks=0` in its
recipe, overwriting any `ASAN_OPTIONS` in the caller's environment and omitting
`hard_rss_limit_mb=4000` and `allocator_may_return_null=1`. Because the unit
tests and suite include `TN_PARDISO_SUPERLU_MB` memory-budget checks where a
failed `malloc` must return `NULL` instead of triggering an ASan abort
(`AGENTS.md`), use the direct `./scripts/build_safe.sh --clean` invocation
shown above rather than `make asan` whenever unit tests or the suite run.

## Historical finding (ASan): read OOB in the hypo path — FIXED (2026-09-06)

> Historical record from September 2026, measured under the former reduced 16-test mode of `scripts/build_safe.sh` (removed in `365ec1e` when the full 226-run / 1996-check suite was restored; for current verification status see [VERIFICATION.md](VERIFICATION.md)).

At that baseline, `make asan` compiled and ran the reduced 16-test suite, which did NOT pass completely:
**hypo1-4 aborted with `stack-buffer-overflow`** (the rest, 12/16, ran
cleanly under ASan+UBSan; no UBSan reports in the reduced suite). The honest gate
for the reduced mode made the build fail with "runs fallidos 12/16".

Root cause (pre-existing ABI bug in the fork, fixed in
`<FIX_COMMIT>`):

- `hypoplas.cc` declared `int find_local_sv[1], options_nonlocal[1]`
  (4 bytes) and passed them to `hypo_`; the other INTEGER arguments of the
  f2c port (nhis, ndata, use_pres, use_epi, hypo_type) were already
  `long int *` (the tree's f2c convention: `typedef long int integer`
  in tochnog.h; hypo.c is a pure-C f2c→C port).
- `hypo.c` (pure-C port) declares the parameters as
  `long int *find_local_sv, *options_nonlocal` (8 bytes on LP64) and reads
  `options_nonlocal[0]` as an 8-byte load (hypo.c:165) → it read 4 bytes
  beyond the object on the stack (deterministic READ OOB, exposed by
  ASan; sigma_ also reads both flags in hypo.c:620-621).

In the normal build the OOB read fell within the stack layout and
"worked by chance" (it could even read garbage in the flag,
changing the `if(options_nonlocal[0] && !find_local_sv[0])` branch); ASan
exposed it. Fix applied: declare both flags as `long int` in
hypoplas.cc (extern declaration and locals), consistent with the other
INTEGER arguments of the port and with hypo.c — hypo.c was NOT touched.

**Post-fix verification (2026-09-06, historical 16-test reduced suite)**: `make asan` → reduced suite **16/16** (hypo1-4 no longer
abort); direct run of hypo1 from the corpus and the suite under
`build/tochnog-asan` with NO AddressSanitizer report; the normal-build
reduced suite 16/16 and the .dbs of hypo1-4/7-9/12 byte-identical before and
after the fix (the garbage read by the OOB was zero padding in the
-O1 build: the bug did NOT contaminate results, but it was deterministic UB and killed
the sanitized builds; it also COULD be triggered with other flags/layouts).
Fix details and hypo re-measurement against the Professional:
[SEGUIMIENTO-CONVERGENCIA.md](SEGUIMIENTO-CONVERGENCIA.md) (2026-09-06 record); current full-suite counts (`226/226` runs, `1996/1996` checks, `22/22` C++ unit-test programs): [VERIFICATION.md](VERIFICATION.md).

## Build flags (F4 T13, 2026-10-11; C209 T1, 2026-12-20)

- Canonical build (`scripts/build_safe.sh`, both lines): `COMPILER_C=gcc`,
  `COMPILER_CPP="g++ -std=gnu++17"`, `-c -O2 -Wall -D_REENTRANT` + includes +
  `TN_EXTRA_FLAGS` (added at the end: an `-O1`/`-O0` in `TN_EXTRA_FLAGS` wins).
  On the C++ main line, `-I<repo>/third_party/superlu` is included for the
  moved vendored SuperLU headers (`makefile` `ALL_INCLUDE` and
  `scripts/build_safe.sh`); on the frozen C line (`c-line`, tag
  `c-freeze-2026-12-22`), those headers sit in the repository root. Until F4 T13
  the optimization level was `-O1` with no recorded reason (BACKLOG C49); `-O2`
  first required fixing the one-element buffer overflows that the `-O1` layout
  tolerated.
- Sanitizer targets (`make asan` / `make ubsan`, CI sanitize job):
  continue adding `-O1` (readable traces, the validated level).
- Change verification (2026-10-11 snapshot): corpus A/B `-O1` vs `-O2` on omen with all
  completed `.dbs` byte-identical; `build_safe.sh` 187 OK /
  0 FALLO at both levels (the check count at F4 T13; now 1996 OK / 0 FALLO across 226/226 runs); timings and details in BACKLOG C49 and in the
  SEGUIMIENTO-CONVERGENCIA.md record (F4 T13).
- Before touching flags or adding `db()` reads with local buffers:
  `scripts/audit_db_buffers.py` (exit 1 if any buffer is smaller than the
  record or the callee's contract). Contract:
  `manual-developer/db_buffer_contract.md`.

## Hook variables in scripts/build_safe.sh (additive)

With the defaults the script is byte-identical to the canonical build:

- `TN_SOLVERS` — optional linear solvers compiled in (`auto` default: every
  installed optional solver except proprietary `mkl_pardiso`; `minimal`: Bi-CG +
  LAPACK band LU only; or a comma list of `superlu`, `suitesparse`, `amgcl`,
  `mkl_pardiso`; see `manual-developer/solver_build_selection.md`).
- `TN_EXTRA_FLAGS` — extra flags added to EVERY gcc/g++ compilation and to the
  final link (sanitizers need their flags at link time).
- `TN_BIN` — binary name under `build/` (default `tochnog`); the
  internal suite runs against `build/$TN_BIN`.
- `TN_MEMLIMIT_KB` — virtual-memory cap per process in KiB (default
  `4000000`). Sanitized binaries need `unlimited` (see Gotchas).
- `TN_SKIP_UNIT=1` — skips the C++ unit tests (`tests/unit/*.cc` via
  `scripts/unit_tests.sh`) right after linking.
- `TN_SKIP_SUITE=1` — compiles, runs C++ unit tests (unless `TN_SKIP_UNIT=1`),
  runs the `f2c` symbol check and skips the internal `.dat` suite (used by CI
  and `scripts/factory/gate.sh <label> quick`).
- `TN_CHECK_ONLY=1` — skips compilation, unit tests and the `f2c` check, and
  runs the internal `.dat` suite on the existing `build/$TN_BIN` (fails if
  missing).

## Third-party dependencies and sanitizers (documented decision)

Third-party dependencies (local SuperLU `external-downloads/superlu-6.0.1/`,
numlib runtime `external-downloads/numlib-runtime/`, system LAPACK/BLAS/gfortran)
enter the build as PRE-COMPILED LIBRARIES: they are never
recompiled with the target flags, so there is no need to exclude them from
sanitization. Linking the sanitized binary with `-fsanitize=address,undefined`
intercepts their malloc/free calls (ASan) without instrumenting their internals.

If someone later compiles SuperLU (or another dependency) INSIDE the
tree with the target flags, then it does need to be excluded: compile the
dependency with `gcc -c ...` WITHOUT the sanitize flags and link its
clean `libsuperlu.a`. There is no third-party object to recompile today,
which is why no wired-up `SANITIZE_DEPS` switch exists; the natural escape
variable is to point `SUPERLU_A` to a library compiled without sanitizers.

## GitHub Actions (.github/workflows/ci.yml)

Triggers: push to `master`/`documentation-improvement`, pull_request and
workflow_dispatch.

- **Job `build-test`** (ubuntu-22.04): installs dependencies via apt
  (`libsuperlu-dev liblapack-dev libblas-dev libsqlite3-dev libgfortran5`),
  compiles and runs the C++ unit tests with
  `TN_SKIP_SUITE=1 ./scripts/build_safe.sh --clean`, and runs the
  committed smoke `.github/ci/run_smoke.sh build/tochnog` (inside CI's
  ephemeral container; local invocations must wrap `run_smoke.sh` in
  `ulimit -v 4000000` per `AGENTS.md`).
- **Job `sanitize`** (optional): compiles and runs unit tests with the `make asan`
  flags (`TN_SKIP_SUITE=1 TN_BIN=tochnog-asan TN_MEMLIMIT_KB=unlimited
  TN_EXTRA_FLAGS="-fsanitize=address,undefined -fno-omit-frame-pointer -g -O1"`)
  and runs the smoke under ASan/UBSan with `ASAN_OPTIONS=detect_leaks=0` and
  `UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1` (any reported UB fails the
  job). It is activated on push to `master`, manual dispatch or a PR labeled
  `sanitize` (the sanitized build is expensive; it does not run on every branch
  push). Note: `.github/workflows/ci.yml` currently omits `ASAN_OPTIONS` on its
  build+unit-test step; locally — and whenever unit tests exercising
  `TN_PARDISO_SUPERLU_MB` run under ASan — pass
  `ASAN_OPTIONS=hard_rss_limit_mb=4000:detect_leaks=0:allocator_may_return_null=1`
  (`AGENTS.md`).
- The jobs do NOT run the full internal `.dat` suite or the external corpora:
  too slow for CI, and optional solvers under `external-downloads/` are not
  checked out (see below).

### Why CI runs unit tests + "smoke" instead of the full `.dat` suite

`external-downloads/` is NOT versioned, while in `validation-suite/` only the
`.dat` inputs from `test-2014` and `test-2026` are versioned (since `2b6938c` and
`b147ee4`; outputs remain ignored), so a clean CI checkout has neither the sfnet
corpus nor the local SuiteSparse/AMGCL builds under `external-downloads/`. The
full `.dat` suite (226 loop runs plus 1996 checks) is run locally with
`./scripts/build_safe.sh --clean`; CI runs the 22 C++ unit-test programs plus the committed
`.github/ci/smoke/` subset (2 elastic quad4 inputs: 1 and 4 elements)
that exercises the core pipeline: parse → mesh → elastic materi → bounda →
solve → database dump. The `.github/ci/run_smoke.sh` runner
checks rc=0, that the `.dbs` was written and that it contains solved nodal
dofs + `end_data`.

`ubuntu-22.04` is pinned deliberately: its `libsuperlu-dev` is SuperLU
6.0.1, the same version as the local development one
(`external-downloads/superlu-6.0.1`); Ubuntu 24.04's SuperLU is another
major and has not been verified against this code.

## Factory gate (C++ main line, `scripts/factory/gate.sh`)

On the C++ main line (absent on the frozen `c-line`), `scripts/factory/gate.sh
<label> [quick|full]` runs clean, serialized verification of the committed
`HEAD` (`git archive`) under `$HOME/dev/tochnog-factory/build.lock`:

- `quick`: `TN_SKIP_SUITE=1 TN_SKIP_UNIT=1 scripts/build_safe.sh --clean` plus
  `python3 scripts/audit_db_buffers.py`.
- `full` (default): `scripts/build_safe.sh --clean` (compile + unit tests + full
  internal suite), `python3 scripts/audit_db_buffers.py`, and
  `scripts/output_baseline.sh` (`run` + `compare`, `TN_BASELINE_PROCESSORS=1`,
  `TN_BASELINE_JOBS=4`) against the frozen C oracle in
  `$HOME/dev/tochnog-factory/oracle` (recording any owner-accepted diffs from
  `odd/factory/accepted-diffs.txt`).
- Reports are written to `$HOME/dev/tochnog-factory/reports/<label>.txt`.

## Gotchas

1. **ASan aborts under `ulimit -v` and on failed `malloc`** (measured error:
   `AddressSanitizer failed to allocate ... ReserveShadowMemoryRange
   failed ... Perhaps you're using ulimit -v`): ASan reserves TB of shadow
   address space. The canonical build limits virtual memory to 4 GB per
   process; the `asan`/`ubsan` targets and the sanitize job use
   `TN_MEMLIMIT_KB=unlimited`. Cap RSS instead with
   `ASAN_OPTIONS=hard_rss_limit_mb=4000`, and include
   `allocator_may_return_null=1` so the SuperLU memory-budget tests
   (`TN_PARDISO_SUPERLU_MB`) receive `NULL` rather than an ASan abort
   (AGENTS.md). Because `make asan` in `makefile` overwrites `ASAN_OPTIONS`
   with `detect_leaks=0` only, invoke `scripts/build_safe.sh --clean` directly
   when passing those options.
2. **`*.o` files are shared by every build in the same tree**: a
   quality build (`make audit`/`asan`/`ubsan`) removes old `*.o` before
   compiling and leaves its newly compiled `*.o` files in the root (unlike
   `scripts/build_variants.sh`, which deletes `./*.o` at the end).
   The next default build MUST be `--clean` to avoid mixing
   instrumented objects with normal-flag objects.
3. **The makefile's `tochnog` target does not produce a `tochnog` file in
   the root** (`-o build/$TN_BIN` is set by `scripts/build_safe.sh`): GNU make
   relinks on every invocation; this is not an error.
4. **LeakSanitizer off**: on the frozen C line, error exits skip `db_close()`;
   on the C++ main line, `tn::Database` and `tn::RunContext` release run state
   via RAII through `tn::run_main`. `detect_leaks=0` is kept in `make asan` and
   the CI `sanitize` job so they focus on memory-safety errors (OOB,
   use-after-free) and UB.
5. **UBSan**: by default it reports and continues (rc=0). The local suite can
   run with reports; the CI sanitize job escalates to failure only on the
   smoke (verified clean under `halt_on_error=1`).
6. **Times**: each quality build is a complete sequential
   compilation (~6-10 min). Plan CI jobs with timeout ≥ 30 min.
