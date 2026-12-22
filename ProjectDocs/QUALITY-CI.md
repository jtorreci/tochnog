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

All three recompile EVERYTHING from scratch (clean build) and leave the tree WITHOUT
`*.o`: after a `make audit/asan/ubsan`, to return to the default build
run `./scripts/build_safe.sh --clean` (only clean builds are
reliable in this tree, see AGENTS.md). The default binary
`build/tochnog` is never overwritten: the quality targets write to
`build/tochnog-<modo>`.

The code is legacy (C-style C++, `.cc`): `-Wextra -Wpedantic` produce
MANY expected warnings. They are not fixed in the target: the objective is
for the build to COMPILE and for the warnings to remain visible. The canonical
makefile already compiles with `-Wall` (the `build_safe.sh` base); `audit` adds
`-Wextra` and `-Wpedantic` on top of that base.

### Verification

```bash
# 1) Quality build + internal suite (226 runs, scripts/build_safe_tests.txt):
make audit        # warning summary at the end; log in /tmp/tn_build_safe.log
make asan         # rc=0 when the suite passes; TODAY rc=1 expected: hypo1-4
                  # abort due to the hypo.c OOB (see "Known finding")
make ubsan
# Complete warnings:
grep -iE "warning:" /tmp/tn_build_safe.log

# 2) Committed smoke (also what CI runs):
.github/ci/run_smoke.sh build/tochnog-audit
.github/ci/run_smoke.sh build/tochnog-asan     # with ASAN_OPTIONS/UBSAN_OPTIONS
.github/ci/run_smoke.sh build/tochnog-ubsan

# 3) Non-regression (default build intact):
./scripts/build_safe.sh --clean                # runs 226/226; rc=0 when there is no FALLO
TN_CHECK_ONLY=1 ./scripts/build_safe.sh        # without rebuild, with build/tochnog
```

All three targets run the complete internal suite (single list in
`scripts/build_safe_tests.txt`, 226 runs since `365ec1e`; the reduced
16-test mode and its switch through `msf_beam2d.dat` were removed) with their
binary. Details: `manual-developer/build_safe_suite.md`. `make asan`
passes `TN_MEMLIMIT_KB=unlimited` and `ASAN_OPTIONS=detect_leaks=0` to the tests.

## Known finding (ASan): read OOB in the hypo path — FIXED (2026-09-06)

`make asan` compiled and ran the suite, but the suite did NOT pass completely:
**hypo1-4 aborted with `stack-buffer-overflow`** (the rest, 12/16, ran
cleanly under ASan+UBSan; no UBSan reports in the suite). The honest gate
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

**Post-fix verification**: `make asan` → suite **16/16** (hypo1-4 no longer
abort); direct run of hypo1 from the corpus and the suite under
`build/tochnog-asan` with NO AddressSanitizer report; the normal-build
suite 16/16 and the .dbs of hypo1-4/7-9/12 byte-identical before and
after the fix (the garbage read by the OOB was zero padding in the
-O1 build: the bug did NOT contaminate results, but it was deterministic UB and killed
the sanitized builds; it also COULD be triggered with other flags/layouts).
Fix details and hypo re-measurement against the Professional:
ProjectDocs/SEGUIMIENTO-CONVERGENCIA.md (2026-09-06 record).

## Build flags (F4 T13, 2026-10-11)

- Canonical build (`scripts/build_safe.sh`): `-c -O2 -Wall -D_REENTRANT`
  + includes + `TN_EXTRA_FLAGS` (added at the end: an `-O1`/`-O0` in
  `TN_EXTRA_FLAGS` wins). Until F4 T13 it was `-O1` with no recorded reason
  (BACKLOG C49); `-O2` first required fixing the one-element buffer
  overflows that the `-O1` layout tolerated.
- Sanitizer targets (`make asan` / `make ubsan`, CI sanitize job):
  continue adding `-O1` (readable traces, the validated level).
- Change verification: corpus A/B `-O1` vs `-O2` on omen with all
  completed `.dbs` byte-identical; build_safe 187 OK /
  0 FALLO at both levels; timings and details in BACKLOG C49 and in the
  SEGUIMIENTO-CONVERGENCIA.md record (F4 T13).
- Before touching flags or adding `db()` reads with local buffers:
  `scripts/audit_db_buffers.py` (exit 1 if any buffer is smaller than the
  record or the callee's contract). Contract:
  `manual-developer/db_buffer_contract.md`.

## Hook variables in scripts/build_safe.sh (additive)

With the defaults the script is byte-identical to the canonical build:

- `TN_EXTRA_FLAGS` — extra flags added to EVERY gcc/g++ compilation and to the
  final link (sanitizers need their flags at link time).
- `TN_BIN` — binary name under `build/` (default `tochnog`); the
  internal suite runs against `build/$TN_BIN`.
- `TN_MEMLIMIT_KB` — virtual-memory cap per process (default
  `4000000`). Sanitized binaries need `unlimited` (see
  Gotchas).
- `TN_SKIP_SUITE=1` — compiles + f2c check and skips the internal suite (used by
  CI: the suite is not versioned).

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
  compiles with `TN_SKIP_SUITE=1 ./scripts/build_safe.sh --clean` and runs the
  committed smoke `.github/ci/run_smoke.sh build/tochnog`.
- **Job `sanitize`** (optional): compiles with the `make asan` flags
  (same values) and runs the smoke under ASan/UBSan with
  `ASAN_OPTIONS=detect_leaks=0` and `UBSAN_OPTIONS=halt_on_error=1` (any
  reported UB fails the job). It is activated on push to `master`, manual
  dispatch or a PR labeled `sanitize` (the sanitized build is expensive; it does not run
  on every branch push).
- The jobs do NOT run the large corpus (~363 tests): too slow. CI
  runs only the smoke (our suite is not versioned — see below).

### Why CI runs a "smoke" and not our suite

`external-downloads/` is NOT versioned and of `validation-suite/` only the
`.dat` files from `test-2014` and `test-2026` are versioned (since `2b6938c` and
`b147ee4`; outputs remain ignored), so a clean CI checkout
has neither sfnet nor the local SuperLU. Our suite (226 runs) is run
locally with `./scripts/build_safe.sh`; CI runs the committed
`.github/ci/smoke/` subset (2 elastic quad4 inputs: 1 and 4 elements)
that exercises the core pipeline: parse → mesh → elastic materi → bounda →
solve → database dump. The `.github/ci/run_smoke.sh` runner
checks rc=0, that the `.dbs` was written and that it contains solved nodal
dofs + `end_data`.

`ubuntu-22.04` is pinned deliberately: its `libsuperlu-dev` is SuperLU
6.0.1, the same version as the local development one
(`external-downloads/superlu-6.0.1`); Ubuntu 24.04's SuperLU is another
major and has not been verified against this code.

## Gotchas

1. **ASan aborts under `ulimit -v`** (measured error:
   `AddressSanitizer failed to allocate ... ReserveShadowMemoryRange
   failed ... Perhaps you're using ulimit -v`): ASan reserves TB of shadow
   address space. The canonical build limits virtual memory to 4 GB per
   process; the `asan`/`ubsan` targets and the sanitize job use
   `TN_MEMLIMIT_KB=unlimited`.
2. **`*.o` files are shared by every build in the same tree**: a
   quality build recompiles everything with its flags and then deletes the `.o` files.
   The next default build MUST be `--clean` to avoid mixing
   instrumented objects with normal-flag objects.
3. **The makefile's `tochnog` target does not produce a `tochnog` file in
   the root** (`-o` is set by the invoker): GNU make relinks on every
   invocation; this is not an error.
4. **LeakSanitizer off**: `tochnog` is legacy with known leaks (the
   db_close fixes are work in progress, DECISIONES.md). The sanitize
   job catches memory errors (OOB, use-after-free) and UB; leak
   detection is a separate exercise.
5. **UBSan**: by default it reports and continues (rc=0). The local suite can
   run with reports; the CI sanitize job escalates to failure only on the
   smoke (verified clean under `halt_on_error=1`).
6. **Times**: each quality build is a complete sequential
   compilation (~6-10 min). Plan CI jobs with timeout ≥ 30 min.
