# Verification

How Tochnog GNU is tested and audited, what each check proves, and what an external reader can reproduce without private material.

## Current status

Snapshot verified on 23 December 2026 on the procedural C++17 main line (`port/integration`), derived from the frozen C maintenance line (`c-line`, tag `c-freeze-2026-12-22`):

| Metric | Value | Source |
|---|---|---|
| Internal suite loop runs | **226 / 226** passing (`rc=0`) | `scripts/build_safe_tests.txt`, `scripts/build_safe.sh` |
| Internal suite checks | **1996 OK / 0 FALLO / 0 SKIP** (C++17 main line); **1993 OK / 0 FALLO** (`c-line`) | `scripts/build_safe.sh` |
| Versioned suite files | **1684** tracked files (**244** `.dat` in `test-2014/`; **1414** `.dat` + **26** companion files in `test-2026/`) | [validation-suite/README.md](../validation-suite/README.md) |
| C++ unit-test programs | **22 / 22** passing (`tests/unit/*.cc`) | `scripts/unit_tests.sh` |
| Static `db()` buffer audit | **0** short-buffer hits (**2478** `db()`, **161** `get_group_data()`, **1639** `array_*()`, **60** `geometry()`, **5** `msf_element_rule()` calls scanned) | `scripts/audit_db_buffers.py` |
| CI smoke models | **2 / 2** passing (default `-O2` build and `ASan`+`UBSan` build) | `.github/workflows/ci.yml`, `.github/ci/run_smoke.sh` |
| Byte-identical output baseline | **2181 / 2181** `.dat` inputs matched against the frozen C oracle (**378** `test-2014`, **1409** `test-2026`, **394** `sfnet/extracted`; **2** owner-accepted error-flush files) | `scripts/output_baseline.sh`, `odd/factory/accepted-diffs.txt` |
| Professional keyword coverage | **1145 / 1147** (**99.8 %**; **100 %** excluding **2** discarded names; **0** missing) | [KEYWORD-GAP-REPORT.md](KEYWORD-GAP-REPORT.md), [SEGUIMIENTO-CONVERGENCIA.md](SEGUIMIENTO-CONVERGENCIA.md) |
| Catalogued Professional divergences | **263** total: **64** class A, **0** class B, **72** class C, **127** class D | [DIVERGENCES-PROFESSIONAL.md](DIVERGENCES-PROFESSIONAL.md) |
| External + reconstructed corpora | **420 / 430** (**97.7 %**): **187 / 197** `sfnet` (**9** `RUNFAIL`, **1** `PARSE`) + **233 / 233** reconstructed `test-2014` | [convergence-report.pdf](report/convergence-report.pdf) |

## Overview of verification layers

| Layer | Entry point | What it proves | Runnable from a public clone? |
|---|---|---|---|
| 1. CI smoke | `.github/workflows/ci.yml`, `.github/ci/run_smoke.sh` | Clean `-O2` and `ASan`+`UBSan` compilation, all 22 unit tests, and core 2D elastic FEM pipeline | **Yes** (standard Ubuntu 22.04 packages only) |
| 2. Internal `.dat` suite | `scripts/build_safe.sh`, `scripts/build_safe_tests.txt` | 226 regression runs (`target_value`), 1996 output-file and expected-error checks, zero `f2c` runtime symbols | **Yes** (with system packages; optional `SuiteSparse` and `AMGCL` fetched by `scripts/`) |
| 3. C++ unit tests | `scripts/unit_tests.sh`, `tests/unit/*.cc` | Database invariants, `tn::RunContext` isolation, multi-run lifecycle, error unwinding, output capture, string/record tables | **Yes** |
| 4. Static buffer audit | `scripts/audit_db_buffers.py` | Caller scratch arrays passed to `db()`, `get_group_data()`, `array_*()`, `geometry()` and `msf_element_rule()` hold the full record capacity | **Yes** (Python 3 only, no build needed) |
| 5. Output baseline | `scripts/output_baseline.sh` | Refactorings produce byte-identical `rc`, filtered `stdout` and output files across corpora | **Partial** (works on the 1658 tracked `.dat` inputs; the full 2181-input oracle adds the local `sfnet` archive and frozen `c-line` snapshot) |
| 6. Factory gate | `scripts/factory/gate.sh`, `scripts/factory/docs_gate.sh` | Clean `git archive` build under a machine-wide lock, unit tests, suite, buffer audit, and 2181-input oracle comparison (or docs surface/style checks) | **No** (`full` mode requires the local `$HOME/dev/tochnog-factory/oracle` directory) |
| 7. Professional probes | `scripts/compare_professional.sh`, `scripts/audit_all_variables.sh` | Direct numerical agreement (section forces and all `.dbs` state variables) against Tochnog Professional `02-08-2026` | **No** (requires the proprietary Tochnog Professional binary and its test suite) |
| 8. Constitutive reference drivers | `validation-suite/reference-masin/`, `validation-suite/reference-sanisand/` | Single-element stress-path agreement with standalone Fortran Abaqus `UMAT` implementations of clay hypoplasticity and SANISAND | **No** (`reference-*` folders hold third-party `UMAT` sources and are gitignored) |

## Verification layers

### 1. Continuous integration (`CI`)

- **What it proves:** The codebase compiles cleanly from scratch on `ubuntu-22.04` with `gcc` and `g++ -std=gnu++17` under both `-O2 -Wall` (`build-test` job) and `-fsanitize=address,undefined -fno-omit-frame-pointer -g -O1` (`sanitize` job), passes all 22 C++ unit-test binaries, links zero `f2c` symbols, and solves the core finite-element pipeline (`parse` -> `mesh` -> `materi` elastic stiffness -> `bounda` -> linear solve -> `.dbs` dump) on two committed `quad4` models (`.github/ci/smoke/smoke_elastic.dat` with 1 element and `.github/ci/smoke/smoke_elastic_2x2.dat` with 4 elements and interior connectivity) with zero memory-safety or undefined-behaviour faults (`UBSAN_OPTIONS=halt_on_error=1`).
- **How to run it:** Automatically on GitHub Actions (`push`, `pull_request`, `workflow_dispatch`; `sanitize` runs on `master`, manual dispatch, or pull requests labelled `sanitize`). Locally, with the mandatory 4 GB virtual-memory cap from `AGENTS.md`:
  ```bash
  sudo apt-get install -y libsuperlu-dev liblapack-dev libblas-dev libsqlite3-dev libgfortran5 g++ make
  TN_SKIP_SUITE=1 ./scripts/build_safe.sh --clean
  ( ulimit -v 4000000 &&
    LD_LIBRARY_PATH=external-downloads/numlib-runtime${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH} \
    .github/ci/run_smoke.sh build/tochnog )
  ```
- **Expected output:** `build_safe.sh` reports `Compilacion y link OK`, runs the 22 unit tests, prints `simbolos f2c: 0 (debe ser 0)`, and exits `0`. `.github/ci/run_smoke.sh` verifies `rc=0`, presence of `<name>.dbs`, `end_data`, and solved `node_dof` records for each input, ending with `=== smoke: 2/2 PASS ===` (`rc=0`).
- **External reproducibility:** Fully reproducible from a clean git clone using standard Ubuntu 22.04 packages (`ubuntu-22.04` is pinned because its `libsuperlu-dev` provides SuperLU 6.0.1, matching local development; see [QUALITY-CI.md](QUALITY-CI.md)).

### 2. Internal regression suite (`scripts/build_safe.sh`)

- **What it proves:** End-to-end numerical and behavioural non-regression across solid mechanics, plasticity, hypoplasticity, interfaces, contact, heat transfer, groundwater flow, consolidation, mesh generation/manipulation, multi-threading, linear solvers (`Bi-CG`, LAPACK band LU, SuperLU, SuiteSparse CHOLMOD/UMFPACK, AMGCL), post-processing, and export formats (`.dbs`, GiD `.flavia.msh`/`.res`, VTK `.vtk`, CalculiX `.frd`, Gmsh, Tecplot, tabular/history outputs, and error-stop diagnostics).
- **How to run it:**
  ```bash
  # Optional: build local SuiteSparse 7.14.1 and fetch AMGCL 1.5.1 so 0 checks are skipped
  ./scripts/build_suitesparse.sh
  ./scripts/fetch_amgcl.sh

  # Full clean build + 22 unit tests + 226 loop runs + 1996 checks
  ./scripts/build_safe.sh --clean

  # Re-run the .dat suite only against an existing build/tochnog binary
  TN_CHECK_ONLY=1 ./scripts/build_safe.sh
  ```
  Quality variants (`make audit` for `-Wall -Wextra -Wpedantic`, `make ubsan`, and direct `ASan`+`UBSan` invocations with `ASAN_OPTIONS=hard_rss_limit_mb=4000:detect_leaks=0:allocator_may_return_null=1`) run the same driver; see [QUALITY-CI.md](QUALITY-CI.md).
- **Expected output:** Every loop input listed in `scripts/build_safe_tests.txt` prints `<test>: OK (exit 0)` (`==> Resumen: 226/226 runs OK`), every file and standalone check prints `<check>: OK`, and the script concludes with:
  ```
  ==> Linear solvers compiled in: bicg lapack superlu suitesparse amgcl
  ==> Checks: 1996 OK / 0 FALLO / 0 SKIP; runs: 226/226 OK
  ```
  and exit status `0`. If `SuiteSparse` or `AMGCL` is omitted (`TN_SOLVERS=minimal` or `superlu`), solver-specific checks are reported under `SKIP` rather than `FALLO`. See [validation-suite/README.md](../validation-suite/README.md) for test registration and pass markers.
- **External reproducibility:** Fully reproducible from a public git clone. All 1684 suite files under `validation-suite/test-2014/` and `validation-suite/test-2026/` are tracked in git, and `scripts/build_suitesparse.sh` plus `scripts/fetch_amgcl.sh` download and build the optional open-source solvers without root privileges.

### 3. C++ unit tests (`scripts/unit_tests.sh`)

- **What it proves:** Internal C++17 invariants that file-level `.dat` runs cannot isolate directly: typed `db_get` / `db_put` / `db_get_vec` bounds and type enforcement (`db_api_test`), static record metadata consistency across all record enums (`record_table_test`), `tn::RunContext` and per-module state isolation (`run_context_test`, `init_state_test`, `input_state_test`, `solver_state_test`, `print_state_test`, `serial_state_test`, `worker_state_test`), embedded multi-run lifecycle and a 181-case consecutive second-run matrix in one process (`p3_lifecycle_test`, `p3_second_run_test`), unified error handling and worker-thread failure unwinding without terminating a host process (`error_path_test`, `p3_worker_failure_test`), solver fallback (`p3_solver_fallback_test`), capturable output streams (`output_sink_test`, `pri_test`), deterministic math/RNG and define expansion (`p3_math_rng_test`, `p3_input_define_test`, `p3_narrow_params_test`), `std::string` assembly and `post_calcul` naming (`p5_strings_test`, `post_calcul_names_test`), and scoped `enum class` conversions (`small_enums_test`).
- **How to run it:** Executed automatically by `./scripts/build_safe.sh --clean` right after linking (unless `TN_SKIP_UNIT=1`). After a build that leaves `*.o` in the repository root, it can also be run standalone:
  ```bash
  UT_FLAGS="-Wall -D_REENTRANT -Ithird_party/superlu -I/usr/include/superlu" \
  UT_LIBS="-Wl,--start-group -lsuperlu -l:liblapack.so.3 -l:libblas.so.3 -Wl,--end-group -l:libsqlite3.so.0 -lm -lpthread" \
    bash scripts/unit_tests.sh
  ```
- **Expected output:** Each of the 22 `tests/unit/*.cc` sources compiles against the built object files (excluding `tn.o`), runs under a 4 GB virtual-memory limit (`TN_MEMLIMIT_KB=4000000` by default) and a 120 s timeout, prints its `<name>_test: <N> passed, <M> failed` summary line, and `scripts/unit_tests.sh` exits `0`.
- **External reproducibility:** Fully reproducible from a public clone after any compile pass.

### 4. Static database-buffer audit (`scripts/audit_db_buffers.py`)

- **What it proves:** Every fixed-size local, file-scope, or run-state scratch array passed to a reading `db()` / `db_get*()` call, `get_group_data()`, `array_*()`, `geometry()`, or `msf_element_rule()` is at least as large as the record's maximum `data_length` in `database.cc` and `db_records.cc` (evaluated at compile-time upper bounds such as `ndim = MDIM`, `nuknwn = MUKNWN`, `npointmax = MPOINT`). Eliminating 1-element `idum[1]` / `ddum[1]` buffer overflows was the prerequisite for moving the canonical build from `-O1` to `-O2`.
- **How to run it:**
  ```bash
  python3 scripts/audit_db_buffers.py
  ```
  Pass `--all` to inspect dynamic-record `REVIEW` sites and unresolved pointer arguments, or `--tsv <file>` to export every scanned call.
- **Expected output:** Zero lines on `stdout`, a summary line on `stderr` (`# scanned: array_* 1639, db 2478, geometry 60, get_group_data 161, msf_element_rule 5 | verdicts: REVIEW 20, ok 3507, skip 662, unresolved 274`), and exit status `0` (exits `1` on any `HIT`).
- **External reproducibility:** Fully reproducible from a public clone with Python 3 alone; requires no compiled binary or external libraries.

### 5. Byte-identical output baseline (`scripts/output_baseline.sh`)

- **What it proves:** Refactorings and C++ port changes preserve exact CLI behaviour: exit code (`rc`), normalized console output (`stdout` + `stderr` with executable path and CPU-time lines stripped), and every created or modified output file (with run-dependent timestamps in `.dbs`, `.frd`, and `.gz` headers normalized).
- **How to run it:**
  ```bash
  # Freeze a deterministic snapshot of input directories once
  scripts/output_baseline.sh snapshot /path/to/inputs_snap \
    validation-suite/test-2014 validation-suite/test-2026

  # Record baseline A and candidate B in single-thread mode for deterministic stdout order
  TN_BASELINE_INPUTS=/path/to/inputs_snap TN_BASELINE_PROCESSORS=1 TN_BASELINE_JOBS=4 \
    scripts/output_baseline.sh run /path/to/tochnog-base /path/to/out-base
  TN_BASELINE_INPUTS=/path/to/inputs_snap TN_BASELINE_PROCESSORS=1 TN_BASELINE_JOBS=4 \
    scripts/output_baseline.sh run build/tochnog /path/to/out-new

  # Compare (exits 0 only when all inputs match)
  scripts/output_baseline.sh compare /path/to/out-base /path/to/out-new
  ```
  One multi-threaded error test (`test-2026/pool_nested_exit_error1`, which sets `options_processors 4` explicitly and triggers a worker error) has a non-deterministic worker stack-trace order on `stdout` and is filtered automatically via `KNOWN_RUN_DEPENDENT` in `scripts/output_baseline.sh`.
- **Expected output:** `output_baseline: identical (<N> inputs)` and exit status `0`. On the development machine's frozen 2181-input oracle (`c-freeze-2026-12-22`), passing `TN_BASELINE_IGNORE` from `odd/factory/accepted-diffs.txt` yields `output_baseline: identical (2181 inputs)` (`rc=0`), accounting for the two deliberate class A `ROTATE3D-ERROR-FILES` error-flush outputs.
- **External reproducibility:** Any reader can run `snapshot`, `run`, and `compare` between two builds (for example `c-freeze-2026-12-22` versus `HEAD`) over the 1658 tracked `.dat` inputs in `validation-suite/`. Reproducing the exact **2181**-input denominator requires the local development tree's untracked files: **394** `.dat` entries under `external-downloads/sfnet/extracted` (the 197 SourceForge 2014 `test/*.dat` inputs plus 197 archive companion entries) and **134** untracked local reconstruction/comparison `.dat` files in `validation-suite/test-2014/` (**244 + 134 = 378**, alongside the **1409** `test-2026` `.dat` inputs that existed at the `c-freeze-2026-12-22` freeze).

### 6. Factory gate (`scripts/factory/gate.sh` and `scripts/factory/docs_gate.sh`)

- **What it proves:** Serialized, clean-room verification of the committed git `HEAD` (exported via `git archive`, never trusting dirty working-tree files or stale `*.o` objects) under a machine-wide lock (`$HOME/dev/tochnog-factory/build.lock`) so parallel agent worktrees never overcommit memory or mix build artefacts.
  - `scripts/factory/gate.sh <label> quick`: clean `-O2` compile (`TN_SKIP_SUITE=1 TN_SKIP_UNIT=1`) plus `scripts/audit_db_buffers.py`.
  - `scripts/factory/gate.sh <label> full`: clean `-O2` compile, all 22 unit-test binaries, all 226 loop runs and 1996 suite checks, `scripts/audit_db_buffers.py`, and the 2181-input byte-identical comparison against `$HOME/dev/tochnog-factory/oracle` (listing any owner-accepted regexes from `odd/factory/accepted-diffs.txt` explicitly in the report).
  - `scripts/factory/docs_gate.sh <label>`: for documentation-only branches, verifies that every changed path is within the unit's allowed edit surfaces, no code/header/makefile/test-input changed, `scripts/docs/check_pages.py` finds zero broken links, and every unit gate command passes.
- **How to run it:**
  ```bash
  scripts/factory/gate.sh my-check quick
  scripts/factory/gate.sh my-check full
  scripts/factory/docs_gate.sh my-docs-check
  ```
- **Expected output:** Writes a structured report to `$HOME/dev/tochnog-factory/reports/<label>.txt` ending with `GATE PASS` (`rc=0`) or `GATE FAIL` (`rc=1`).
- **External reproducibility:** `quick` mode and `docs_gate.sh` need only a local `$TN_FACTORY_DIR` scratch directory and `external-downloads/` in the main worktree; `full` mode requires the pre-computed frozen C oracle in `$HOME/dev/tochnog-factory/oracle`.

### 7. Tochnog Professional probes (`scripts/compare_professional.sh`, `scripts/audit_all_variables.sh`)

- **What it proves:** Direct black-box behavioural equivalence between Tochnog GNU and the proprietary Tochnog Professional reference binary (`02-08-2026`). During convergence, every new keyword, constitutive branch, and defect fix was measured against Professional runs or manual examples, and recorded in [SEGUIMIENTO-CONVERGENCIA.md](SEGUIMIENTO-CONVERGENCIA.md) and [DIVERGENCES-PROFESSIONAL.md](DIVERGENCES-PROFESSIONAL.md). Two committed harnesses automate multi-model comparisons:
  - `scripts/compare_professional.sh`: runs the section-force validation models (`gforce7`, `gforce7q4`, `gforce7_ref`, `gforce7q4_ref`, `gffq4`, `gforce10`, `gforce13`) on both binaries, extracts `node_dof_calcul` from both `.dbs` dumps, and prints GNU/Professional ratios against analytic beam and shell statics.
  - `scripts/audit_all_variables.sh` + `scripts/audit_all_variables.py`: translates GNU-dialect inputs to Professional syntax where needed, runs corpora on both binaries, and compares *every* state variable in the final `.dbs` dump (not only the single variable checked by `target_item`); findings were triaged into clusters `K01`..`K24`, plus the unclassified `K99`, in [AUDIT-ALL-VARIABLES-2026.md](AUDIT-ALL-VARIABLES-2026.md).
- **How to run it:**
  ```bash
  TOCHNOG_PROF_BIN=/path/to/tochnog_professional \
  PROF_TEST_DIR=/path/to/professional/test_inputs \
    scripts/compare_professional.sh

  TOCHNOG_PROF_BIN=/path/to/tochnog_professional \
  PROF_TEST_DIR=/path/to/professional/test \
    scripts/audit_all_variables.sh /path/to/audit_output
  ```
  When running any `tochnog` binary directly outside `build_safe.sh` (including Tochnog Professional), always wrap it in `ulimit -v 4000000`, `LC_ALL=C`, and `timeout`, with at most 4 local parallel jobs (`AGENTS.md`).
- **Expected output:** `compare_professional.sh` prints a Markdown comparison table per model and exits `0` when all models run in both binaries. `audit_all_variables.sh` writes per-run `.dbs` dumps, `summary.json`, `clusters.json`, and `report_tables.md`.
- **External reproducibility:** **Requires private material** — the proprietary Tochnog Professional `02-08-2026` binary and its `test/` distribution, which cannot be redistributed in this repository. Where a Professional behaviour was confirmed, its numerical target was distilled into a self-contained `.dat` regression test in `validation-suite/test-2026/` so public builds keep enforcing the result without needing the Professional binary.

### 8. Constitutive reference drivers (`validation-suite/reference-*`)

- **What it proves:** Independent verification of complex soil constitutive kernels against standalone Fortran Abaqus `UMAT` reference implementations on single-element stress and strain paths:
  - `validation-suite/reference-masin/`: `umat_hcea.for` and `masin_ref_driver.f90` (compiled with `gfortran -O2 -o masin_ref_driver masin_ref_driver.f90 umat_hcea.for`), generating reference tables `iso_path1.txt`, `iso_path2.txt`, and `aniso_path2.txt` for Mašín clay hypoplasticity (`group_materi_plasti_hypo_masin`).
  - `validation-suite/reference-sanisand/`: `umat.for` (Dafalias-Manzari 2004 SANISAND `UMAT`) and `sanisand_ref.f90`, generating `ref_triaxial.txt` for `group_materi_plasti_sanisand`.
- **How to run it:**
  ```bash
  ( cd validation-suite/reference-masin &&
    gfortran -O2 -o masin_ref_driver masin_ref_driver.f90 umat_hcea.for &&
    ./masin_ref_driver )
  ( cd validation-suite/reference-sanisand &&
    gfortran -O2 -o sanisand_ref sanisand_ref.f90 umat.for &&
    ./sanisand_ref )
  ```
- **Expected output:** Tabulated step-by-step `(e, p, q, sigma)` trajectories matching `iso_path1.txt`, `iso_path2.txt`, `aniso_path2.txt`, and `ref_triaxial.txt`, whose end states are pinned by `test-2026` hypoplasticity and SANISAND `.dat` inputs in `scripts/build_safe.sh`.
- **External reproducibility:** **Not in git** (`validation-suite/*` is ignored by `.gitignore` except `test-2014/` and `test-2026/`, because the third-party `UMAT` sources carry separate authorship/distribution terms). External readers obtain the upstream `UMAT` sources from SoilModels.com / the original authors, while the derived target values are versioned inside `validation-suite/test-2026/*.dat`.

## Reference Professional build

Two builds of Tochnog Professional appear across the project records:

- **`02-08-2026` (authoritative reference):** Static Linux `x86_64` binary shipped with the August 2026 `doc/user.pdf` and `doc/validation.pdf` manuals. Every keyword count (`1145 / 1147`), every all-variable audit cluster, and every row in [DIVERGENCES-PROFESSIONAL.md](DIVERGENCES-PROFESSIONAL.md) is measured against `02-08-2026` unless a row explicitly states otherwise.
- **`25-10-2023` (historical only):** An earlier Professional build (and archived `.dbs` dumps produced with it) used during initial interface and slide development before `02-08-2026` was adopted across the whole tree. Where early notes reported a discrepancy against `25-10-2023` dumps, re-measurement against `02-08-2026` superseded the earlier reading.

When GNU and Professional differ, adjudication follows three rules ([DIVERGENCES-PROFESSIONAL.md](DIVERGENCES-PROFESSIONAL.md)):
1. The Professional manual or a closed-form analytic solution decides first.
2. When the manual is silent, the `02-08-2026` Professional binary is the behavioural oracle.
3. Departing from `02-08-2026` requires an explicit project-owner decision, recorded in [DIVERGENCES-PROFESSIONAL.md](DIVERGENCES-PROFESSIONAL.md) (class A or class D), in the "Discarded features" table of [SEGUIMIENTO-CONVERGENCIA.md](SEGUIMIENTO-CONVERGENCIA.md), and on the feature's manual pages.

## Coverage and limitations

Verification is extensive, but an auditor should note what is **not** covered:

- **Parse-only and partial keywords:** Parser acceptance (`1145 / 1147`) is a lower bound on full behavioural parity. A small set of records is registered parse-only (`control_data_save`, `print_debug`) or partial (`control_solver_bicg_restart`, `control_solver_matrix_save`, `control_solver_pardiso_ordering`, `control_solver_pardiso_out_of_core`, `control_reset_element_dof`, `timestep_predict_velocity`, `group_materi_damping_method`) where the external consumer or proprietary solver knob does not apply. Each partial feature is marked in its manual page.
- **Proprietary and disabled linear solvers:** Intel oneMKL PARDISO (`TN_SOLVERS=mkl_pardiso`) is proprietary and never compiled in `auto`, `full`, or CI builds (`-matrix_pardiso` routes to SuperLU with a Bi-CG fallback in open-source builds). The legacy PETSc wrapper (`tnpetsc.h`, `so_petsc.c`) is compiled out (`PETSC_USE 0`, class C `SOLVER-PETSC`).
- **External GiD batch execution:** Tochnog GNU writes GiD `.flavia.msh`/`.flavia.res` outputs and `GidMeshBatch.bch` scripts, but never launches an external `gid` executable (`control_print_gid_batch` is discarded, class A `DSC-GID`).
- **Multi-thread floating-point sensitivity and `TSan`:** Multi-threaded execution (`processors_maximum -yes` by default) is verified against single-threaded runs on dedicated concurrency tests, and `std::thread` pool lifecycle is covered by unit tests, but no ThreadSanitizer (`TSan`) job runs in CI. On ill-conditioned plastic-collapse or non-converged models, floating-point non-associativity across thread counts can amplify differences; the 2181-input byte-identical oracle therefore pins `TN_BASELINE_PROCESSORS=1`.
- **Sanitizer scope and leak detection:** CI runs `ASan` + `UBSan` on the 22 unit tests and the 2-input smoke suite (`detect_leaks=0`), not on the full 226-run suite or 2181-input baseline (which are run under sanitizers only during targeted local audits because of runtime).
- **Platforms and toolchains:** Automated verification covers Linux `x86_64` (`ubuntu-22.04`, `gcc`/`g++` with `-std=gnu++17`, SuperLU 6.0.1, system LAPACK/BLAS). Windows, macOS, non-x86 architectures, non-GNU compilers, and newer SuperLU major releases (such as Ubuntu 24.04) are not gated in CI.
- **Memory envelope and untested combinations:** Every test run enforces a 4 GB virtual-memory cap (`ulimit -v 4000000`, or `hard_rss_limit_mb=4000` under `ASan`), so very large 3D direct-solver factorizations are tested only via graceful memory-budget fallback (`TN_PARDISO_SUPERLU_MB`) to iterative Bi-CG. Multi-physics interactions outside the 1684 versioned suite files and the external corpora remain covered only by component tests.

## Glossary

- **Class A / B / C / D:** The four divergence categories in [DIVERGENCES-PROFESSIONAL.md](DIVERGENCES-PROFESSIONAL.md):
  - **Class A:** Deliberate divergence decided by the project owner (64 rows).
  - **Class B:** Known behavioural difference not yet decided or scheduled (0 rows).
  - **Class C:** GNU extension or legacy GNU 2014 input-dialect difference (72 rows).
  - **Class D:** Professional-suspect case where Tochnog Professional `02-08-2026` contradicts its own manual or the closed-form analytic answer, and GNU follows the manual or analytic solution (127 rows).
- **`C<n>` IDs (`C1`..`C227`):** Convergence, bug-fix, and pre-port modernization items tracked in [BACKLOG-OPEN-ISSUES.md](BACKLOG-OPEN-ISSUES.md).
- **`B<n>` IDs (`B1`..`B16`):** Triage entries for failing or stale-target inputs in the external SourceForge 2014 (`sfnet`) corpus in [BACKLOG-OPEN-ISSUES.md](BACKLOG-OPEN-ISSUES.md).
- **`K<nn>` IDs (`K01`..`K24`, plus the unclassified `K99`):** Multi-test root-cause clusters from the full-state `.dbs` comparison in [AUDIT-ALL-VARIABLES-2026.md](AUDIT-ALL-VARIABLES-2026.md).
- **Runs versus checks:** In `scripts/build_safe.sh`, *runs* (`226/226 OK`) are the baseline `validation-suite/test-2014/*.dat` executions listed in `scripts/build_safe_tests.txt` (each required to exit `0` with all internal `target_value` tolerances met). *Checks* (`1996 OK / 0 FALLO / 0 SKIP`) are the assertions accumulated via `check_ok`, `check_fail`, and `check_skip` — inspecting output files produced by the 226 loop runs and executing standalone positive (`run_ok`) and negative (`expected_error_ok`, `msf_error_ok`) tests across `test-2014` and `test-2026`.
- **`PASS` / `RUNFAIL` / `PARSE`:** Corpus run classifications. `PASS`: `rc=0` with every `target_value` satisfied in `exit_tn()` (`miscel.cc`), or `rc=1` with the required marker text on an `EXPECTED_ERROR` input. `RUNFAIL`: input parses, but misses a target, aborts, diverges, or times out. `PARSE`: rejected during input parsing.
- **`RED` / `GREEN`:** Regression-test discipline: a new test must first fail (`RED`) on the unfixed baseline binary for the expected reason and then pass (`GREEN`) with the fix applied.

## History

- **2026-08-02 to 2026-09-16:** Initial GNU-to-Professional behavioural convergence cycle (`dev/masin-kernel-surface`, `e9c40c9`) reached 420/430 corpus tests (`187/197` `sfnet`, `233/233` reconstructed `test-2014`) with a 16-test reduced smoke mode in `scripts/build_safe.sh`. Point-in-time reports from that cycle are preserved in `ProjectDocs/archive/`.
- **2026-09-26 to 2026-12-22:** All-variable `.dbs` audit (`AUDIT-ALL-VARIABLES-2026.md`), full keyword convergence (`1145/1147` manual keywords, `F0`–`F6`, `C1`–`C222`), restoration of the unified 226-run `build_safe.sh` gate (`F0 T4`, `365ec1e`), static buffer audit and `-O2` canonical build (`F4 T13`, `C49`), C++17 pre-freeze modernization and unit-test harness (`C209`), and freeze of `c-line` (`c-freeze-2026-12-22`, `1ec62f2f`) with the 2181-input oracle.
- **2026-12-22 to 2026-12-23:** Procedural C++17 port (`P1`–`P7`, waves 1–8) verified at every wave by `scripts/factory/gate.sh` (`226/226` runs, `1996` checks, `22` unit-test binaries, `0` buffer hits, `2181`-input oracle match).
