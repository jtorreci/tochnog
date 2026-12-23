# Wave 7, team C: M16 documentation update

Branch `port/w7-team-c`, based on `port/integration`. Rules: `odd/factory/RULES.md`. Spec:
`odd/tasks/cpp-port-factory.md` T7i (S4, S7). Background: `ProjectDocs/MODERNIZATION-MILESTONES.md` M16. Wave 1 team D
translated most documents (`odd/factory/team-d.md`). The orchestrator has already renamed `MILESTONES_MIO.md` to
`MODERNIZATION-MILESTONES.md` (dddfd90f).

This unit changes documentation only: no source file, script or test. Commit after each document.

## Unit

M16: "Translate the remaining Spanish project documents to English, and rename this file. Check the README and the
build instructions for both lines against the current scripts. Refresh the convergence report (`ProjectDocs/report/`)
with the current DIVERGENCES counts."

1. Inventory. List in this Log every top-level `ProjectDocs/*.md` and the root `README`, each marked translated,
   still Spanish, or skipped (with the reason). Then translate what is still Spanish. Keep verbatim Spanish quotations
   of the owner or of a source unchanged and inside quotation marks. Keep the file names: `AGENTS.md` and the scripts
   refer to `SEGUIMIENTO-CONVERGENCIA.md`, `DECISIONES.md` and the other Spanish names.
2. README and build instructions. Check every command, path, script name, option and environment variable that
   `README` and the build pages (`ProjectDocs/manual-developer/*build*`, `QUALITY-CI.md`) give, for the C++ line and
   for the frozen C line, against the current `scripts/build_safe.sh`, the makefiles, `scripts/factory/gate.sh` and
   `AGENTS.md`. Fix every stale instruction, and list each change in the Log with the file and line that proves it.
3. Convergence report. Update `ProjectDocs/report/convergence-report.tex` to the current counts of
   `ProjectDocs/DIVERGENCES-PROFESSIONAL.md` (A 64, B 0, C 72, D 127, total 263 on 2026-12-23; recount the rows, do not
   trust these numbers) and to the C++ port state (`MODERNIZATION-MILESTONES.md`). Rebuild the PDF with
   `latexmk -pdf`, run in `ProjectDocs/report/` with a timeout. Commit the `.tex` and the `.pdf`; do not commit
   `.aux`, `.log`, `.out` or `.toc`.

## Shared pattern (wave 7)

Teams A and B change code and their own manual-developer pages (`narrow_parameters.md`, `string_building.md`,
`manual-developer/README.md`). Do not touch those pages or any code.

## Allowed edit surfaces

README
ProjectDocs/*.md (top level only; not DIVERGENCES-PROFESSIONAL.md, SEGUIMIENTO-CONVERGENCIA.md tables or
BACKLOG-OPEN-ISSUES.md rows, whose rows the orchestrator owns: translate their prose only)
ProjectDocs/manual-developer/*build*.md
ProjectDocs/report/convergence-report.tex
ProjectDocs/report/convergence-report.pdf
odd/factory/w7-team-c.md

## Acceptance criteria

- WC1: the Log holds the inventory, and no top-level document is left in Spanish without a reason.
- WC2: every build instruction in `README` and the build pages matches the current scripts, and each change is listed
  with its proof.
- WC3: the report shows the recounted DIVERGENCES counts and the port state, and the PDF builds.
- WC4: no file outside the allowed surfaces changes, and the full gate passes (unchanged code).

## Log

- coder 2026-12-23 13:48 commit 9a928085: completed M16 documentation inventory, residual Spanish translation, README and build-guide reconciliation for both code lines, and convergence report refresh + PDF rebuild (7 commits `ad02de8f`..`9a928085` plus this log commit).
  * **1. Top-level inventory (WC1 — 29 files: root `README` + 28 `ProjectDocs/*.md`, filenames kept per `AGENTS.md` and scripts):**
    - **Still Spanish -> translated in this round (2):**
      1. `ProjectDocs/SEGUIMIENTO-CONVERGENCIA.md` (`ad02de8f`): translated all remaining unquoted Spanish in non-table prose while leaving orchestrator-owned tables (`| ... |` rows) and verbatim Spanish quotations untouched (3292/3292 lines preserved): tracking-convention and legend markers (`ESTADO`/`PENDIENTE`/`DESCARTADO`/`Fecha/Commit`/`Verificación` -> `Status`/`PENDING`/`DISCARDED`/`Date/Commit`/`Verification` at lines 625–628, 760, 780), `'Diferencias con la versión Professional'` -> `'Differences with the Professional version'` (line 638, matching `AGENTS.md:36`), `vigas` -> `beams` (line 1214), `(punto/área/volumen)` -> `(point/area/volume)` (line 1670), `0.0054/paso (per step)` -> `0.0054/step` (line 2122), `prescrito/serie/cara` -> `prescribed/series/face` (line 2563), `kt·du_paso` -> `kt·du_step` (line 2744), `materia_displacement` / `hipo12/13` -> `materi_displacement` / `hypo12/13` (line 2841), the full `interface11` design bullet on line 2938 (previously skipped by Wave 1 Team D due to a stray unmatched backtick after `control_mesh_interface_triangle`), `generadores generators` -> `mesh generators` (line 2958), `validación_8` -> `validation_8` (line 3044), `~1e-8/pasada` -> `~1e-8/pass` (line 3048), `~1%/paso` -> `~1%/step` (line 3058), and `` `data_length = <máximo>` `` -> `` `data_length = <maximum>` `` (line 3094).
      2. `ProjectDocs/VALIDACION-PROFESIONAL.md` (`0ae64f99`): translated the two remaining Spanish path placeholders (`TOCHNOG_PROF_BIN=/ruta/al/tochnog_professional` -> `/path/to/tochnog_professional` at line 337; `/tmp/opencode/compare_runs/<modelo>/{gnu,prof}` -> `<model>` at line 343, matching `scripts/compare_professional.sh:12,120`); verbatim Spanish quotes preserved.
    - **Translated in Wave 1 Team D (`odd/factory/team-d.md`, merged `96758581`), verified English (10):**
      3. `ProjectDocs/AUDIT-2025-11-02.md` — translated (verified English).
      4. `ProjectDocs/Audit_mio.md` — translated (verified English; `"todavía alcanzables"` at line 11 is a verbatim Valgrind quotation).
      5. `ProjectDocs/CORPUS-BASELINE.md` — translated (verified English).
      6. `ProjectDocs/DECISIONES.md` — translated (verified English; Spanish filename kept).
      7. `ProjectDocs/DESIGN-INTERFACES.md` — translated (verified English prose; inline math pseudocode `` `du = u^lado2 - u^lado1` `` at line 248 kept intact).
      8. `ProjectDocs/DIAG-SOLVE-MIXTO.md` — translated (verified English).
      9. `ProjectDocs/PLAN-LIBRERIAS-FEATURES-2026-08-02.md` — translated (verified English; Spanish filename kept).
      10. `ProjectDocs/PLAN.md` — translated (verified English).
      11. `ProjectDocs/QUALITY-CI.md` — translated (verified English; literal template `build/tochnog-<modo>` at line 24 kept per `makefile:238`; updated in `0e271492` for WC2).
      12. `ProjectDocs/VALIDACION-2026-08-02.md` — translated (verified English; Spanish filename kept).
    - **Skipped because already in English (17):**
      13. `README` — skipped for translation (already English 2011 note; replaced in English in `cc0135f8` for WC2).
      14. `ProjectDocs/AUDIT-ALL-VARIABLES-2026.md` — skipped (already English).
      15. `ProjectDocs/BACKLOG-OPEN-ISSUES.md` — skipped (prose already English; verbatim Spanish owner quotations kept inside quotes; issue rows owned by the orchestrator per allowed surfaces).
      16. `ProjectDocs/CONVERGENCE-CYCLE-REPORT.md` — skipped (already English).
      17. `ProjectDocs/CORPUS-PARSE-INIT-EXAMP2.md` — skipped (already English).
      18. `ProjectDocs/CORPUS-RECONSTRUCTION.md` — skipped (already English).
      19. `ProjectDocs/CORPUS-SOLVER-TIMEOUT.md` — skipped (already English).
      20. `ProjectDocs/CORPUS-STALE-ALIGNMENT.md` — skipped (already English).
      21. `ProjectDocs/CORPUS-STALE-TARGETS.md` — skipped (already English; verbatim Spanish commit/manual quotations and literal `§Detalles` section reference to `manual-developer/control_print_element_method.md:40` kept).
      22. `ProjectDocs/DIAG-CONTACT-REFINEMENT.md` — skipped (already English).
      23. `ProjectDocs/DIAG-PHYSICS-MATERIAL-STATE.md` — skipped (already English).
      24. `ProjectDocs/DIVERGENCES-PROFESSIONAL.md` — skipped (prose already English; quoted `"Descarte de features"` table references kept; divergence rows owned by the orchestrator per allowed surfaces).
      25. `ProjectDocs/EMAIL-TO-DEVELOPERS.md` — skipped (already English).
      26. `ProjectDocs/IMPROVEMENT-ANALYSIS.md` — skipped (already English).
      27. `ProjectDocs/KEYWORD-GAP-REPORT.md` — skipped (already English; `PENDIENTE` at line 164 cites the literal historical checklist marker).
      28. `ProjectDocs/MODERNIZATION-MILESTONES.md` — skipped (already English; renamed from `MILESTONES_MIO.md` by the orchestrator in `dddfd90f`).
      29. `ProjectDocs/VALIDATION-PROFESSIONAL-2-8.md` — skipped (already English).
  * **2. README and build-instruction fixes with proofs (WC2; `ProjectDocs/manual-developer/string_building.md` untouched per wave-7 shared pattern):**
    - `README` (`cc0135f8`):
      - Replaced the obsolete 2011 `src/*.cc` patch note (`README:1-17`; sources live in the repository root per `makefile:8-48,358-404`, with vendored SuperLU headers in `third_party/superlu/` on the C++ line per `makefile:114` and `scripts/build_safe.sh:210`, vs root headers on the frozen `c-line` tag `c-freeze-2026-12-22`).
      - Documented both code lines (`MODERNIZATION-MILESTONES.md:83-92`), clean builds via `./scripts/build_safe.sh --clean` (`AGENTS.md:51-52`, `scripts/build_safe.sh:14,208-269`; bare `make` defaults to `darwin-intel` at `makefile:126`), `python3 scripts/audit_db_buffers.py` (`AGENTS.md:67`), `.github/ci/run_smoke.sh` (`.github/ci/run_smoke.sh:10`), all seven `scripts/build_safe.sh` variables (`TN_SOLVERS`, `TN_BIN`, `TN_EXTRA_FLAGS`, `TN_MEMLIMIT_KB`, `TN_SKIP_UNIT`, `TN_SKIP_SUITE`, `TN_CHECK_ONLY` at `scripts/build_safe.sh:34-55,71-72,221,252`), `makefile` targets `make minimal`, `make full`, `make audit`, `make asan`, `make ubsan` (`makefile:244-273`, `scripts/build_variants.sh:1-35`), ASan runtime flags `ASAN_OPTIONS=hard_rss_limit_mb=4000:detect_leaks=0:allocator_may_return_null=1` (`AGENTS.md:70-75`), optional solver scripts (`scripts/install_solvers.sh`, `scripts/install_superlu.sh`, `scripts/build_suitesparse.sh`, `scripts/fetch_amgcl.sh`, `scripts/fetch_openblas.sh`, `scripts/fetch_mkl.sh`), direct execution limits (`ulimit -v 4000000`, `timeout`, `LC_ALL=C`, `LD_LIBRARY_PATH=external-downloads/numlib-runtime`, `AGENTS.md:76-82`), `scripts/output_baseline.sh` (`scripts/output_baseline.sh:4-41`), `scripts/remote_run.sh` (`AGENTS.md:83-87`), and `scripts/factory/gate.sh` (`scripts/factory/gate.sh:4-18,71-112`, C++ line only).
    - `ProjectDocs/QUALITY-CI.md` (`0e271492`):
      - Fixed the false claim that `make audit`/`asan`/`ubsan` "leave the tree WITHOUT `*.o`" / "deletes the `.o` files": `scripts/build_safe.sh:230-232` deletes `*.o` *before* compiling (`--clean`) and leaves the newly built `*.o` files in the root (`makefile:240-243,254-273`), whereas `scripts/build_variants.sh:34` (`make minimal` / `make full` at `makefile:248-252`) deletes `./*.o` afterwards.
      - Removed the stale `make asan` comment `TODAY rc=1 expected: hypo1-4 abort due to the hypo.c OOB` (fixed 2026-09-06 per `QUALITY-CI.md:62`) and documented `ASAN_OPTIONS=hard_rss_limit_mb=4000:detect_leaks=0:allocator_may_return_null=1` required by `TN_PARDISO_SUPERLU_MB` memory-budget tests (`AGENTS.md:70-75`, `scripts/build_safe.sh:1900`, `tests/unit/p3_solver_fallback_test.cc:188`, `tests/unit/p3_second_run_test.cc:100`).
      - Added `COMPILER_C=gcc`, `COMPILER_CPP="g++ -std=gnu++17"` and the C++ line `-I<repo>/third_party/superlu` difference vs `c-line` (`scripts/build_safe.sh:208-211`, `makefile:114`).
      - Added missing hook variables `TN_SOLVERS` (`scripts/build_safe.sh:71-72`), `TN_SKIP_UNIT=1` (`scripts/build_safe.sh:35,252`), and `TN_CHECK_ONLY=1` (`scripts/build_safe.sh:48,55,221`), and clarified that `TN_SKIP_SUITE=1` still executes `scripts/unit_tests.sh` unless `TN_SKIP_UNIT=1` is also set (`scripts/build_safe.sh:252-273`, `.github/workflows/ci.yml:52,75-79`, `scripts/factory/gate.sh:72`).
      - Reconciled the CI smoke section with `.gitignore:13-29` (`.dat` inputs in `validation-suite/test-2014` and `test-2026` *are* versioned; `external-downloads/` and outputs are gitignored) and `.github/workflows/ci.yml:84` (`UBSAN_OPTIONS="halt_on_error=1:print_stacktrace=1"`), added the `scripts/factory/gate.sh` section (`scripts/factory/gate.sh:4-18,71-112`), and updated Gotcha 4 for C++ RAII teardown (`tn::Database`, `tn::RunContext`, `tn_run.cc` vs `c-line` nominal `db_close()`).
    - `ProjectDocs/manual-developer/build_safe_suite.md` (`76a86315`):
      - Added the post-link C++ unit-test step (`scripts/unit_tests.sh`, `TN_SKIP_UNIT=1`, `scripts/build_safe.sh:252-257`), the `f2c` symbol check (`scripts/build_safe.sh:259-265`), and the `validation-suite/test-2026` test directory alongside `validation-suite/test-2014` (`scripts/build_safe.sh:760,1490`).
      - Added `check_skip` / `N_CHECK_SKIP` (`scripts/build_safe.sh:791,795`) and updated the summary lines to match `==> Linear solvers compiled in: <TN_SOLVERS_BUILT>` and `==> Checks: <ok> OK / <fail> FALLO / <skip> SKIP; runs: <ok>/<total> OK` (`scripts/build_safe.sh:6725-6726`).
      - Added `TN_SOLVERS` and `TN_SKIP_UNIT=1` (`scripts/build_safe.sh:35,71-72,252`), noted `scripts/factory/gate.sh` on the C++ line (`scripts/factory/gate.sh:71-112`), and updated `Result` / `Pending` to reflect that all 9 regenerated inputs (`msf_errors_*`, `tslv_zip.dat` in `validation-suite/test-2014/`) pass (`1993 OK / 0 FALLO` on `c-freeze-2026-12-22`, `1996 OK / 0 FALLO` on C++ line) and `QUALITY-CI.md` no longer describes the 16-test reduced mode.
    - `ProjectDocs/manual-developer/solver_build_selection.md` (`cb6723be`):
      - Added `amgcl` and `AMGCL_INC`, `MKL_INC` / `MKL_LIB` to the `TN_SOLVERS` parser bullet (`scripts/build_safe.sh:72,139-168`), plus the `-I<repo>/third_party/superlu` C++ line header path vs `c-line` (`scripts/build_safe.sh:210`, `makefile:114`).
      - Added `-matrix_amgcl` to the `so.cc solve()` not-compiled error list (`so.cc:775-776`), documented `make minimal` / `make full` (`makefile:244-252`) and `scripts/build_variants.sh [minimal|full ...]` with `TN_SKIP_SUITE=1` (`scripts/build_variants.sh:9-10`), documented `scripts/build_suitesparse.sh` (SuiteSparse 7.14.1, `scripts/build_suitesparse.sh:24-29`) and `scripts/fetch_amgcl.sh` (AMGCL 1.5.1, `scripts/fetch_amgcl.sh:7-9`), added the OpenBLAS `LD_LIBRARY_PATH` activation (`scripts/fetch_openblas.sh:8-9`), and added the missing AMGCL skip bullet (`matrix_amgcl1 / matrix_amgcl_unsymmetric1 / dynamic_disp_primary_amgcl1`, `scripts/build_safe.sh:1847-1859`).
  * **3. Convergence report refresh and PDF build (WC3 — `9a928085`):**
    - Independently recounted every table row of `ProjectDocs/DIVERGENCES-PROFESSIONAL.md`: Class A = **64** (`STOKES-IDX`..`ROTATE3D-ERROR-FILES`, lines 34–97), Class B = **0** (lines 233–241), Class C = **72** (`INCREMENTAL-LAWS`..`SLIDE-GEOMETRY-RIGID-WALL`, lines 248–319), Class D = **127** (`C168-GMSH-VIEWS`..`C221-RIGID-TRANSLATION-YIELD`, lines 105–231), **Total = 263** (0 duplicate IDs).
    - Updated `ProjectDocs/report/convergence-report.tex` (title page, front matter, Executive Summary, Section 8.4 keyword parity 1145/1147 + DIVERGENCES 263-row table, Chapter 9 snapshot note, Chapter 11 C209 + M12–M20 / P1–P7 C++17 port tables, and Appendix B current build/gate notes).
    - Rebuilt `ProjectDocs/report/convergence-report.pdf` (40 pages) in `ProjectDocs/report/` via `timeout 120 latexmk -pdf` with `-emulate-aux-dir -auxdir=$HOME/dev/tochnog-factory/scratch/w7-team-c/latex-aux` so no `.aux`, `.log`, `.out` or `.toc` entered the worktree; verified 0 undefined LaTeX references and inspected rendered PDF pages 1–40.
  * **4. Surface, encoding, and tester notes (WC4):**
    - Changed paths (`git diff --name-only port/integration..HEAD`): `README`, `ProjectDocs/QUALITY-CI.md`, `ProjectDocs/SEGUIMIENTO-CONVERGENCIA.md`, `ProjectDocs/VALIDACION-PROFESIONAL.md`, `ProjectDocs/manual-developer/build_safe_suite.md`, `ProjectDocs/manual-developer/solver_build_selection.md`, `ProjectDocs/report/convergence-report.tex`, `ProjectDocs/report/convergence-report.pdf`, and `odd/factory/w7-team-c.md` (all within allowed surfaces; zero code/script/test files touched).
    - All modified `.md` and `.tex` files pass strict UTF-8 decoding (`iconv -f utf-8 -t utf-8`), `git diff --check`, and local Markdown link target verification.
    - No gate was run per protocol override (no gate report is named in this Log yet). Tester: check WC1 (inventory completeness, no unquoted Spanish prose left outside orchestrator-owned tables/rows, `SEGUIMIENTO-CONVERGENCIA.md` table rows untouched and 3292 lines preserved), WC2 (`README`, `QUALITY-CI.md`, `build_safe_suite.md`, `solver_build_selection.md` against `scripts/build_safe.sh`, `makefile`, `scripts/build_variants.sh`, `scripts/unit_tests.sh`, `scripts/factory/gate.sh`, `AGENTS.md`), WC3 (`DIVERGENCES-PROFESSIONAL.md` row recount 64/0/72/127 = 263 and M12–M20 / P1–P7 state in `convergence-report.tex`/`.pdf`), and WC4 (allowed surfaces only + latest gate report once posted by the orchestrator).
  STATUS: done
- orchestrator 2026-12-23 14:38: coder round 1 (Gemini via agy) finished and committed before the power cut (5c4aaf14).
  Only the run's accounting record was lost. The quick gate `w7-team-c-q1` runs on 5c4aaf14; its report will be
  `~/dev/tochnog-factory/reports/w7-team-c-q1.txt`. Tester round 1 (Kimi) runs now and reviews WC1-WC4. Check every
  build instruction the coder changed against the script line it cites. The full gate follows the tester's verdict.
- tester 2026-12-23 14:39 commit (this entry): round 1 independently reviewed `port/integration..636f4c5b`; no test was
  added because this documentation-only unit explicitly forbids source, script and test changes. The latest gate report
  named above, `$HOME/dev/tochnog-factory/reports/w7-team-c-q1.txt`, is complete and records `GATE PASS` on `5c4aaf14`
  (build `rc=0`, buffer audit `rc=0`). Verdicts:
  * **WC1 PASS.** A filesystem enumeration found exactly 29 required documents (root `README` plus 28 top-level
    `ProjectDocs/*.md`), and every one appears in the coder inventory. The `SEGUIMIENTO-CONVERGENCIA.md` comparison
    preserved all 3292 lines and all 709 pipe-table rows byte-identically; its remaining Spanish hits and those in the
    other top-level documents are quoted source/owner text or orchestrator-owned table content. All changed Markdown
    and TeX files pass strict UTF-8 decoding.
  * **WC2 FAIL — three stale or unsafe instructions remain.** (1) `README:130` says
    `./scripts/install_superlu.sh` builds SuperLU 6.0.1 in `external-downloads/superlu-6.0.1`, but
    `scripts/install_superlu.sh:2,12` builds **4.3** (default `external-downloads/superlu-4.3`); it also edits
    `tnsuplu.h` (`:47`) and invokes `make tochnog` directly (`:51`), so the new README recommendation also conflicts
    with the clean-`build_safe.sh` rule. (2) `ProjectDocs/QUALITY-CI.md:39-40,62-65` tells the caller to pass
    `ASAN_OPTIONS=hard_rss_limit_mb=4000:detect_leaks=0:allocator_may_return_null=1` through `make asan`, but the
    recipe overwrites that environment with `ASAN_OPTIONS=detect_leaks=0` at `makefile:261-266`; the caller's
    `allocator_may_return_null=1` therefore does not reach `scripts/build_safe.sh` and its
    `TN_PARDISO_SUPERLU_MB` unit tests, contrary to `AGENTS.md:70-75`. (3) `README:84` and
    `ProjectDocs/QUALITY-CI.md:47-50` invoke `.github/ci/run_smoke.sh` directly without a virtual-memory cap;
    `.github/ci/run_smoke.sh:31-34` runs the binary under `timeout` but never applies `ulimit -v`, while
    `AGENTS.md:79-82` requires `ulimit -v 4000000` for every run outside `build_safe.sh` (with the documented ASan
    hard-RSS alternative). These are static script/recipe checks; no build or test runner was executed.
  * **WC3 PASS.** An independent Markdown-row parser recounted A **64**, B **0**, C **72**, D **127**, total **263**,
    with 263 unique IDs and no duplicates. `convergence-report.tex:57-58,918-959,1256-1399` carries those counts and
    the current M12-M20 / P1-P7 state. I ran `timeout 120 latexmk -pdf` in `ProjectDocs/report/` with both aux and
    output redirected to `$HOME/dev/tochnog-factory/scratch/w7-team-c/tester-latex.klJ24Y/`: `rc=0`, 40 pages,
    zero undefined-reference hits, and a 363108-byte PDF. `pdfinfo` and `pdftotext` also verified the committed PDF
    and its current counts/port text. The read-only delegated WC3 reviewer was unavailable (assistant error), so this
    check was completed inline without retrying the subagent.
  * **WC4 PASS for the tester-stage evidence.** The cumulative diff changes only nine paths, all within the allowed
    surfaces; no code, script or test changed, `git diff --check` is clean, and the worktree had no uncommitted
    artifacts before this Log entry. The latest quick gate passed as cited above. **No full-gate report is named in
    this Log yet; the full gate remains pending and no full-suite, unit-test or byte-identity pass is claimed.**
  Overall verdict: **FAIL WC2**, return the three documentation findings above to the coder. WC1, WC3 and the
  tester-stage WC4 checks pass; the full gate remains the orchestrator's separate post-tester check.
  STATUS: fail: WC2
- orchestrator 2026-12-23 14:43: the quick gate `w7-team-c-q1` (5c4aaf14) passed. Tester round 1 (Kimi, a7a8cde9) is FAIL
  on WC2 only. Coder round 2 (Gemini) fixes the three findings in documentation only. The unit still changes no code,
  script or makefile:
  1. `README:130`: describe what `scripts/install_superlu.sh` really does (SuperLU 4.3 into
     `external-downloads/superlu-4.3`, the `tnsuplu.h` edit, the direct `make tochnog`). Say that the supported build
     is still `scripts/build_safe.sh --clean`, or drop the recommendation.
  2. `QUALITY-CI.md:39-40,62-65`: `make asan` overwrites `ASAN_OPTIONS` (`makefile:261-266`). Document the working
     command, which calls `scripts/build_safe.sh` directly with `TN_EXTRA_FLAGS`, `TN_MEMLIMIT_KB=unlimited` and the
     full `ASAN_OPTIONS` of AGENTS.md. State that `make asan` does not pass `allocator_may_return_null=1`. The
     makefile fix is a follow-up the orchestrator records in BACKLOG.
  3. `README:84` and `QUALITY-CI.md:47-50`: wrap the direct `.github/ci/run_smoke.sh` call in `ulimit -v 4000000` (for
     example `(ulimit -v 4000000; .github/ci/run_smoke.sh ...)`), as AGENTS.md requires.
  Cite the line that proves each change, as in round 1.
- coder 2026-12-23 14:47 commit 8aaabcb8: round 2 fixed all three WC2 documentation findings in two per-document commits (`9ee02339` on `README`, `8aaabcb8` on `ProjectDocs/QUALITY-CI.md` plus this log commit), with zero code, script, makefile or test edits; read latest quick-gate report `$HOME/dev/tochnog-factory/reports/w7-team-c-q1.txt` (`GATE PASS` on `5c4aaf14`, build `rc=0`, buffer audit `rc=0`) and ran no gate per protocol override.
  * **1. `scripts/install_superlu.sh` description (`README` commit `9ee02339`, lines 37–39 and 143–144):**
    - Updated `README:144` to describe what `scripts/install_superlu.sh` actually does: legacy standalone helper that downloads and compiles SuperLU **4.3** into `external-downloads/superlu-4.3/libsuperlu.a` (`scripts/install_superlu.sh:2,11-12,40`), edits `tnsuplu.h` in place (`sed -i` setting `SUPERLU_USE 1` at `scripts/install_superlu.sh:47`), and invokes `make tochnog` directly (`-O1`, writing `./tochnog` in the repository root at `scripts/install_superlu.sh:51-64`). Explicitly warns not to use it for normal builds and states that `./scripts/build_safe.sh --clean` remains the supported build path (auto-detecting system `libsuperlu-dev`, `external-downloads/superlu-6.0.1/lib/libsuperlu.a`, or `external-downloads/superlu-4.3/lib/libsuperlu_4.3.a` at `scripts/build_safe.sh:105-119`, reflected in `README:37-39`). Also noted `libopenblas0` / `libopenblas0-pthread` alongside `libsuperlu-dev` in `README:143` (`scripts/install_solvers.sh:19,22`) and added `e.g.` to the root `.c` file list at `README:27`.
  * **2. ASan+UBSan invocation vs `make asan` (`ProjectDocs/QUALITY-CI.md` commit `8aaabcb8`, lines 39–46, 74–81, 202–206, 257–259; `README` commit `9ee02339`, lines 126–139):**
    - Replaced `ASAN_OPTIONS=... make asan` in `ProjectDocs/QUALITY-CI.md:39-46` with the direct `./scripts/build_safe.sh --clean` command passing `TN_EXTRA_FLAGS="-fsanitize=address,undefined -fno-omit-frame-pointer -g -O1"`, `TN_BIN=tochnog-asan`, `TN_MEMLIMIT_KB=unlimited` and `ASAN_OPTIONS=hard_rss_limit_mb=4000:detect_leaks=0:allocator_may_return_null=1` (`AGENTS.md:70-75`, `scripts/build_safe.sh:51-53,210,213,216,252-257`).
    - Explicitly documented in `ProjectDocs/QUALITY-CI.md:39-41,74-81,257-259` and `README:126-139` that `make asan` (`makefile:261-266`) hardcodes `ASAN_OPTIONS=detect_leaks=0` inline in its recipe, overwriting any `ASAN_OPTIONS` from the caller's environment and omitting `hard_rss_limit_mb=4000` and `allocator_may_return_null=1` (needed by `TN_PARDISO_SUPERLU_MB` memory-budget tests so intentional `malloc` failures return `NULL` instead of aborting under ASan; `AGENTS.md:73-75`). Also clarified `.github/workflows/ci.yml:75-86` vs local `ASAN_OPTIONS` at `ProjectDocs/QUALITY-CI.md:202-206`.
  * **3. Virtual-memory cap and local runtime path on `.github/ci/run_smoke.sh` (`README` commit `9ee02339`, lines 84–88; `ProjectDocs/QUALITY-CI.md` commit `8aaabcb8`, lines 51–62 and 192–194):**
    - Wrapped direct local invocations of `.github/ci/run_smoke.sh` in `( ulimit -v 4000000 && LD_LIBRARY_PATH=external-downloads/numlib-runtime${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH} .github/ci/run_smoke.sh ... )` for `build/tochnog` (`README:84-88`), `build/tochnog-audit` (`ProjectDocs/QUALITY-CI.md:53-55`) and `build/tochnog-ubsan` (`ProjectDocs/QUALITY-CI.md:60-62`, standalone `-fsanitize=undefined` verified to run under a 4 GB `ulimit -v`), and passed `ASAN_OPTIONS=hard_rss_limit_mb=4000:detect_leaks=0:allocator_may_return_null=1`, `UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1` and `LD_LIBRARY_PATH=...` for `build/tochnog-asan` (`ProjectDocs/QUALITY-CI.md:56-59`), matching `.github/ci/run_smoke.sh:27-35` (which sets `LC_ALL=C` and `timeout 300` but neither `ulimit -v` nor `LD_LIBRARY_PATH`) and `AGENTS.md:70-82`. Noted CI container vs local `ulimit -v 4000000` at `ProjectDocs/QUALITY-CI.md:192-194`.
  * **4. Surface, encoding, and tester notes:**
    - Cumulative diff `git diff --name-only port/integration..HEAD` remains strictly within the 9 allowed paths (`README`, `ProjectDocs/QUALITY-CI.md`, `ProjectDocs/SEGUIMIENTO-CONVERGENCIA.md`, `ProjectDocs/VALIDACION-PROFESIONAL.md`, `ProjectDocs/manual-developer/build_safe_suite.md`, `ProjectDocs/manual-developer/solver_build_selection.md`, `ProjectDocs/report/convergence-report.tex`, `ProjectDocs/report/convergence-report.pdf`, `odd/factory/w7-team-c.md`). Both edited files pass `file`, `iconv -f utf-8 -t utf-8`, and `git diff --check`.
    - Tester: re-verify WC2 (`README:84-88,126-144` and `ProjectDocs/QUALITY-CI.md:39-62,74-81,192-206,257-259` against `scripts/install_superlu.sh:2,11-12,40,47,51-64`, `scripts/build_safe.sh:105-119`, `makefile:261-266`, `.github/ci/run_smoke.sh:27-35`, and `AGENTS.md:70-82`) and confirm WC1, WC3 and WC4 remain green.
  STATUS: done
- orchestrator 2026-12-23 14:49: coder round 2 (Gemini) committed both document fixes (9ee02339, 8aaabcb8) and wrote the
  entry above. It then hit `429 RESOURCE_EXHAUSTED` (quota, reset in about 2h45m) before committing that entry; the
  orchestrator commits it unchanged. Tester round 2 (Kimi) is limited to WC2. Confirm that WC1, WC3 and WC4 still hold
  on the two new commits.
- tester 2026-12-23 14:53 commit (this entry): round 2 independently reviewed `636f4c5b..HEAD` (documentation commits
  `9ee02339` and `8aaabcb8`) and confirmed WC1, WC3 and the tester-stage WC4 checks. This documentation-only unit forbids
  source, script and test changes, so no test was added and no build or test runner was executed. The latest gate report
  named in the Log remains `$HOME/dev/tochnog-factory/reports/w7-team-c-q1.txt`: complete `GATE PASS` on `5c4aaf14`,
  quick mode only, with build `rc=0` and buffer audit `rc=0`. Verdicts:
  * **WC2 PASS — all three round-1 findings are fixed.** (1) `README:144` now identifies `scripts/install_superlu.sh`
    as a legacy SuperLU **4.3** helper producing `external-downloads/superlu-4.3/libsuperlu.a`, editing `tnsuplu.h`
    and invoking `make tochnog` directly with `-O1`; it warns against normal use and names `build_safe.sh --clean` as
    the supported path. This matches `scripts/install_superlu.sh:2,11-12,40,47,51-64`. The separately listed
    auto-detected 6.0.1 and 4.3 library paths match `scripts/build_safe.sh:105-119`. (2) `README:126-138` and
    `ProjectDocs/QUALITY-CI.md:39-46,74-81,257-259` now state that `make asan` overwrites caller `ASAN_OPTIONS` with
    `detect_leaks=0` (`makefile:261-266`) and give a direct `scripts/build_safe.sh --clean` invocation with the required
    `TN_EXTRA_FLAGS`, `TN_BIN=tochnog-asan`, `TN_MEMLIMIT_KB=unlimited` and
    `ASAN_OPTIONS=hard_rss_limit_mb=4000:detect_leaks=0:allocator_may_return_null=1`, matching `AGENTS.md:70-75` and
    `scripts/build_safe.sh:34-55,208-216,252-257`. (3) The local normal/audit/UBSan smoke invocations at `README:84-88`
    and `ProjectDocs/QUALITY-CI.md:51-62` inherit `ulimit -v 4000000` from a subshell; the ASan smoke uses
    `hard_rss_limit_mb=4000`, `detect_leaks=0` and `allocator_may_return_null=1` instead. All smoke commands also set
    `LD_LIBRARY_PATH`; `.github/ci/run_smoke.sh:27-35` supplies `LC_ALL=C` and `timeout 300` but no memory limit or
    runtime path. The CI prose at `ProjectDocs/QUALITY-CI.md:192-206` accurately distinguishes the container commands
    and records the workflow's missing ASan unit-test options. These checks were static source/documentation checks.
  * **WC1 PASS (unchanged).** Round 2 changed only `README`, `ProjectDocs/QUALITY-CI.md` and this Log. The translation
    inputs and report artifacts are byte-identical to those reviewed in round 1; the required inventory still covers
    the root `README` plus the 28 top-level `ProjectDocs/*.md` files. Both round-2 documents pass strict UTF-8 decoding.
  * **WC3 PASS (unchanged artifacts, rechecked content).** `DIVERGENCES-PROFESSIONAL.md`, `convergence-report.tex`
    and `convergence-report.pdf` are unchanged since round 1. A fresh independent parser recount gives A **64**, B **0**,
    C **72**, D **127**, total **263**, with 263 unique IDs and no duplicates. I ran `pdfinfo` and `pdftotext` on the
    committed PDF: 40 pages, 363108 bytes, with the 64/0/72/127 = 263 counts and current M12-M20 / P1-P7 port text.
    The round-1 `latexmk -pdf` PASS therefore still applies to the identical inputs; LaTeX was not rerun in round 2.
  * **WC4 PASS for the tester-stage evidence; full gate pending.** The correct team diff base is merge-base
    `c75517ed` (the current `port/integration` has since advanced with team A). `git diff --name-only c75517ed..HEAD`
    contains exactly the same nine allowed paths as round 1, with no source, script or test file; `git diff --check`
    over that range is clean and the worktree was clean before this Log edit. The latest quick gate passed as cited.
    **No full-gate report is named in this Log; no full-suite, unit-test or byte-identity pass is claimed.** Final WC4
    closure still requires the orchestrator's full gate on the tester commit.
  Overall verdict: **PASS WC2**; WC1 and WC3 remain PASS and no new surface violation was introduced. Tester work is
  complete; the orchestrator's full gate remains the final WC4 check.
  STATUS: done
- orchestrator 2026-12-23 14:56: tester round 2 (Kimi, 45ff974a) PASS. WC1-WC3 pass, and WC4 waits for the full gate.
  The full gate `w7-team-c-f1` runs now on this commit plus this entry.
- orchestrator 2026-12-23 15:12: the full gate `w7-team-c-f1` (52a5c82a) passed. Suite 1996 OK; 226/226 runs; audit
  rc=0; output identical on 2181 inputs, with the two rotate3d paths reported as accepted. WC4 PASS. Team C is done and
  merges into `port/integration`. Rounds: coder 2 (Gemini; the round 2 log entry was committed by the orchestrator
  after a quota 429), tester 2 (Kimi). Follow-up for BACKLOG: `make asan` overwrites the caller's `ASAN_OPTIONS`
  (`makefile:261-266`).
