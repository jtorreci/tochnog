# Wave 9, team C: verification documents

Branch `port/w9-team-c`, based on `port/integration`. Rules: `odd/factory/RULES.md` with the overrides below.
Spec: `odd/tasks/docs-audit-gnu-style.md` S1 (step 1 of the plan in
`ProjectDocs/report/documentation-audit-2026-12-23.md`, verification part, and its 2.4).

## Documentation overrides (wave 9)

This wave changes documentation and documentation tools only. These overrides replace the code rules of
`odd/factory/RULES.md`; every other rule there applies (surfaces, git, scratch, log protocol, STATUS line).

- Never change a `.cc`, `.h`, makefile, test input or `scripts/build_safe.sh`. The docs gate fails on any of them.
- Follow `ProjectDocs/style/documentation-style.md` exactly for every new or rewritten page.
- Every claim about the code must be checked against the source in this worktree (grep, or the codegraph index).
  Name files and functions, never line numbers.
- A reference Tochnog binary built from `port/integration` (commit in `~/dev/tochnog-factory/bin/COMMIT`) is at
  `~/dev/tochnog-factory/bin/tochnog`. Run examples with `python3 scripts/docs/run_examples.py <page.md>`, which
  applies the memory limit and timeout. Never build Tochnog.
- Check pages with `python3 scripts/docs/check_pages.py --strict <page.md>` (add `--architecture` for pages with a
  free structure).
- Figures follow the style guide: `fig/<name>.svg` plus `fig/<name>.pdf`, with their source (`.py` with
  matplotlib, or TikZ `.tex` built with `pdflatex`/`lualatex`) committed next to them.
## Unit

1. `ProjectDocs/VERIFICATION.md`, new: how this code is verified, for a reader who wants to trust it. A current
   status block (one date, one set of numbers: suite runs and checks, unit-test programs, the 2181-input output
   baseline, DIVERGENCES counts). Then each verification layer: what it proves, how to run it, the expected
   output, and whether an outside reader can rerun it or needs private material (the Professional binary, the
   sfnet corpus, the oracle). Layers: CI, `scripts/build_safe.sh` suite, unit tests, `scripts/audit_db_buffers.py`,
   `scripts/output_baseline.sh`, the factory gate, Professional probes, the reference drivers in
   `validation-suite/reference-*`. A coverage statement (what is not covered), which Professional build is the
   reference (02-08-2026; 25-10-2023 is historical), and a glossary of the ids and terms (class A/B/C/D, C/B/K
   ids, runs versus checks, RED/GREEN). Read every number from the source documents and recount it.
2. `validation-suite/README.md`, new: what test-2014 and test-2026 contain, the reference folders, how a test
   is registered and run, and the pass markers (`EXPECTED_ERROR`, `EXPECTED_FILE`, `NOT_EXPECTED_FILE`,
   `NOT_EXPECTED`), read from `scripts/build_safe.sh`.
3. `SEGUIMIENTO-CONVERGENCIA.md`: add a short current status block at the top that points to VERIFICATION.md,
   and correct the stale per-family heading counts (for example `### control_mesh (37/91)`) by recounting the
   ticked items under each heading. Do not change table rows.
4. Fix the contradictions of 2.4: the `.github/workflows/ci.yml` header comment (the suite inputs are tracked;
   change the comment only), `QUALITY-CI.md` (the 16/16 passage), the "Descarte de features" cross-references in
   `DIVERGENCES-PROFESSIONAL.md` (the heading is "Discarded features"; change the prose only), and the unit-test
   count in `ProjectDocs/report/convergence-report.tex` (rebuild the PDF with `latexmk -pdf` in
   `ProjectDocs/report/`, with a timeout; commit the `.tex` and `.pdf` only).
5. Archive. `git mv` the superseded documents into `ProjectDocs/archive/`, each with a first line
   "Superseded by <document>; kept as a historical record." (after its title): VALIDACION-2026-08-02.md,
   CORPUS-BASELINE.md, CORPUS-PARSE-INIT-EXAMP2.md, CORPUS-STALE-ALIGNMENT.md, CORPUS-RECONSTRUCTION.md,
   CORPUS-STALE-TARGETS.md, VALIDATION-PROFESSIONAL-2-8.md, CONVERGENCE-CYCLE-REPORT.md. Check
   VALIDACION-PROFESIONAL.md and CORPUS-SOLVER-TIMEOUT.md, and archive them only if they are closed; say why in
   the Log. Update every link to a moved file in the files you may edit, including the three developer pages
   listed in the surfaces (link targets only). List in the Log any other file that still links a moved document.

## Shared pattern (wave 9)

Team A writes the user manual, team B the developer manual, team D the Texinfo generator; do not touch their
pages. The orchestrator owns BACKLOG rows and DIVERGENCES rows.

## Allowed edit surfaces

ProjectDocs/VERIFICATION.md
validation-suite/README.md
ProjectDocs/SEGUIMIENTO-CONVERGENCIA.md
ProjectDocs/DIVERGENCES-PROFESSIONAL.md
ProjectDocs/QUALITY-CI.md
.github/workflows/ci.yml
ProjectDocs/report/convergence-report.tex
ProjectDocs/report/convergence-report.pdf
ProjectDocs/archive/*
ProjectDocs/VALIDACION-2026-08-02.md
ProjectDocs/VALIDACION-PROFESIONAL.md
ProjectDocs/VALIDATION-PROFESSIONAL-2-8.md
ProjectDocs/CORPUS-*.md
ProjectDocs/CONVERGENCE-CYCLE-REPORT.md
ProjectDocs/EMAIL-TO-DEVELOPERS.md
ProjectDocs/IMPROVEMENT-ANALYSIS.md
ProjectDocs/BACKLOG-OPEN-ISSUES.md
ProjectDocs/manual-developer/slide_plasti_friction.md
ProjectDocs/manual-developer/inertia_apply.md
ProjectDocs/manual-developer/group_interface.md
odd/factory/w9-team-c.md

## Gate commands

    python3 scripts/docs/check_pages.py --strict --architecture ProjectDocs/VERIFICATION.md validation-suite/README.md
    python3 scripts/docs/check_pages.py ProjectDocs/*.md ProjectDocs/archive/*.md ProjectDocs/manual-developer/slide_plasti_friction.md ProjectDocs/manual-developer/inertia_apply.md ProjectDocs/manual-developer/group_interface.md
    git diff --exit-code $(git merge-base HEAD port/integration) HEAD -- .github/workflows/ci.yml | grep -E '^[+-][^+-]' | grep -vE '^[+-]\s*#' && exit 1 || true

## Acceptance criteria

- WC1: VERIFICATION.md exists, follows the style guide, and every number in it matches its source (the tester
  recounts them).
- WC2: validation-suite/README.md explains the suite and its markers as `scripts/build_safe.sh` implements them.
- WC3: SEGUIMIENTO has the status block, its family heading counts match the ticked items, and no row changed.
- WC4: the 2.4 contradictions are fixed; ci.yml changes in comments only; the report PDF builds.
- WC5: the superseded documents are in `ProjectDocs/archive/` with their note, and no link to them is broken.
- WC6: no file outside the allowed surfaces changes, and the docs gate passes.

## Log

- coder 2026-12-23 23:40 commits `c5cb2606`, `e4bc5333`, `7c8f71c8`, `eb14b198`:
  - **Unit 1 (`ProjectDocs/VERIFICATION.md`, `c5cb2606`):** Wrote the verification entry document following `ProjectDocs/style/documentation-style.md` (`--strict --architecture` clean: 0 errors, 0 warnings, no private paths or line numbers outside `## History`). Included the single-date (`23 December 2026`) status table with recounted numbers (`226/226` suite runs, `1996 OK / 0 FALLO / 0 SKIP` checks on C++17 and `1993` on `c-line`, `1684` tracked suite files = `244` in `test-2014` + `1440` in `test-2026` [`1414` `.dat` + `26` companion files], `22/22` C++ unit-test programs in `tests/unit/*.cc`, `0` hits in `scripts/audit_db_buffers.py` across `2478` `db()` / `161` `get_group_data()` / `1639` `array_*()` / `60` `geometry()` / `5` `msf_element_rule()` calls, `2/2` CI smoke models, `2181`-input output baseline = `378` `test-2014` + `1409` `test-2026` + `394` `sfnet/extracted` with `2` accepted diffs, `1145/1147` Professional keywords with `2` discarded and `0` missing, `263` `DIVERGENCES-PROFESSIONAL.md` rows = `A 64, B 0, C 72, D 127`, and `420/430` historical corpus baseline = `187/197` `sfnet` + `233/233` `test-2014`). Documented all 8 layers (what each proves, exact commands with 4 GB caps, expected outputs, and public-clone vs private-material requirements), the authoritative `02-08-2026` Professional build vs historical `25-10-2023`, coverage limitations, and the ID/term glossary.
  - **Unit 2 (`validation-suite/README.md`, `c5cb2606`):** Documented `test-2014/` (`244` tracked `.dat` inputs: `226` loop runs in `scripts/build_safe_tests.txt` + `18` standalone/expected-error inputs), `test-2026/` (`1440` tracked files: `1414` `.dat` + `26` `.smc`/`.grd`/`.bch`/`.dbs`/`.txt`), the untracked Fortran `UMAT` drivers in `reference-masin/` (`masin_ref_driver.f90` + `umat_hcea.for`) and `reference-sanisand/` (`sanisand_ref.f90` + `umat.for`), `target_item`/`target_value` checking in `miscel.cc` (`exit_tn()`), test registration (`run_ok`, `expected_error_ok`, `msf_error_ok`, `build_safe_tests.txt`), and the exact `expected_error_ok()` semantics in `scripts/build_safe.sh` (`EXPECTED_ERROR`, `EXPECTED_FILE`, `NOT_EXPECTED_FILE`, `NOT_EXPECTED`).
  - **Unit 3 (`ProjectDocs/SEGUIMIENTO-CONVERGENCIA.md`, `e4bc5333`):** Added `## Current status` at the top linking to `VERIFICATION.md` and recounted all `222` `### <family>` headings (`88` stale headings updated; `1132/1132` ticked `- [x]` items total). Verified `0` table rows changed.
  - **Unit 4 (audit 2.4 contradictions, `7c8f71c8`):** Updated `.github/workflows/ci.yml` header comments only (noting the 1684 suite inputs are tracked while `external-downloads/` is not); labelled the September 2026 `16/16` reduced-suite passage (and October `187 OK` snapshot) as historical in `ProjectDocs/QUALITY-CI.md` with links to `VERIFICATION.md`; replaced all 4 prose occurrences of `"Descarte de features"` with `"Discarded features"` in `ProjectDocs/DIVERGENCES-PROFESSIONAL.md` (0 table rows touched); updated all 4 unit-test counts from `21` to `22` (plus the archived `CONVERGENCE-CYCLE-REPORT.md` path) in `ProjectDocs/report/convergence-report.tex` and rebuilt `ProjectDocs/report/convergence-report.pdf` via `timeout 120 latexmk -pdf` (aux/log routed to `$HOME/dev/tochnog-factory/scratch/w9-team-c/latex`, verified with `pdfinfo` and `pdftotext`).
  - **Unit 5 (`ProjectDocs/archive/`, `eb14b198`):** Moved the 8 listed superseded documents plus `VALIDACION-PROFESIONAL.md` and `CORPUS-SOLVER-TIMEOUT.md` (10 total) into `ProjectDocs/archive/` via `git mv`, adding `"Superseded by <document>; kept as a historical record."` after each title:
    - Why `VALIDACION-PROFESIONAL.md` is archived: closed August 2026 Sprint 12 section-force baseline and harness diary (§13 `"HARNESS CLOSURE (2026-08-29)"`); its sole remaining square-face tie residual (`gforce10` without `thickness_switch`) was closed on 2026-10-11 (`F4 T6a`, `BACKLOG C3`) as deliberate class A row `C3` in `DIVERGENCES-PROFESSIONAL.md`, while its intermediate notes (gitignored `.dat`, missing `-quad6`, missing `-norx_sig` target labels, `199`–`209` suite counts) are obsolete and `scripts/compare_professional.sh` is now documented in `ProjectDocs/VERIFICATION.md`.
    - Why `CORPUS-SOLVER-TIMEOUT.md` is archived: closed September 2026 6-test `sfnet` subgroup triage (`186/11/0`, `16/16` reduced suite); `refine5` (`0d0ad0c`) and `incnav3` were closed in that unit, and all 4 remaining out-of-scope items are closed or formally decided in `BACKLOG-OPEN-ISSUES.md` and `DIVERGENCES-PROFESSIONAL.md` (`examp14` -> `B2`/`C221` class C `SLIDE-GEOMETRY-RIGID-WALL` + class D `C221-RIGID-TRANSLATION-YIELD`; `examp24` -> `B4` point-search prefilter resolved 2026-12-10; `ho_mech3` -> `B6` closed 2026-12-11, class C `NEW-MESH-GNU`; `petsc1` -> `B8` decided 2026-12-11, class C `SOLVER-PETSC`).
    - Updated every reference to moved files across allowed edit surfaces: `ProjectDocs/EMAIL-TO-DEVELOPERS.md`, `ProjectDocs/IMPROVEMENT-ANALYSIS.md`, `ProjectDocs/BACKLOG-OPEN-ISSUES.md` (21 prose lines, 0 table rows), `ProjectDocs/SEGUIMIENTO-CONVERGENCIA.md` (5 non-table prose lines, 0 table rows), `ProjectDocs/manual-developer/slide_plasti_friction.md`, `ProjectDocs/manual-developer/inertia_apply.md`, `ProjectDocs/manual-developer/group_interface.md`, `ProjectDocs/report/convergence-report.tex`, and internal paths in `ProjectDocs/archive/`.
    - Files outside allowed surfaces (or inside frozen table rows) that still mention a moved filename (plain text or code font; 0 broken Markdown links): `ProjectDocs/DIAG-SOLVE-MIXTO.md` (`:664`, `:831`), `ProjectDocs/manual-developer/materi_stress_scheme_fixed_point.md` (`:5`), `ProjectDocs/manual-developer/refine_locally_bar2.md` (`:63`), `ProjectDocs/shared/02-solver-finding.md` (`:105`), `ProjectDocs/shared/README.md` (`:64`), `ProjectDocs/report/documentation-audit-2026-12-23.md` (`:99-102`), `ProjectDocs/SEGUIMIENTO-CONVERGENCIA.md` (table rows `:350,353,362,430,433-435,523,3169,3197`, untouched per WC3), `calcul_force.cc` (`:1103`), `db_records.cc` (`:8778`), `validation-suite/test-2014/gforce7q4.dat` (`:13`), `validation-suite/test-2014/node_slide.dat` (`:14`), `odd/tasks/f4-investigations.md` (`:589,643`), `odd/factory/team-d.md`, and `odd/factory/w7-team-c.md`.
  - **Checks run by coder:** `python3 scripts/docs/check_pages.py --strict --architecture ProjectDocs/VERIFICATION.md validation-suite/README.md` (0 errors, 0 warnings); `python3 scripts/docs/check_pages.py ProjectDocs/*.md ProjectDocs/archive/*.md ProjectDocs/manual-developer/slide_plasti_friction.md ProjectDocs/manual-developer/inertia_apply.md ProjectDocs/manual-developer/group_interface.md` (32 pages checked, 0 errors); `ci.yml` comment-only diff check (0 non-comment lines); `python3 scripts/audit_db_buffers.py` (rc=0, 0 hits); `latexmk -pdf` + `pdftotext` verification. (`docs_gate.sh` not run per orchestrator rule.)
  - **Tester focus:** Recount every figure in `VERIFICATION.md` against `DIVERGENCES-PROFESSIONAL.md`, `SEGUIMIENTO-CONVERGENCIA.md`, `KEYWORD-GAP-REPORT.md`, `scripts/build_safe_tests.txt`, `tests/unit/*.cc`, and the latest full gate/oracle manifest; verify `validation-suite/README.md` marker regexes against `expected_error_ok()` in `scripts/build_safe.sh`; confirm 0 table-row diffs in `SEGUIMIENTO-CONVERGENCIA.md` and `DIVERGENCES-PROFESSIONAL.md`, comment-only diff in `.github/workflows/ci.yml`, and the docs gate report.
  STATUS: done
- orchestrator 2026-12-23 23:40: reviewed the coder commits (5, 25 files). Docs gate `w9-team-c-q1` on `0d224995`: PASS (report ~/dev/tochnog-factory/reports/w9-team-c-q1.txt; 22 changed pages and 32 top-level pages with no broken link; ci.yml changed in comments only). Tester: also reconcile the SEGUIMIENTO family total (the coder reports 1132/1132 ticked items) with the headline count of the same file.
  STATUS: done
- tester 2026-12-23 23:55 commit (this entry): round 1 independent review of `43de21e5..b0a2d8cf` (coder commits `c5cb2606`, `e4bc5333`, `7c8f71c8`, `eb14b198`, 25 files). Latest gate report named in the Log: `~/dev/tochnog-factory/reports/w9-team-c-q1.txt` (docs mode, `GATE PASS` on `0d224995`; 22 changed pages and 32 top-level pages, 0 errors; ci.yml comment-only check rc=0). I ran no gate; after my fixes I re-ran the three unit gate commands myself (all rc=0). Four defects found and fixed in `ProjectDocs/VERIFICATION.md` and `validation-suite/README.md`. Verdicts:
  * **WC1 PASS (after the fix).** `ProjectDocs/VERIFICATION.md` exists, passes `python3 scripts/docs/check_pages.py --strict --architecture` (2 pages, 0 errors, 0 warnings) and every number in it was recounted against its source: **226** loop runs = the non-comment entries of `scripts/build_safe_tests.txt` (234 lines - 8 comment/blank, no duplicate, every name has its `.dat`); **1684** tracked suite files = `git ls-files` 244 (`test-2014/*.dat`) + 1414 (`test-2026/*.dat`) + 26 companions (11 `.smc`, 5 `.grd`, 4 `.bch`, 4 `.dbs`, 2 `.txt`); **22/22** unit programs = `tests/unit/*.cc` (22) and `scripts/unit_tests.sh` (`tests=( tests/unit/*.cc )`); buffer audit **0** hits with the summary line reproduced verbatim (`# scanned: array_* 1639, db 2478, geometry 60, get_group_data 161, msf_element_rule 5 | verdicts: REVIEW 20, ok 3507, skip 662, unresolved 274`, rc=0); **2181** = the oracle `~/dev/tochnog-factory/oracle/inputs` (`COMMIT` `1ec62f2f` = `c-freeze-2026-12-22`) counted as 378 (`test-2014`, recursive) + 1409 (`test-2026`) + 394 (`extracted` = 197 `test/*.dat` + 197 `__MACOSX/test/._*.dat` companions), with the 2 owner-accepted diffs of `odd/factory/accepted-diffs.txt` listed in the full gate report `w8-inline-f1.txt`; **1145/1147** = `ProjectDocs/KEYWORD-GAP-REPORT.md`; **263** divergences = 64 A / 0 B / 72 C / 127 D recounted from the class sections of `DIVERGENCES-PROFESSIONAL.md`; **420/430** = 187/197 `sfnet` (9 RUNFAIL + 1 PARSE) + 233/233 from `ProjectDocs/report/convergence-report.tex`; **226/226 runs, 1996 OK / 0 FALLO / 0 SKIP, 22 unit programs, 0 audit hits, 2181 identical** from the full gate report `w8-inline-f1.txt`; **1993 OK / 0 FALLO** on `c-line` from `odd/tasks/cpp-port-factory.md` (T0) and `t8-cfreeze-repro.txt`. Code claims checked against the source: `exit_tn()` in `miscel.cc` (the `Error in calculation` path, `!(actual >= low && actual <= high)` so a `NaN` fails, `check_target -no` skips the fatal exit), `expected_error_ok()`/`run_ok()`/`msf_error_ok()` in `scripts/build_safe.sh`, the `build_safe_tests.txt` loop (a non-zero rc fails the build), `.gitignore` (`validation-suite/*` ignored except `test-2014/*.dat` and `test-2026/*.dat`, `*.smc`, `*.bch`), `scripts/factory/gate.sh` (quick = `TN_SKIP_SUITE=1 TN_SKIP_UNIT=1` + audit; full = unit + suite + audit + oracle with `TN_BASELINE_PROCESSORS=1`), `scripts/factory/docs_gate.sh`, `scripts/audit_db_buffers.py` (`--all`, `--tsv`), `scripts/output_baseline.sh` (`KNOWN_RUN_DEPENDENT` = `test-2026/pool_nested_exit_error1/stdout`, and that input sets `options_processors 4`), the 2 CI smoke inputs (1 and 4 `quad4` elements), and the parse-only claim (`control_data_save`, `print_debug` are registered in `db_records.cc` and read nowhere). Fixed: the layer-3 expected output said the unit tests print `<name>_test: ... PASS`; the real summary line of every `tests/unit/*.cc` is `<name>_test: <N> passed, <M> failed`. Also fixed: the `K` id ranges now read `K01`..`K24`, plus the unclassified `K99` (row 24 of the cluster table of `AUDIT-ALL-VARIABLES-2026.md`).
  * **WC2 PASS (after the fix).** `validation-suite/README.md` passes the strict checker and describes the suite as `scripts/build_safe.sh` implements it: the marker table was checked line by line against `expected_error_ok()` (first occurrence only, `head -1`; `rc` must be exactly `1`; fixed-string `grep -qF`; `EXPECTED_FILE`/`NOT_EXPECTED_FILE` deleted before the run and tested with `[ -f ]` / `[ ! -f ]`; `NOT_EXPECTED` checked before `EXPECTED_ERROR`), `run_ok` (`ulimit -v "$TN_MEMLIMIT_KB"`, default 60 s timeout, one `check_ok`/`check_fail`), the loop of `build_safe_tests.txt` (226 entries), the file census (244 = 226 loop + 18 non-loop, exactly `materi_direct_auto.dat`, the 8 `msf_errors_*`, `tslv_zip.dat`, `dbmeth20.dat` and the 7 standalone Professional models; `test-2026` = 1413 + 1 `second-run` `.dat` + 26 companions), and `target_item`/`target_value` in `exit_tn()`. Fixed: the note said "six older section-force validation tests" while `scripts/build_safe.sh` has **8** `msf_error_ok` invocations over the 8 `msf_errors_*` inputs outside the loop (`msf_errors_2dwarn` is the ninth and runs in the loop with rc=0); the helper ignores the `EXPECTED_ERROR` marker those `.dat` files carry and uses the script-side regex, which is now stated. The example header now quotes the real marker lines of `validation-suite/test-2026/extrude_error1.dat`, and a second example quotes the `NOT_EXPECTED` marker of `elasti_poisson_illegal1.dat`.
  * **WC3 PASS.** The `## Current status` block of `ProjectDocs/SEGUIMIENTO-CONVERGENCIA.md` points to `VERIFICATION.md`. Recount: the file holds exactly **222** `### <family> (a/b)` headings and, for every one of them, the ticked items under it equal `a` and the total items equal `b` (0 mismatches), with **1132** ticked items and **1132** items in total, so the headline `1132 / 1132` across `222` families reconciles with the per-family counts (the orchestrator's question). The diff changes 88 stale headings (`control_mesh (37/91)` -> `(94/94)`, `control_print (63/85)`, `control_materi (15/15)`, ...), 5 prose lines of link targets and the status block; **0** table rows added or removed in `SEGUIMIENTO-CONVERGENCIA.md` and **0** in `DIVERGENCES-PROFESSIONAL.md` (21 prose lines only in `BACKLOG-OPEN-ISSUES.md`).
  * **WC4 PASS, with one residual that this unit cannot fix.** `DIVERGENCES-PROFESSIONAL.md`: the 4 occurrences of `"Descarte de features"` are now `"Discarded features"`, the real heading of `SEGUIMIENTO-CONVERGENCIA.md`, and 0 table rows changed. `QUALITY-CI.md`: the September 2026 `16/16` reduced-suite passage and the October `187 OK` snapshot are labelled historical and link to `VERIFICATION.md`. `ProjectDocs/report/convergence-report.tex`: the unit-test count is `22` in the 4 places that said `21`, and the archive path of `CONVERGENCE-CYCLE-REPORT.md` is updated. The PDF was rebuilt by me in `~/dev/tochnog-factory/scratch/w9-team-c/latex-test` with `timeout 180 latexmk -pdf` (rc=0, 40 pages, 363139 bytes, the same size as the committed PDF) and its text carries `22 unit-test programs` and `ProjectDocs/archive/CONVERGENCE-CYCLE-REPORT.md`; only the `.tex` and the `.pdf` are committed, no LaTeX aux files. `.github/workflows/ci.yml`: the header comment now says the 1684 suite inputs are tracked and that `external-downloads/` is not, and the gate's own comment-only command returns no non-comment line (rc=0). Residual: the step display name `Canonical build (compile only; the internal suite needs validation-suite/ which is not checked out in CI)` still carries the 2.4 claim; it is a YAML value, not a comment, so the unit's "change the comment only" and the gate's comment-only rule forbid changing it. The same stale claim is in the header comment of `.github/ci/run_smoke.sh`, outside the allowed surfaces.
  * **WC5 PASS.** `ProjectDocs/archive/` holds the 8 documents of the unit plus `VALIDACION-PROFESIONAL.md` and `CORPUS-SOLVER-TIMEOUT.md` (10), each with the `Superseded by <document>; kept as a historical record.` note right after its title (the note is the first line of every archived file) and with relative links that resolve from the new folder. A repository-wide scan of the Markdown links found 30 links to a moved document and **0** broken; the whole repository has 20 broken links, all pre-existing and unrelated to the move (the `materi_strain_plasti.md` family of the user manual, `prism15.md`, the examples of the style guide, team D's example links). The coder's residual list of files that still mention a moved file name was verified independently and is complete: `ProjectDocs/DIAG-SOLVE-MIXTO.md`, `ProjectDocs/manual-developer/materi_stress_scheme_fixed_point.md`, `ProjectDocs/manual-developer/refine_locally_bar2.md`, `ProjectDocs/shared/02-solver-finding.md`, `ProjectDocs/shared/README.md`, `ProjectDocs/report/documentation-audit-2026-12-23.md`, the table rows of `ProjectDocs/SEGUIMIENTO-CONVERGENCIA.md`, `calcul_force.cc`, `db_records.cc`, `validation-suite/test-2014/gforce7q4.dat`, `validation-suite/test-2014/node_slide.dat`, `odd/tasks/f4-investigations.md`, `odd/factory/team-d.md` and `odd/factory/w7-team-c.md`; all of them are outside the allowed surfaces, and none is a Markdown link to a moved document.
  * **WC6 PASS.** All 25 changed paths are inside the allowed edit surfaces (checked against the `## Allowed edit surfaces` list with the same glob semantics as `scripts/factory/docs_gate.sh`): no `.cc`, `.h`, makefile, test input or `scripts/build_safe.sh` changed, and the docs gate report named in the Log is `GATE PASS`.
  * **No test added:** this unit is documentation-only and its surfaces forbid source, script and test changes, so the behaviour is pinned by the docs gate and the recount scripts above, not by a new test.
  STATUS: done
- orchestrator 2026-12-23 23:52: tester PASS (WC1-WC6). Final docs gate `w9-team-c-f1` on `120ff405`: PASS (report ~/dev/tochnog-factory/reports/w9-team-c-f1.txt). Merged into port/integration. The plain-text mentions of moved files outside this unit go to the orchestrator clean-up (D9).
  STATUS: done
