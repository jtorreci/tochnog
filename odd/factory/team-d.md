# Team D: M16 documentation translation + ElmerStudio feasibility study

Branch `port/team-d`, based on `port/integration`. Rules: `odd/factory/RULES.md`. Spec: `odd/tasks/cpp-port-factory.md`
T6 (S4); plan: `ProjectDocs/MILESTONES_MIO.md` Part 2, M16 and M20. No code changes; no gate run is needed. The
builder checks the documents instead (UTF-8 valid, links resolve, nothing lost).

## Unit

1. **Translation.** Translate to English the top-level documents in `ProjectDocs/` that are written in Spanish,
   in place (same file names: other files and AGENTS.md reference them). Keep every table row, number, commit
   hash, path, keyword and quotation exactly; verbatim owner quotes stay in Spanish inside quotation marks.
   Do not touch `MILESTONES_MIO.md`, the `manual-*` folders, `papers/`, `report/` or `shared/`. List in the log
   each file translated and each file skipped with the reason. Keep the files UTF-8 (`iconv -f utf-8 -t utf-8`).
2. **ElmerStudio study.** Study https://altelmer.github.io/ElmerStudio/ (and its source repository): its
   architecture, licence, what it reuses (meshing, post-processing, solver driving), and how a Tochnog front end
   could either plug into it or reuse its parts. Compare with at least two other open front ends (for example
   FreeCAD FEM workbench, Salome-Meca, PrePoMax) on licence, stack and effort. Owner notes: `odd/tasks/user-manual.md`
   L40, L42, L43 (the owner leans to an own front end that reuses parts). Output:
   `ProjectDocs/manual-developer/frontend_feasibility.md` (plus README index), with links for every claim.

## Allowed edit surfaces

ProjectDocs/*.md (top level only, except MILESTONES_MIO.md)
ProjectDocs/manual-developer/frontend_feasibility.md
ProjectDocs/manual-developer/README.md
odd/factory/team-d.md
AGENTS.md (references to SEGUIMIENTO headings only)
## Acceptance criteria

- D1: every top-level Spanish document is translated or listed as skipped with a reason; no row, number, path or
  hash lost (the tester checks with a diff of numbers and paths before and after).
- D2: all touched files are valid UTF-8.
- D3: the feasibility study compares at least three options with links and ends with a recommendation.

## Log
- orchestrator 2026-12-22 commit (this entry): the round 3 coder (Kimi) was cut by the PCC runtime timeout (900 s)
  before committing. Its work was valid UTF-8 and is committed as is: translations of AUDIT-2025-11-02.md,
  Audit_mio.md, CORPUS-BASELINE.md, DECISIONES.md, DESIGN-INTERFACES.md, PLAN-LIBRERIAS-FEATURES-2026-08-02.md,
  PLAN.md, QUALITY-CI.md, VALIDACION-2026-08-02.md, plus frontend_feasibility.md and its README entry. Not yet
  checked for completeness. Round 4: list which top-level documents remain (translated, skipped, pending), finish
  the pending ones and complete the feasibility study if needed. Commit after EACH document, because a run is cut
  after 15 minutes; write the coder log entry early and update it at the end.
  STATUS: handed to coder (round 4)
- coder 2026-12-22 12:52 commit (this entry): round 4 inventory. Already translated in a7afd5e6:
  AUDIT-2025-11-02.md, Audit_mio.md, CORPUS-BASELINE.md, DECISIONES.md, DESIGN-INTERFACES.md,
  PLAN-LIBRERIAS-FEATURES-2026-08-02.md, PLAN.md, QUALITY-CI.md and VALIDACION-2026-08-02.md. Already English,
  therefore skipped: AUDIT-ALL-VARIABLES-2026.md, BACKLOG-OPEN-ISSUES.md, CONVERGENCE-CYCLE-REPORT.md,
  CORPUS-PARSE-INIT-EXAMP2.md, CORPUS-RECONSTRUCTION.md, CORPUS-SOLVER-TIMEOUT.md, CORPUS-STALE-ALIGNMENT.md,
  CORPUS-STALE-TARGETS.md, DIAG-CONTACT-REFINEMENT.md, DIAG-PHYSICS-MATERIAL-STATE.md, DIAG-SOLVE-MIXTO.md,
  DIVERGENCES-PROFESSIONAL.md, EMAIL-TO-DEVELOPERS.md, IMPROVEMENT-ANALYSIS.md, KEYWORD-GAP-REPORT.md and
  VALIDATION-PROFESSIONAL-2-8.md; their verbatim Spanish owner/source quotations must remain unchanged.
  MILESTONES_MIO.md is explicitly excluded by the unit. Pending translation: SEGUIMIENTO-CONVERGENCIA.md and
  VALIDACION-PROFESIONAL.md. frontend_feasibility.md already compares five options and will be source-checked.
  No gate report is named in this Log; no gate was run because this is a documentation-only unit and the protocol
  override reserves gates for the orchestrator.
  STATUS: done (round 4 inventory; translations and source check continue in later entries)
- orchestrator 2026-12-22 commit (this entry): round 4 was cut again by the 900 s PCC limit after committing
  `4319de80` (VALIDACION-PROFESIONAL.md). Roles now run without a time cut (they report progress in the Log
  instead). Round 5: translate SEGUIMIENTO-CONVERGENCIA.md, source-check frontend_feasibility.md, then write the
  final coder entry listing every top-level document as translated / kept / excluded.
  STATUS: handed to coder (round 5)
- coder 2026-12-22 13:08 commit (this entry): round 5 inventory and source check started. The only pending
  translation is SEGUIMIENTO-CONVERGENCIA.md (3292 lines, about 856 KB), including Spanish throughout the
  historical tables; the original is preserved in the team scratch area for mechanical number/path/hash/quote
  comparisons. Current upstream sources confirm ElmerStudio's public but unfrozen Python API, fixed four-backend
  registry, GPL-2.0-or-later licence and Python/PySide6/VTK/Gmsh stack. Remaining: translate and validate that
  document in bounded chunks, finish checking the other front ends, run UTF-8/link/inventory checks and commit the
  final coder entry. No gate report is named in this Log; no gate was run under the protocol override.
  STATUS: done (round 5 progress; translation and source check continue in later entries)
- coder 2026-12-22 13:23 commit (this entry): source-checked frontend_feasibility.md against current upstream
  documentation and source files for ElmerStudio, FreeCAD FEM, PrePoMax and SALOME, plus the linked Tochnog
  developer pages. The five-option comparison, architecture/reuse boundaries and final own-front-end
  recommendation are supported. Corrected PrePoMax's licence label to GPL-3.0-or-later, matching its current
  LICENSE notice. All local links resolve and the file passes UTF-8 conversion and git diff --check. The
  read-only exploration subagent failed before producing a report, so the source check was completed inline.
  No gate report is named in this Log; no gate was run under the protocol override.
  STATUS: done (front-end feasibility study source check)
- coder 2026-12-22 13:25 commit (this entry): the all-document inventory found residual Spanish outside quotations
  in four files previously classified as English. Completed the translations in DESIGN-INTERFACES.md (one input
  comment), DIAG-SOLVE-MIXTO.md (five result-table rows), PLAN-LIBRERIAS-FEATURES-2026-08-02.md (four schema
  comments) and VALIDACION-PROFESIONAL.md (two labels). Spanish owner/source quotations were kept verbatim.
  All four files pass UTF-8 conversion, git diff --check and the mechanical number/path/hash/inline-code/quote
  comparison against HEAD. No gate report is named in this Log; no gate was run under the protocol override.
  STATUS: done (residual translations in four top-level documents)
- orchestrator 2026-12-22 commit (this entry): coder round 5 finished (exit 0) at `94556e7a`. Documentation-only
  unit: no code gate runs on the team branch; the integration full gate after the merge checks that outputs are
  unchanged. Tester round 1: review D1-D3 on `d5bf055a..HEAD` (translation fidelity: numbers, paths, hashes, code
  and verbatim Spanish quotations unchanged; UTF-8; links; the feasibility study sources and recommendation).
  STATUS: handed to tester
- tester 2026-12-22 13:28 commit (this entry): reviewed the handoff range and started mechanical token, table-row and UTF-8 checks. D1 already has a confirmed gap: SEGUIMIENTO-CONVERGENCIA.md remains partly Spanish and was not listed as skipped; investigating preservation differences and D3 links next. No gate report is named in the Log. Estimate: several minutes remain.
  STATUS: in progress (tester review)
- tester 2026-12-22 13:30 commit (this entry): reviewed d5bf055a..ff0604dd. D1 FAIL: SEGUIMIENTO-CONVERGENCIA.md:1-4,30 remains Spanish and is neither translated nor listed as skipped; QUALITY-CI.md:22 changes the literal path template `build/tochnog-<modo>` to `build/tochnog-<mode>`. Compared table-row counts, numbers, path-like tokens, hashes and inline code mechanically; row counts match, hash multiset has no missing matches, and numeric/token discrepancies require further semantic review (the regex also matches translated prose). D2 PASS: all 14 changed files decode as UTF-8. D3 PASS for its stated minimum: five linked options and a recommendation, six local links resolve; independently checked ElmerStudio backend registry and PrePoMax licence, not every external link or claim. `git diff --check` passes. No gate report is named in this Log; no gate was run per override. No test added: permitted surfaces exclude tests/unit/ and scripts/build_safe.sh; persistent regression tests need those paths. Remaining work: finish the pending translation and fidelity review, restore the literal path, and authorize an appropriate test surface.
  STATUS: fail: D1
- orchestrator 2026-12-22 commit (this entry): tester findings accepted. Round 6 for the coder: (1) translate
  `ProjectDocs/SEGUIMIENTO-CONVERGENCIA.md` (3292 lines, still mostly Spanish; it is in scope). Keep owner/source
  quotations, keyword names, record names, hashes, numbers and table structure verbatim; work in bounded chunks and
  commit after each chunk. Its section headings are named by `AGENTS.md` ("registro de verificación", "Descarte de
  features"): translate them ("verification log", "Discarded features") and update those references in `AGENTS.md`
  in the same commit (surface `AGENTS.md (references to SEGUIMIENTO headings only)` added for this). (2) Restore the
  literal path template `build/tochnog-<modo>` in `ProjectDocs/QUALITY-CI.md:22` (it is a literal, not prose). On
  the tester's request for a test surface: none is required for a documentation-only unit; its checks are the
  mechanical fidelity comparisons the tester already runs, and the integration full gate after the merge.
  STATUS: handed to coder (round 6)
- coder 2026-12-22 13:32 commit (this entry): round 6 inventory complete on a clean `port/team-d`. The round 5 scratch
  baseline is byte-identical to the current `SEGUIMIENTO-CONVERGENCIA.md`; nine existing translation chunks pass the
  structural validator, six need mechanical fidelity repairs, and eight still need translation. Remaining work is
  substantial: finish and review all chunks, commit translated ranges, restore `build/tochnog-<modo>`, update the two
  heading references in `AGENTS.md`, and run the final UTF-8/token/link checks. No gate report is named in this Log;
  no gate was run under the protocol override.
  STATUS: done (round 6 progress; translation continues in later entries)
- coder 2026-12-22 13:47 commit (this entry): translation chunks 1-21 are applied through source line 2971 in 16
  commits (`98f543e7`, `2c8bcbbc`, `6a8234ee`, `7d66e1d6`, `1eab3eff`, `e9a8778a`, `d140511d`, `48978222`,
  `b1d53fb0`, `e7df5ac0`, `516f6c0a`, `58213679`, `78642803`, `649f2be8`, `3c68ef73`, `4379deae`). Chunks 2, 4,
  5, 7 and 8 were already English and produced no diff. Every chunk and the full document after every write pass the
  strict line/blank/table/number/path/hash/inline-code/quote comparison against the frozen scratch baseline with zero
  errors. `0a1cbbd8` restored `build/tochnog-<modo>`; the two heading references in `AGENTS.md` were updated with
  their respective chunks. Remaining: finish chunk 22 without the external model's observed row omissions, apply
  chunk 23, and run final UTF-8/link/inventory/diff checks. No gate report is named in this Log; no gate was run.
  STATUS: done (round 6 progress; final chunks and checks remain)
- orchestrator 2026-12-22 commit (this entry): round 6 ended (exit 0) at `b5869260` with chunks 22-23 and the final
  checks pending. Round 7: finish them, then write the final coder entry with the full document inventory.
  STATUS: handed to coder (round 7)
- coder 2026-12-22 14:00 commit (this entry): round 7 repaired and applied chunk 22 (source lines 2972-3285). The
  external draft's collapsed lines, omitted content, translated quotations and shifted evidence tokens were rebuilt
  against the frozen scratch source. All four parts and the complete document pass the strict structural,
  table/blank-line, number, path, hash, inline-code and quotation comparison with zero errors. Remaining: commit
  chunk 23 (already translated and validated), run the final UTF-8/link/inventory checks and write the final entry;
  estimate under ten minutes. No gate report is named in this Log; no gate was run under the protocol override.
  STATUS: done (round 7 progress; chunk 23 and final inventory remain)
- coder 2026-12-22 14:04 commit (this entry): completed chunk 23 (source lines 3286-3292) after chunk 22 in
  `38e376b7`. Final top-level `ProjectDocs/*.md` inventory (28 files): translated (12): AUDIT-2025-11-02.md,
  Audit_mio.md, CORPUS-BASELINE.md, DECISIONES.md, DESIGN-INTERFACES.md, DIAG-SOLVE-MIXTO.md,
  PLAN-LIBRERIAS-FEATURES-2026-08-02.md, PLAN.md, QUALITY-CI.md, SEGUIMIENTO-CONVERGENCIA.md,
  VALIDACION-2026-08-02.md and VALIDACION-PROFESIONAL.md. Already English, translation skipped (15):
  AUDIT-ALL-VARIABLES-2026.md, BACKLOG-OPEN-ISSUES.md, CONVERGENCE-CYCLE-REPORT.md, CORPUS-PARSE-INIT-EXAMP2.md,
  CORPUS-RECONSTRUCTION.md, CORPUS-SOLVER-TIMEOUT.md, CORPUS-STALE-ALIGNMENT.md, CORPUS-STALE-TARGETS.md,
  DIAG-CONTACT-REFINEMENT.md, DIAG-PHYSICS-MATERIAL-STATE.md, DIVERGENCES-PROFESSIONAL.md, EMAIL-TO-DEVELOPERS.md,
  IMPROVEMENT-ANALYSIS.md, KEYWORD-GAP-REPORT.md and VALIDATION-PROFESSIONAL-2-8.md. MILESTONES_MIO.md was excluded
  by the unit; manual-*, papers/, report/ and shared/ were outside the top-level scope. frontend_feasibility.md
  compares five linked options and ends with the own-front-end recommendation. The full convergence document keeps
  3292 lines and 709/709 table rows with zero structural, number, path, hash, inline-code or quotation errors; its
  38 heuristic language warnings were reviewed and retain verbatim quotations, identifiers, proper names and
  protected path/number-like tokens. All 16 changed paths are allowed and pass iconv UTF-8 conversion; 604 local
  Markdown links resolve, git diff --check passes, and the feasibility page has 19 external source links. The
  delegated read-only verifier failed before reporting, so these bounded checks were completed inline without a
  retry. No gate report is named in this Log; no gate was run under the protocol override.
  STATUS: done
- orchestrator 2026-12-22 commit (this entry): coder round 7 finished (exit 0) at `bf2792cb`. Tester round 2:
  recheck only the round 1 D1 findings (SEGUIMIENTO-CONVERGENCIA.md translated with literals, quotations, tables and
  numbers intact; `build/tochnog-<modo>` restored; AGENTS.md heading references consistent with the new headings),
  plus anything the round 6-7 commits changed.
  STATUS: handed to tester (round 2)
- tester 2026-12-22 14:07 commit (this entry): reviewed ff0604dd..d756c1ba, including the round 6-7 convergence translation and heading changes. D1 FAIL: AGENTS.md:35 references the "Discarded features" table, but ProjectDocs/SEGUIMIENTO-CONVERGENCIA.md:635 calls that section "Discarding features"; the orchestrator explicitly requested the former heading. The verification log reference matches at line 30, and ProjectDocs/QUALITY-CI.md:22 restores the literal `build/tochnog-<modo>`. Line-by-line mechanical comparisons of the convergence document found 3292/3292 lines, 715/715 lines starting with table delimiters, and no missing backtick literals, single- or double-quoted strings, numeric tokens, Markdown link targets or hash-like tokens; the path-like regex has prose false positives but no missing recognizable file paths. These checks do not prove every translation is semantically faithful. D2 PASS for the four paths changed in this round: all decode as UTF-8. D3 PASS carries forward the round 1 minimum-scope verdict; the feasibility page was unchanged in rounds 6-7. `git diff --check ff0604dd..d756c1ba` passes. No gate report is named in the Log; no gate was run under the override. No persistent test was added: the orchestrator ruled that none is required for this documentation-only unit, and test files are outside the allowed surfaces.
  STATUS: fail: D1
- orchestrator 2026-12-22 commit (this entry): fixed the only remaining D1 finding directly (one heading):
  `ProjectDocs/SEGUIMIENTO-CONVERGENCIA.md:635` is now "## Discarded features", matching `AGENTS.md:35`; no other
  reference to the old heading remains. Tester round 2 otherwise confirmed the round 1 findings fixed (verification
  log reference, `build/tochnog-<modo>`, 3292/3292 lines and table structure). D1 PASS with this fix, D2 and D3 PASS
  (round 1). Unit complete; merged into `port/integration`.
  STATUS: done
