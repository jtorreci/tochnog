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
