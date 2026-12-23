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
