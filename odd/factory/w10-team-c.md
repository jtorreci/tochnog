# Wave 10, team C: Book part I: material deformation and flow

Branch `port/w10-team-c`, based on `port/integration`. Rules: `odd/factory/RULES.md` with the overrides below.
Spec: `odd/tasks/docs-audit-gnu-style.md` S1 and D10 (the user manual as a book, Part I).

## Documentation overrides (wave 10)

This wave writes documentation only. These overrides replace the code rules of `odd/factory/RULES.md`; every
other rule there applies (surfaces, git, scratch, log protocol, STATUS line).

- Never change a `.cc`, `.h`, makefile, test input or `scripts/build_safe.sh`. The docs gate fails on any of them.
- Follow `ProjectDocs/style/documentation-style.md` for every page. Book chapters have a free structure: check
  them with `python3 scripts/docs/check_pages.py --strict --architecture <page.md>`.
- Every claim about the program must be checked against the source in this worktree (grep, or the codegraph
  index): each equation, option and default value names the function that implements it. Name files and
  functions, never line numbers. Where the code and a manual disagree, the code wins; record the difference.
- Sources for structure and content:
  - the GNU manual, `external-downloads/professional/Tochnog-Manual-3.0-2014.pdf` (Dennis Roddeman, GNU GPL, as
    the program). Its text may be adapted when it is still true for this program; cite it in a `## Sources`
    section at the end of the chapter.
  - the Professional manual, `external-downloads/professional/UserManual-professional-2024.pdf` (text version
    `UserManual-professional.txt`). It is proprietary: use it only for structure and topics. Never copy or
    closely paraphrase its sentences. Where it describes a feature this program lacks, say so and link
    `ProjectDocs/DIVERGENCES-PROFESSIONAL.md`.
  - extract text with `pdftotext -layout -f <first> -l <last> <pdf> -` into your scratch directory only.
- A reference Tochnog binary built from `port/integration` is at `~/dev/tochnog-factory/bin/tochnog`. Run every
  example with `python3 scripts/docs/run_examples.py <page.md>` (memory limit and 120 s timeout). Never build
  Tochnog. An input that cannot run within the limit is shown shortened (fewer timesteps or a coarser mesh) and
  marked as such, with the path of the full input.
- Link keywords to their reference page (`../<keyword>.md`); do not repeat the reference page, explain how the
  keywords work together.
- Figures go to `ProjectDocs/manual-user/book/fig/` with the prefix of your unit: `<name>.svg` plus `<name>.pdf`,
  with their source (`.py` with matplotlib, or TikZ `.tex`) committed next to them. A result plot is made from
  the output of a run of the example it illustrates.
- Write in English, in the plain technical register of the GNU manuals: short sentences, defined terms, no
  marketing language and no development history.

## Unit

Write the material deformation chapter in `ProjectDocs/manual-user/book/`, split into section pages so that
no page grows past about 600 lines:
1. `theory_material.md`: the chapter page. The balance of momentum, the memory types (total and updated
   Lagrange, small strain), the stress and strain measures, the order in which the material routine combines the
   models (`materi()` in `materi.cc`), and a map of the section pages.
2. `theory_material_elasticity.md`: isotropic, transverse isotropic and nonlinear elasticity laws.
3. `theory_material_plasticity.md`: the plasticity models (yield functions, flow rules, hardening), grouped by
   family; for each, the records and the function that implements it.
4. `theory_material_other.md`: viscosity and viscoplasticity, damage, creep, thermal expansion, hypoplasticity
   and the other models this program implements.
Each section: the equations in the notation of the code (`$...$` and `$$...$$`), the records linked to
`../<keyword>.md`, and one small example that runs. List the models the Professional manual describes and this
program lacks, with a link to `ProjectDocs/DIVERGENCES-PROFESSIONAL.md`. Model the topics on 3.2 of the GNU
manual and 2.2 of the Professional manual; verify every model against its routine.

## Shared pattern (wave 10)

The user manual becomes a book: Part I is a narrative read in order, Part II is the keyword reference (the
existing pages). `ProjectDocs/manual-user/book/README.md` (team A) orders Part I. Team A writes the basic
information and input file chapters and builds the book in Texinfo; team B the field equations (heat,
groundwater flow, wave equation, contact); team C the material deformation chapter; team D the worked
examples. Each team only writes its own files. Do not touch keyword reference pages: report a wrong reference
page in your Log for the orchestrator.

## Allowed edit surfaces

ProjectDocs/manual-user/book/theory_material.md
ProjectDocs/manual-user/book/theory_material_*.md
ProjectDocs/manual-user/book/fig/theory_material_*
odd/factory/w10-team-c.md

## Gate commands

    python3 scripts/docs/check_pages.py --strict --architecture ProjectDocs/manual-user/book/theory_material.md ProjectDocs/manual-user/book/theory_material_elasticity.md ProjectDocs/manual-user/book/theory_material_plasticity.md ProjectDocs/manual-user/book/theory_material_other.md
    python3 scripts/docs/run_examples.py ProjectDocs/manual-user/book/theory_material.md ProjectDocs/manual-user/book/theory_material_elasticity.md ProjectDocs/manual-user/book/theory_material_plasticity.md ProjectDocs/manual-user/book/theory_material_other.md

## Acceptance criteria

- WC1: the chapter page and the three section pages exist, with the topics listed.
- WC2: every model names its routine and matches it; every example runs.
- WC3: the models of the Professional manual that this program lacks are listed with a divergence link.
- WC4: no Professional manual sentence is copied; GNU manual sources are cited.
- WC5: no file outside the allowed surfaces changes, and the docs gate passes.

## Log
- 2026-12-24 08:05 (orchestrator): coder r1 on agy/gemini-4-carbon-high ended with exit 3 after 5 min and no changes: "Individual quota reached ... Resets in 3h59m44s." Coder reassigned to kimi-coding/k3.1-pro; relaunched as coder round 2.
