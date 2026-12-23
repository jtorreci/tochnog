# Wave 10, team B: Book part I: field equations (heat, groundwater flow, wave equation, contact)

Branch `port/w10-team-b`, based on `port/integration`. Rules: `odd/factory/RULES.md` with the overrides below.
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

Write one chapter per field, in `ProjectDocs/manual-user/book/`:
1. `theory_heat.md`: the convection-diffusion equation, convection and radiation to the environment, the dofs
   and records involved.
2. `theory_groundflow.md`: groundwater flow, saturated and unsaturated, the phreatic level, the coupling with
   deformation (pore pressure, effective stress) as this program implements it.
3. `theory_wave.md`: the wave equation.
4. `theory_contact.md`: contact analysis, the contact elements and spring models, friction and heat generation.
Each chapter: the governing equation in the notation of the code (Texinfo/LaTeX math: `$...$` inline and
`$$...$$` display, which the converter maps to `@math` and `@displaymath`), the meaning of each term, the
records that switch it on and set its parameters (linked to `../<keyword>.md`), the dofs it adds, the boundary
conditions, and one small example that runs. Model the topics on chapter 3 of the GNU manual and chapter 2 of
the Professional manual; verify every equation against the element routines that assemble it.

## Shared pattern (wave 10)

The user manual becomes a book: Part I is a narrative read in order, Part II is the keyword reference (the
existing pages). `ProjectDocs/manual-user/book/README.md` (team A) orders Part I. Team A writes the basic
information and input file chapters and builds the book in Texinfo; team B the field equations (heat,
groundwater flow, wave equation, contact); team C the material deformation chapter; team D the worked
examples. Each team only writes its own files. Do not touch keyword reference pages: report a wrong reference
page in your Log for the orchestrator.

## Allowed edit surfaces

ProjectDocs/manual-user/book/theory_heat.md
ProjectDocs/manual-user/book/theory_groundflow.md
ProjectDocs/manual-user/book/theory_wave.md
ProjectDocs/manual-user/book/theory_contact.md
ProjectDocs/manual-user/book/fig/theory_field_*
odd/factory/w10-team-b.md

## Gate commands

    python3 scripts/docs/check_pages.py --strict --architecture ProjectDocs/manual-user/book/theory_heat.md ProjectDocs/manual-user/book/theory_groundflow.md ProjectDocs/manual-user/book/theory_wave.md ProjectDocs/manual-user/book/theory_contact.md
    python3 scripts/docs/run_examples.py ProjectDocs/manual-user/book/theory_heat.md ProjectDocs/manual-user/book/theory_groundflow.md ProjectDocs/manual-user/book/theory_wave.md ProjectDocs/manual-user/book/theory_contact.md

## Acceptance criteria

- WB1: the four chapters exist and each has its equation, terms, records, dofs, boundary conditions and a
  running example.
- WB2: every equation names the routine that assembles it and matches it.
- WB3: no Professional manual sentence is copied; GNU manual sources are cited.
- WB4: no file outside the allowed surfaces changes, and the docs gate passes.

## Log
