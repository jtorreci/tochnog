# Wave 10, team D: Book part I: worked examples

Branch `port/w10-team-d`, based on `port/integration`. Rules: `odd/factory/RULES.md` with the overrides below.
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

Turn the examples of the GNU manual (chapter 4) into a worked examples chapter. Their inputs are in
`validation-suite/test-2014/test/examp*.dat` (25 inputs; there is no example 13 or 21 input).
1. `ProjectDocs/manual-user/book/examples.md`: the chapter page, one line per example (link, physics, what it
   shows), grouped by physics.
2. One page per example, `book/example_<NN>.md` with two digits (`example_01.md` ...): the problem, the model
   (geometry, mesh, materials, loads), the input explained in parts, the full input in a `tochnog` block that
   runs (shortened and marked as such when the full run exceeds the 120 s limit, with the path of the full
   input), what to look at in the output, and at least one figure made from the run's output (a mesh, a
   deformed shape, or a curve).
3. Check each input with the current binary first. An example that no longer runs, or whose result differs
   from what the GNU manual says, is documented as it runs now and reported in your Log with the evidence.
Copy the inputs as they are (the suite file stays unchanged). Adapt the GNU manual's description text where
it is still true, and cite it.

## Shared pattern (wave 10)

The user manual becomes a book: Part I is a narrative read in order, Part II is the keyword reference (the
existing pages). `ProjectDocs/manual-user/book/README.md` (team A) orders Part I. Team A writes the basic
information and input file chapters and builds the book in Texinfo; team B the field equations (heat,
groundwater flow, wave equation, contact); team C the material deformation chapter; team D the worked
examples. Each team only writes its own files. Do not touch keyword reference pages: report a wrong reference
page in your Log for the orchestrator.

## Allowed edit surfaces

ProjectDocs/manual-user/book/examples.md
ProjectDocs/manual-user/book/example_*.md
ProjectDocs/manual-user/book/fig/example_*
odd/factory/w10-team-d.md

## Gate commands

    python3 scripts/docs/check_pages.py --strict --architecture ProjectDocs/manual-user/book/examples.md ProjectDocs/manual-user/book/example_*.md
    python3 scripts/docs/run_examples.py ProjectDocs/manual-user/book/example_*.md

## Acceptance criteria

- WD1: the chapter page and one page per available example exist, grouped by physics.
- WD2: every example page has the parts listed, its input runs (or a marked shortened version runs), and it
  has at least one figure made from the run.
- WD3: examples that no longer run or disagree with the GNU manual are reported with evidence.
- WD4: no file outside the allowed surfaces changes, and the docs gate passes.

## Log
