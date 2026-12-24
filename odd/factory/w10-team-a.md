# Wave 10, team A: Book part I: basic information, input file and book assembly

Branch `port/w10-team-a`, based on `port/integration`. Rules: `odd/factory/RULES.md` with the overrides below.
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

1. `ProjectDocs/manual-user/book/README.md`: the ordered list of Part I, one line per chapter (link and one
   sentence), in this order: introduction, basic information, input file, conventions, tutorial, the field
   equations (team B: `theory_heat.md`, `theory_groundflow.md`, `theory_wave.md`, `theory_contact.md`), material
   deformation (team C: `theory_material.md` and its sections), worked examples (team D: `examples.md`), glossary;
   then a link to Part II (`../README.md`). Link the chapters of other teams by their file names even before
   they exist.
2. `book/basic_information.md`: how a calculation is run (command line, input base name, output files and what
   each holds), program capabilities as a map of the physics and the element families, space and time
   discretization, pre- and post-processing (GiD, Gmsh, VTK, Tecplot, FRD output as this program implements
   them), files used by Tochnog. Model the topics on chapter 2 of the GNU manual and chapter 1 of the
   Professional manual.
3. Extend `input_file.md` into the input file chapter: general remarks, the initialization part (every record
   allowed before `end_initia`, grouped by purpose), the data part (data items and indexes, ranges, define
   blocks, arithmetic blocks, conditional blocks, counters, control indices), with a short input that runs for
   each mechanism. Model it on chapters 5 to 7 of the GNU manual and 3 to 5 of the Professional manual. Check
   each mechanism against `input.cc`.
4. Update `introduction.md` and `conventions.md` only where the new chapters make them repeat or contradict.
5. Book assembly in Texinfo: `scripts/docs/md2texi.py` and `ProjectDocs/texinfo/tochnog-user.texi` build the user
   manual as Part I (the chapters in the order of `book/README.md`, each as a chapter with its sections) followed
   by Part II (the reference). Part II follows the topic order of `ProjectDocs/manual-user/README.md`: each topic
   heading of the README becomes a chapter of Part II and its pages become the sections of that chapter, in the
   README order (no longer alphabetical). The command index keeps one entry per keyword. Figures of `book/fig/` appear in the PDF and the HTML. Update
   `ProjectDocs/manual-developer/texinfo_manuals.md`. `bash scripts/docs/build_manuals.sh` must stay green while
   other teams' chapters are still missing (a missing chapter is skipped with a warning).
   The converter maps Markdown math, `$...$` inline and `$$...$$` display (used by teams B and C), to `@math` and
   `@displaymath`, with MathJax for the HTML output.

## Shared pattern (wave 10)

The user manual becomes a book: Part I is a narrative read in order, Part II is the keyword reference (the
existing pages). `ProjectDocs/manual-user/book/README.md` (team A) orders Part I. Team A writes the basic
information and input file chapters and builds the book in Texinfo; team B the field equations (heat,
groundwater flow, wave equation, contact); team C the material deformation chapter; team D the worked
examples. Each team only writes its own files. Do not touch keyword reference pages: report a wrong reference
page in your Log for the orchestrator.

## Allowed edit surfaces

ProjectDocs/manual-user/book/README.md
ProjectDocs/manual-user/book/basic_information.md
ProjectDocs/manual-user/book/fig/basic_*
ProjectDocs/manual-user/input_file.md
ProjectDocs/manual-user/introduction.md
ProjectDocs/manual-user/conventions.md
scripts/docs/md2texi.py
scripts/docs/build_manuals.sh
ProjectDocs/texinfo/tochnog-user.texi
ProjectDocs/texinfo/gnu-manual.css
ProjectDocs/manual-developer/texinfo_manuals.md
odd/factory/w10-team-a.md

## Gate commands

    python3 scripts/docs/check_pages.py --strict --architecture ProjectDocs/manual-user/book/README.md ProjectDocs/manual-user/book/basic_information.md ProjectDocs/manual-user/input_file.md ProjectDocs/manual-user/introduction.md ProjectDocs/manual-user/conventions.md
    python3 scripts/docs/run_examples.py ProjectDocs/manual-user/book/basic_information.md ProjectDocs/manual-user/input_file.md
    bash scripts/docs/build_manuals.sh
    test -s build/docs/tochnog-user.pdf && test -s build/docs/html/tochnog-user/index.html

## Acceptance criteria

- WA1: `book/README.md` orders Part I as specified and links Part II.
- WA2: the basic information and input file chapters cover the topics listed, every mechanism is checked
  against `input.cc`, and every input they show runs.
- WA3: the Texinfo user manual has Part I then Part II, Part II ordered by the README topics, with the figures, and
  builds as PDF, HTML and Info.
- WA4: no Professional manual sentence is copied; GNU manual sources are cited.
- WA5: no file outside the allowed surfaces changes, and the docs gate passes.

## Log

- coder 2026-12-24 01:03 commit ed1964e6: Progress checkpoint. Added the ordered book index, basic-information
  chapter, reproducible SVG/PDF workflow figure and focused introduction/conventions updates in `ed1964e6`.
  Added the expanded input-file chapter in `40f4d458`. The seven complete inputs initially exposed one counter
  example defect (the element and material group received different indices); after correcting the example,
  `run_examples.py` ran 7 examples with 0 failures. A source-to-page inventory found all 72 accepted
  initialization names from `input.cc` in the chapter. The figure generator initially produced unstable SVG IDs;
  after setting a fixed hash salt, two consecutive SVG and PDF generations were byte-identical. Route: one
  read-only `gentle-ai-explore` mapped the generator/parser; the bounded Texinfo writer ran after the context
  backstop; narrative chapters stayed inline. Delivery strategy: `feature-branch-chain`; slices are `ed1964e6`,
  `40f4d458` and the book-assembly commit below.
  STATUS: done
- coder 2026-12-24 01:03 commit 1eb50cd7: Completed the round 1 coder unit. Work commits: `ed1964e6`
  (narrative orientation and figure), `40f4d458` (input language and runnable mechanisms) and `1eb50cd7`
  (Part I/Part II Texinfo assembly, math, figures and developer documentation). The specified local GNU and
  Professional PDFs were absent because this worktree has no `external-downloads/` tree; I used the official
  GNU manual HTML at `https://tochnog.sourceforge.net/tnu/tnu.html` for the cited GNU chapters and did not read
  or copy Professional prose. Current-source differences are stated in the chapters: `counter_c_apply`
  increments its counter in both counter-substitution paths, unlike the old GNU text, and the Maxwell
  initialization names allocate fields although `maxwell()` reports that the analysis is unavailable.
  Evidence run by this coder: the four available narrative pages passed `check_pages.py --strict
  --architecture` with 0 errors; the exact five-page gate command checked 5 pages and returned 1 only for the
  six intentionally linked but absent cross-team chapters (`theory_heat.md`, `theory_groundflow.md`,
  `theory_wave.md`, `theory_contact.md`, `theory_material.md`, `examples.md`); `run_examples.py` ran 7 inputs,
  0 failed; `texinfo_manuals.md` passed its strict check; Python compilation and shell syntax checks exited 0;
  `bash scripts/docs/build_manuals.sh` exited 0 and built all three manuals as HTML, PDF and Info. The user
  HTML and Info logs are empty; the 710-page user PDF has 0 TeX error lines, 0 undefined control sequences and
  0 missing-figure diagnostics. The worker's scratch book fixture was rerun by me: 0 failures, including
  inline/display math and MathJax, missing-chapter warnings, distinct Part I/Part II nodes, 536 unique
  command-index entries, all 536 Part II pages in README order and 552 unique actual nodes. The actual HTML
  references `basic_workflow.svg`, and PDF text extraction shows both its caption and vector text.
  `git diff --check a1281215..HEAD` is clean; the 12 work paths are all allowed and no code, test input or
  `scripts/build_safe.sh` changed. No factory gate was run and no gate report exists in this Log yet.
  Tester focus: independently review the counter and conditional examples against `input_read_string()` and
  `input_skip_comment()`, the complete initialization inventory and dependencies, the deliberate duplicate
  entry pages in Parts I/II, and the math/figure fixture. The full five-page link check can pass only after
  the six cross-team chapters arrive; this is an integration dependency, not a claimed PASS. Pre-existing
  reference-page diagnostics for the orchestrator, outside my surfaces: `prism15.md` links to absent
  `prism6.md`, `tet10.md` and `hex27.md`; the specialized plastic-strain pages link to absent
  `materi_strain_plasti.md`; `materi_plasti_diprisco_history.md` links to absent
  `materi_history_variables.md`; `group_interface.md` and `support_edge_normal.md` have padded table rows.
  STATUS: done
- 2026-12-24 08:20 (orchestrator): coder r1 reviewed (4 commits, 13 files). Docs gate w10-team-a-q1: GATE FAIL only on six links in book/README.md to chapters owned by teams B, C and D (theory_*.md, examples.md); they resolve when those branches merge, so the failure is accepted as expected. run_examples 7/0, build_manuals.sh rc=0. Report /home/jtorreci/dev/tochnog-factory/reports/w10-team-a-q1.txt. Tester round 1 launched.
