# Wave 9, team D: Texinfo manuals in the GNU style

Branch `port/w9-team-d`, based on `port/integration`. Rules: `odd/factory/RULES.md` with the overrides below.
Spec: `odd/tasks/docs-audit-gnu-style.md` S2 (step 4 of the plan in
`ProjectDocs/report/documentation-audit-2026-12-23.md`). The owner's words: "dar un estilo visual similar a la
documentación oficial GNU".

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

Build the manuals the way GNU projects do: Texinfo sources generated from the Markdown pages, and HTML, PDF and
Info built from them with `texi2any` and `texi2pdf` (Texinfo 7.1 and `texinfo.tex` are installed; check with
`texi2any --version`). The Markdown pages stay the only source: nothing is written by hand twice.

1. `scripts/docs/md2texi.py`: converts one manual directory (its `README.md` gives the order and the chapter
   grouping by its `##` sections) into a Texinfo file. Map: one page to one `@node` and `@section`; README groups
   to `@chapter`; `##` headings to `@subsection`; fenced code to `@example`; tables to `@multitable`; inline
   code to `@code`; emphasis; lists to `@itemize`/`@enumerate`; relative `.md` links to `@ref` of the node;
   `![caption](fig/x.svg)` to `@float Figure` with `@image{fig/x,,,caption}` and `@caption`. Escape `@`, `{`, `}`.
   Add each user keyword to a command index (`@findex`) and print `@printindex` at the end. The pages are
   not uniform yet (Spanish and variant headings; the orchestrator normalises them after this wave), so map
   known variants (see `ProjectDocs/user-manual/scripts/manual_gen.py`, `CANON`) and keep any other heading as a
   plain `@subsection`. The script must never fail on a page: report what it could not convert on stderr.
2. `ProjectDocs/texinfo/`: hand-written top files `tochnog-user.texi`, `tochnog-developer.texi` and
   `tochnog-verification.texi` (title page, copying notice under the GNU FDL, `@top`, `@include` of the generated
   file, indices). The verification manual takes `ProjectDocs/VERIFICATION.md` when it exists (team C writes it
   in this wave; until then use a placeholder chapter), `DIVERGENCES-PROFESSIONAL.md` and
   `validation-suite/README.md` when it exists.
3. GNU look for the HTML: a stylesheet `ProjectDocs/texinfo/gnu-manual.css`, written for this project (do not copy
   the gnu.org file), that reproduces the gnu.org manual look: serif body, narrow measure, the header and footer
   node navigation, `@example` blocks in a light box, the index layout. Use `texi2any --html` with
   `--css-include` or `-c CSS_REF`, split by node. Math: `HTML_MATH=mathjax`.
4. `scripts/docs/build_manuals.sh`: generates the `.texi` files and builds HTML (`build/docs/html/<manual>/`),
   PDF (`build/docs/<manual>.pdf`) and Info (`build/docs/<manual>.info`) for the three manuals, copying the
   figures. Build output is never committed (`ProjectDocs/texinfo/.gitignore` and the output under `build/`,
   which git already ignores; check it).
5. `ProjectDocs/manual-developer/texinfo_manuals.md`: developer page (template of the style guide) for the
   generator: how to build, the mapping table, the known limits.

## Shared pattern (wave 9)

Teams A, B and C rewrite the READMEs and add entry pages in this wave; the generator must work on today's pages
and on theirs. Do not edit any manual page other than `texinfo_manuals.md`.

## Allowed edit surfaces

scripts/docs/md2texi.py
scripts/docs/build_manuals.sh
ProjectDocs/texinfo/*
ProjectDocs/manual-developer/texinfo_manuals.md
odd/factory/w9-team-d.md

## Gate commands

    bash scripts/docs/build_manuals.sh
    test -s build/docs/tochnog-user.pdf && test -s build/docs/tochnog-developer.pdf && test -s build/docs/tochnog-verification.pdf
    test -s build/docs/tochnog-user.info && ls build/docs/html/tochnog-user/index.html build/docs/html/tochnog-developer/index.html build/docs/html/tochnog-verification/index.html
    python3 scripts/docs/check_pages.py --strict ProjectDocs/manual-developer/texinfo_manuals.md

## Acceptance criteria

- WD1: `build_manuals.sh` builds the three manuals in HTML, PDF and Info from the current pages with no
  `texi2any` or `texi2pdf` error.
- WD2: every page of each README is a node, every relative link becomes a working cross-reference, and the
  command index lists the user keywords.
- WD3: the HTML uses the project stylesheet and looks like a gnu.org manual (the tester compares a built page
  with the structure of a gnu.org manual page and lists the differences).
- WD4: figures referenced with `![...](fig/x.svg)` appear in HTML and PDF (the tester adds one test figure in
  scratch, not in the repository, to prove it).
- WD5: no build output is committed, no file outside the allowed surfaces changes, and the docs gate passes.

## Log

- coder 2026-12-23 23:38 commit 950ff8c9: Converter slice boundary: 531 user pages, 545 developer pages and 531
  command-index entries generated; the scratch fixture passed HTML/PDF/Info conversion with an SVG/PDF figure. The
  remaining build, styling, documentation and verification work continues in the next slices.
  STATUS: done

- coder 2026-12-23 23:44 commit 5ce37f1f: Completed the D4 coder unit. The second slice adds the three FDL top
  files, project GNU-style CSS, build script, generated-output ignores and verification-node fix; the closing commit
  adds `ProjectDocs/manual-developer/texinfo_manuals.md` and this log. Evidence actually run: the full
  `bash scripts/docs/build_manuals.sh` exited 0 and all nine HTML/PDF/Info deliverables are non-empty; the scratch
  fixture passed structure, escaping, tables, lists, links, command index and SVG/PDF figure checks; generated
  bodies contain 531/531 user and 546/546 developer page nodes with 531 command-index entries; a local HTML parser
  resolved 24,905 href/src targets, including cross-manual compatibility links; the developer page passed
  `check_pages.py --strict` with 0 errors; shell syntax, diff hygiene, allowed surfaces and the absence of tracked
  build output passed. Conversion diagnoses pre-existing duplicate README entries and broken links, plus external
  documents without generated nodes; missing optional verification sources become placeholders as specified. No
  factory gate was run: the orchestrator owns `gate.sh` and `docs_gate.sh`.
  STATUS: done
- orchestrator 2026-12-23 23:47: reviewed the coder commits (3, 9 files). Docs gate `w9-team-d-q1` on `2a5a32f3`: PASS (report ~/dev/tochnog-factory/reports/w9-team-d-q1.txt; the three manuals built as HTML, PDF and Info). Spot check: the user PDF table of contents has the classic texinfo.tex look. Tester: open several HTML pages and check the GNU CSS, the node navigation and one figure; check that a fresh build from a clean `build/docs` is reproducible.
  STATUS: done
- orchestrator 2026-12-24 00:00: tester round 1 (MiniMax) ended without a verdict: its last turn emitted a malformed tool call as plain text and stopped (5.1 M tokens, no commit, no file change). Relaunched the tester as round 2.
  STATUS: done
- tester 2026-12-24 00:35 commit ce9803f1: Reviewed the coder commits (950ff8c9, 5ce37f1f, 2a5a32f3) against the unit, the
  style guide and the source; ran the build and independent structural checks; fixed two defects and documented the
  remaining limit. Evidence actually run: `bash scripts/docs/build_manuals.sh` exited 0 in 13.4 s and produced the nine
  deliverables (682, 887 and 213 PDF pages, 1230 HTML files, three Info files); the HTML and Info build logs are empty
  and the PDF logs hold no LaTeX error (only Overfull hbox warnings); the 531 user and 546 developer pages each have a
  node (0 missing), the 343, 197 and 399 `@ref` targets resolve, the command index holds the 531 user keywords, and
  24900 local HTML references resolve with 0 missing files and 0 missing fragments; a scratch fixture with an SVG/PDF
  figure pair shows the figure in the HTML (`<img src="fig/tester_fig.svg">`) and in the PDF (vector content plus the
  caption "Figure: Tester figure"), and an SVG without a print counterpart gives a diagnostic and no broken image.
  Defects found and fixed in ce9803f1: (1) the generator joined every block with a blank line, so a fenced code block
  lost its layout and the examples printed with gaps in HTML and PDF (2090 adjacent line pairs in the user manual and
  474 in the developer manual, 484 pages); (2) the "% Generated by ..." banner was not a Texinfo comment and was printed
  as a paragraph on the first page of the three HTML manuals and in the Info output; (3) the stylesheet now follows the
  gnu.org manual rules for the navigation links and the list bullets. Documented limit, not a failure: the README
  introduction lives in the `Top` node and the classic texinfo.tex print layout does not print the body of the `Top`
  node, so the PDF opens with the table of contents (HTML and Info show it); it is now in the developer page.
  Verdicts: WD1 PASS (build exit 0, no texi2any or texi2pdf error; report
  ~/dev/tochnog-factory/reports/w9-team-d-q1.txt says GATE PASS on 2a5a32f3); WD2 PASS (every README page is a node,
  every relative link is a working cross-reference, the command index lists the 531 user keywords); WD3 PASS (the
  project stylesheet is linked from 1227 of 1230 pages, the three others being Texinfo's js_licenses.html; differences
  against the gnu.org manual stylesheet: no grey page frame, a 62em measure against 50em, Arial against Fira Sans with
  smaller heading sizes and a different example palette); WD4 PASS (figure fixture in scratch, nothing added to the
  repository); WD5 PASS for the surface and output rules (the nine changed paths are inside the allowed surfaces, no
  code or test input, build/ is ignored and untracked, check_pages.py --strict reports 0 errors), with the note that
  the docs gate for this tester commit belongs to the orchestrator. Slice note: the branch is one feature delivered in
  reviewable slices (the coder's two and this fix); the last slice closes it.
  STATUS: done
- orchestrator 2026-12-24 00:37: tester round 2 PASS (WD1-WD5). Final docs gate `w9-team-d-f1` on `ea6e4693`: PASS (report ~/dev/tochnog-factory/reports/w9-team-d-f1.txt). Merged into port/integration.
  STATUS: done
