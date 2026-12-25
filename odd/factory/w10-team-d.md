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

- coder 2026-12-24 00:22 commit e94f5fd4: Recovered the authoritative GNU PDF and example set. The integration source directory and the official 2014 `test.zip` both contain 22 `examp*.dat` files, not 25: 1-12, 14-20 and 22-24; their bytes and the PDF SHA-256 match. Original runs used the reference binary with the required limits: 8 exited 0; examples 1, 2, 3, 5, 6, 8, 10, 11, 12, 14, 17, 18 and 19 reported the target differences being documented; 22 stopped with the Cam-Clay error being documented. All 22 documentation variants then exited 0; only 22 omits time stepping, while the 13 target mismatches omit only the two legacy target records. Page and figure generation continues.
  STATUS: done
- coder 2026-12-24 00:47 commit e89334eb: Completed the chapter index and 22 available worked-example pages (there are no inputs 25-27 in either authoritative source), with 22 run-generated SVG/PDF pairs and `example_figures.py`. Work commits: `f9b96625` (flow/scalar), `74a676c7` (heat/thermomechanics), `e5247cf5` (constitutive/contact), `e89334eb` (mesh studies and index). Checks actually run: `check_pages.py --strict --architecture` = 23 pages, 0 errors; `run_examples.py` = 22 run, 0 failed; every fenced input compared byte-for-byte with the verified variant; all figure pairs and Python syntax checked; `git diff --check` and the allowed-surface check passed. Original-run evidence is in `$HOME/dev/tochnog-factory/scratch/w10-team-d/runs/`: 4, 7, 9, 15, 16, 20, 23 and 24 exited 0. The 13 target failures are documented in the pages with expected/tolerance/actual: 1 = -0.041/0.1/0.13907; 2 = -0.63/0.05/-1.95156e-321; 3 = -124.8/1/-126.374; 5 = 1/1.e-2/1.03528; 6 = 0.51/2.e-2/0.359375; 8 = 0.146314/1.e-3/0.132006; 10 = 0.002/2.e-4/-0.00402077; 11 = 1.e-4/1.e-5/-1.35835e-06; 12 = -0.000113905/1.e-5/-0.000222081; 14 = 15.131/1/34.6714; 17 = -20506/100/-33405.2; 18 = 6.07489e+07/1.e6/8.61182e+07; 19 = 0.00488352/1.e-4/0.00649653. Original 22 exits 1 before output with `Error detected for camclay plasticity.`; its documented mesh-only variant removes `control_timestep` and both targets. The other 13 executable variants remove only the two legacy target records, never a model parameter; original suite inputs were not modified. Tester: review those omissions, the current-result tables, the manual/input disagreement notes, and figure provenance. Reference-page issues reported, not edited: `group_materi_plasti_visco_power.md` omits the legacy third value read by `stress.cc` (`set_stress()`); Spanish headings remain in `control_print_history.md`, `materi_strain_plasti_druckprag.md`, `group_materi_plasti_camclay_history.md`, `group_materi_elasti_camclay_pressure_min.md` and `control_repeat_save.md`; several GNU record names lack direct reference pages and remain unlinked code font. The coder did not run either factory gate; the orchestrator's gate report is pending.
  STATUS: done
- 2026-12-24 08:20 (orchestrator): coder r1 reviewed (5 commits, 69 files, 45 figures). Docs gate w10-team-d-q1: GATE PASS. Report /home/jtorreci/dev/tochnog-factory/reports/w10-team-d-q1.txt. Note for the tester: several matplotlib SVGs exceed 5000 lines (example_06.svg about 22000); check they render and are not needlessly heavy. Tester round 1 launched.
- tester 2026-12-24 08:27 commit db16c624: Reviewed the coder diff (`port/integration`..HEAD, 5 work commits, 69 files) against the unit, `ProjectDocs/style/documentation-style.md` and the source; ran the 22 original inputs and the 22 documented inputs myself with the reference binary (`ulimit -v 4000000`, `timeout 120`, `LC_ALL=C`); fixed five findings and committed the fix as `db16c624`; log in this commit.
  Checks I ran (own evidence, scratch in `$HOME/dev/tochnog-factory/scratch/w10-team-d/tester/`): original inputs: 4, 7, 9, 15, 16, 20, 23, 24 exit 0; 1, 2, 3, 5, 6, 8, 10, 11, 12, 14, 17, 18, 19 exit 1 with the target messages "The actual value is ..." quoted by the pages (1 = 0.13907, 2 = -1.95156e-321, 3 = -126.374, 5 = 1.03528, 6 = 0.359375, 8 = 0.132006, 10 = -0.00402077, 11 = -1.35835e-06, 12 = -0.000222081, 14 = 34.6714, 17 = -33405.2, 18 = 8.61182e+07, 19 = 0.00649653); 22 stops with "Error detected for camclay plasticity." before any output. Documented inputs: 22 blocks, all exit 0 (`run_examples.py`: "examples: 22 run, 0 failed"; `check_pages.py --strict --architecture`: "pages: 23 checked, 0 errors"). Block-to-input comparison against the authoritative `test.zip` bytes: 8 pages identical to the original input, 13 pages differ only by the two target records, example 22 differs by the two target records and `control_timestep 20 0.001 0.12` (marked as a shortened variant). Every mesh size, field value and coordinate quoted on the pages was checked against the run output (nodes, elements, `post_point_dof`, `post_point_dof_calcul`, `post_line_dof`, `node 259`, `node 545`, `node_dof 4`, final times, warnings of example 16): all as stated. The 22 committed SVGs regenerate byte-identically from `fig/example_figures.py` and my own runs (only matplotlib's random ids and the date differ), so every figure is made from the run output. The 22 "Sources" citations of the GNU manual use the manual's own section numbers (4.1 to 4.20, then 4.21 for example 22, 4.22 for 23 and 4.23 for 24), which match `pdftotext -layout` of the 2014 PDF.
  Fixed in `db16c624` (5 findings): (1) the "Sources" of the 22 pages and of the chapter cited `validation-suite/test-2014/test/exampNN.dat`, a repository path that does not exist (`validation-suite/test-2014/` holds 244 flat `.dat` files and never held the example inputs); the pages now name the source as the example set distributed with the GNU Tochnog 3.0 release (2014), and the chapter states that the inputs are not part of the validation suite of this repository; (2) example 14: `s_epp` reaches 2.08995856426 at the entry of the die (node 204 at 0.0625, 0.99375), not 1.377; (3) example 15: the GiD mesh is renumbered from 1 to 507, the gaps up to node 545 are in the database; (4) example 18: the von Mises stress reaches 2.04e8 at the clamped left edge, not about 1.9e8; (5) example 23: the plastic strain components reach 0.0833 and the size `s_epp` reaches 0.0974, now both named.
  Reported, not edited (outside the allowed surfaces): the reference-page issues the coder listed stand (the legacy third value of `group_materi_plasti_visco_power`, the Spanish headings in `control_print_history.md`, `materi_strain_plasti_druckprag.md`, `group_materi_plasti_camclay_history.md`, `group_materi_elasti_camclay_pressure_min.md` and `control_repeat_save.md`, and the GNU record names without a reference page); the four pages that are two panels wide (`example_02`, `example_08`, `example_10`, `example_18`, 770 pt wide) and the 22 SVGs (2.9 MB in total, `example_06.svg` 525 kB and 21929 lines for the 7040-element mesh, its PDF 53 kB) are worth a look when team A sets the image width in the Texinfo build; the team file says the inputs are in `validation-suite/test-2014/test/examp*.dat` (25 inputs), but that path does not exist and the 2014 distribution holds 22 inputs, as the coder found.
  Verdicts: WD1 PASS (chapter page plus one page per available input, 22 pages, six physics groups, every page linked from the chapter, the missing inputs 13 and 21 stated); WD2 PASS (all seven parts on every page, one `tochnog` block per page that runs, one figure per page with SVG and PDF from the run output); WD3 PASS (the 13 target mismatches and the Cam Clay error of example 22 are reported with the expected value, the tolerance and the actual value, and the disagreements with the manual text of examples 2, 5, 8, 9, 11, 12, 15, 16, 20, 23 and 24 are stated); WD4 PASS (`git diff --name-only port/integration..HEAD` lists only the allowed surfaces, and the docs gate report `/home/jtorreci/dev/tochnog-factory/reports/w10-team-d-q1.txt` reads GATE PASS).
  STATUS: done
- 2026-12-25 17:40 (orchestrator): tester r1 PASS WD1-WD4. Prose comparison against the Professional manual: 0 shared prose runs. Docs gate w10-team-d-f1: GATE PASS (/home/jtorreci/dev/tochnog-factory/reports/w10-team-d-f1.txt). Merged into port/integration. The wrong input path in this team file was the orchestrator's; the pages now cite the GNU 3.0 distribution.
