# Wave 9, team A: user manual structure and entry pages

Branch `port/w9-team-a`, based on `port/integration`. Rules: `odd/factory/RULES.md` with the overrides below.
Spec: `odd/tasks/docs-audit-gnu-style.md` S1 (step 1 of the plan in
`ProjectDocs/report/documentation-audit-2026-12-23.md`, user part, and the wrong-syntax findings of its 2.2).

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

1. Entry pages, new, each following the general rules of the style guide (free sections, `--architecture`):
   - `introduction.md`: what Tochnog GNU is, how this manual relates to the original Tochnog manual and to
     Tochnog Professional, how to run the program, which output files appear.
   - `input_file.md`: the layout of an input file (`echo`, `number_of_space_dimensions`, the initialization
     part, `end_initia`, the data part, `end_data`), with a complete minimal input that runs.
   - `conventions.md`: records, indexes and values; the `-ra ... -ra` range syntax; `-yes`/`-no` switches;
     dof names; units and sign conventions; element node numbering, with a figure of the bar2, quad4 and hex8
     node order (tensor order, as the suite inputs use it).
   - `glossary.md`: dof, node_dof, initia, control index, geometry entity, group, `no_index`, timestep, and the
     other terms the pages use without defining them.
   - `tutorial_elastic_block.md`: one complete worked model (a 2D elastic block under load), explained step by
     step, with its full input in a `tochnog` block that runs, what to look for in the output, and at least one
     figure (the mesh and boundary conditions, or a result plot made from the run's output).
2. `README.md`: rewrite it as a topic-ordered index. Start with the entry pages, then group every existing page
   by topic (input and meshes, elements, boundary conditions and loads, materials, groundflow and other fields,
   solvers and control, output and post-processing, checks). Each entry is one line: link and one short
   sentence. No dates, task IDs or history in the index. Every page now listed must stay listed exactly once.
3. Wrong examples and syntax (2.2 of the audit). Fix the pages below so that their example is a complete input
   in a `tochnog` block that runs, and their syntax is right; verify every keyword against `db_records.cc`:
   `element_3d.md` (hex8 node order), `bounda_dof.md` (`-range` and `-node_set` do not exist), and the 16 pages
   whose example uses `control_geometry`, `control_time` or `materi_elasti_young`, which do not exist:
   check_data, check_element_node, check_element_shape, check_error, check_memory, check_memory_usage, check_nan,
   check_solver, check_target, check_used, check_warning, force_point, input_abaqus, input_feflow_mesh, input_gmsh,
   post_point_move. Rewrite those 18 pages to the user page template while you are on them.

## Shared pattern (wave 9)

Team B writes the developer manual, team C the verification documents, team D the Texinfo generator. The
orchestrator will normalise headings of all other pages by script after this wave: do not touch other pages.

## Allowed edit surfaces

ProjectDocs/manual-user/README.md
ProjectDocs/manual-user/introduction.md
ProjectDocs/manual-user/input_file.md
ProjectDocs/manual-user/conventions.md
ProjectDocs/manual-user/glossary.md
ProjectDocs/manual-user/tutorial_elastic_block.md
ProjectDocs/manual-user/fig/*
ProjectDocs/manual-user/element_3d.md
ProjectDocs/manual-user/bounda_dof.md
ProjectDocs/manual-user/check_data.md
ProjectDocs/manual-user/check_element_node.md
ProjectDocs/manual-user/check_element_shape.md
ProjectDocs/manual-user/check_error.md
ProjectDocs/manual-user/check_memory.md
ProjectDocs/manual-user/check_memory_usage.md
ProjectDocs/manual-user/check_nan.md
ProjectDocs/manual-user/check_solver.md
ProjectDocs/manual-user/check_target.md
ProjectDocs/manual-user/check_used.md
ProjectDocs/manual-user/check_warning.md
ProjectDocs/manual-user/force_point.md
ProjectDocs/manual-user/input_abaqus.md
ProjectDocs/manual-user/input_feflow_mesh.md
ProjectDocs/manual-user/input_gmsh.md
ProjectDocs/manual-user/post_point_move.md
odd/factory/w9-team-a.md

## Gate commands

    python3 scripts/docs/check_pages.py --strict --architecture ProjectDocs/manual-user/introduction.md ProjectDocs/manual-user/input_file.md ProjectDocs/manual-user/conventions.md ProjectDocs/manual-user/glossary.md ProjectDocs/manual-user/tutorial_elastic_block.md
    python3 scripts/docs/check_pages.py --strict ProjectDocs/manual-user/element_3d.md ProjectDocs/manual-user/bounda_dof.md ProjectDocs/manual-user/check_data.md ProjectDocs/manual-user/check_element_node.md ProjectDocs/manual-user/check_element_shape.md ProjectDocs/manual-user/check_error.md ProjectDocs/manual-user/check_memory.md ProjectDocs/manual-user/check_memory_usage.md ProjectDocs/manual-user/check_nan.md ProjectDocs/manual-user/check_solver.md ProjectDocs/manual-user/check_target.md ProjectDocs/manual-user/check_used.md ProjectDocs/manual-user/check_warning.md ProjectDocs/manual-user/force_point.md ProjectDocs/manual-user/input_abaqus.md ProjectDocs/manual-user/input_feflow_mesh.md ProjectDocs/manual-user/input_gmsh.md ProjectDocs/manual-user/post_point_move.md
    python3 scripts/docs/run_examples.py ProjectDocs/manual-user/input_file.md ProjectDocs/manual-user/tutorial_elastic_block.md ProjectDocs/manual-user/element_3d.md ProjectDocs/manual-user/bounda_dof.md ProjectDocs/manual-user/check_data.md ProjectDocs/manual-user/check_element_node.md ProjectDocs/manual-user/check_element_shape.md ProjectDocs/manual-user/check_error.md ProjectDocs/manual-user/check_memory.md ProjectDocs/manual-user/check_memory_usage.md ProjectDocs/manual-user/check_nan.md ProjectDocs/manual-user/check_solver.md ProjectDocs/manual-user/check_target.md ProjectDocs/manual-user/check_used.md ProjectDocs/manual-user/check_warning.md ProjectDocs/manual-user/force_point.md ProjectDocs/manual-user/input_abaqus.md ProjectDocs/manual-user/input_feflow_mesh.md ProjectDocs/manual-user/input_gmsh.md ProjectDocs/manual-user/post_point_move.md
    python3 -c "import re,os;d='ProjectDocs/manual-user';r=open(d+'/README.md').read();L=re.findall(r'\]\(([\w\-]+)\.md\)',r);P={f[:-3] for f in os.listdir(d) if f.endswith('.md') and f!='README.md'};dup={x for x in L if L.count(x)>1};miss=P-set(L);print('dup',sorted(dup),'missing',sorted(miss));assert not dup and not miss"

## Acceptance criteria

- WA1: the five entry pages exist, follow the style guide, and every input they show runs.
- WA2: the README is ordered by topic, starts with the entry pages, and lists every page exactly once.
- WA3: the 18 pages follow the user template, their examples run, and every keyword they use exists.
- WA4: the node-numbering figure matches the suite inputs, and each figure has its source committed.
- WA5: no file outside the allowed surfaces changes, and the docs gate passes.

## Log

- coder 2026-12-23 23:38 commit 79ade768: Progress checkpoint. Added the five entry pages and both
  SVG/PDF figure pairs with their Python source. Ran the five-page architecture check (0 errors), the two entry
  examples (both rc=0), and two consecutive figure generations (byte-identical outputs). The commit is large in
  line count mostly because it contains generated SVG paths; later slices are separated by page family. The 18
  rewritten pages and topic index are checked and await their own commits.
  STATUS: done
- coder 2026-12-23 23:38 commit fb8fe9eb: Completed the D6 coder unit. Work commits:
  `79ade768` entry pages and figures, `c6fc01cb` solid/boundary syntax, `5423711c` mesh/data checks,
  `2db0aa2b` memory/solver checks, `a64d3281` diagnostic checks, `1be7cab6` point load/tracking,
  `20fb638f` mesh importers, and `fb8fe9eb` topic index. Evidence run by this coder:
  `check_pages.py --strict --architecture` on the five entry pages: 5 checked, 0 errors;
  `check_pages.py --strict` on the 18 rewritten pages: 18 checked, 0 errors;
  `check_pages.py --strict README.md`: 1 checked, 0 errors;
  `run_examples.py` on the 20 documented inputs: 20 run, 0 failed (every block rc=0);
  README coverage command: `dup [] missing []` over 536 page links;
  all example record names checked against the registered records;
  two consecutive figure generations: byte-identical SVG and PDF outputs;
  `git diff --check`: clean; changed-path audit: no path outside the allowed surfaces, no C/C++ or build files.
  Tester focus: independently check the source-sensitive FEFLOW eight-node to `quad9` mapping and the documented
  Abaqus eight-node card limitation; the three importer examples intentionally use `-no` because the example
  runner supplies no external mesh file. Review the tensor-order figures against the suite and the one-line
  descriptions in the regenerated index. No factory docs gate was run by the coder and no gate report exists
  in this Log yet; the orchestrator must run it and append its report path.
  STATUS: done
- coder 2026-12-23 23:39 commit db28e31a: Follow-up cleanup after reviewing the complete committed diff: stripped
  Matplotlib's trailing spaces from both generated SVG files in `generate_entry_figures.py`, regenerated the figures,
  and verified two byte-identical generations again. `git diff --check 43de21e5..HEAD` is clean; no SVG line has
  trailing whitespace. This commit is added to the work-unit slices listed above.
  STATUS: done
- orchestrator 2026-12-23 23:40: reviewed the coder commits (11, 30 files). Docs gate `w9-team-a-q1` on `320da346`: PASS (report ~/dev/tochnog-factory/reports/w9-team-a-q1.txt; pages 25 checked 0 errors, 20 examples run 0 failed, README covers every page once). Tester launched.
  STATUS: done
- tester 2026-12-23 23:52 commit 7adc8b24: Reviewed the coder's unit (11 commits, 30 files, base
  43de21e5) against the source, the style guide and the suite; the findings below are fixed in
  7adc8b24. Checks I ran myself, all on the committed work: `check_pages.py --strict --architecture`
  on the 5 entry pages (5 checked, 0 errors); `check_pages.py --strict` on the 18 rewritten pages
  (18 checked, 0 errors) and on README.md (1 checked, 0 errors); `run_examples.py` on the 20
  documented inputs (20 run, 0 failed); the README coverage command (536 links, 536 pages,
  dup [] missing []); the changed-path audit against "## Allowed edit surfaces" (no path outside
  it, no code, makefile or test input changed); the figure regeneration in
  `~/dev/tochnog-factory/scratch/w9-team-a/figtest` (md5 of the generated SVG and PDF identical to
  the committed ones); and one run of every example with the reference binary to check the output
  the pages describe (`check_data: no missing required data items.`, `Check_used: all data items
  from data file were used.`, `Peak memory usage: 0.00931931 GB.`, the distorted-shape warning,
  `Solving using Lapack Band Solver ...`, the `Note in calculation with data file ...` line of
  `tn.log`, `node_dof_9_disy.his` with a negative `-disy`, the `-disx` = 0.001 of node 2 in the
  minimal input, and the `.flavia.msh` / `.flavia.res` files). Every code-font word of the 18
  pages and of the 5 entry pages was checked against `db_records.cc` and the initialization
  keywords of `input.cc`: all exist (`materi_elasti_young` is cited in `input_file.md` as a name
  that does not exist, and `no_index` as a record-table property, both correct). Verdicts: WA1
  PASS, WA2 PASS, WA3 PASS, WA4 PASS, WA5 PASS.
  Fixes (7adc8b24): the fragments of the entry pages use plain fences, as the style guide asks for
  a fragment without a language (the manual has 1860 plain fences and no `text` fence before);
  `input_feflow_mesh.md` now documents the eight-node `-quad9` limitation that `input_abaqus.md`
  already documented (`input_feflow_read()` in `input.cc` writes eight node numbers for a
  `-quad9`); the `-prism6` difference names its `DIVERGENCES-PROFESSIONAL.md` row; the peak-memory
  line shows the unrounded value; the introduction names the input base name as the base name of
  the output files.
  Evidence behind WA4: the figure shows the GNU's tensor order (x fastest), which is the order of
  `pol()` in `polynom.cc` (`interpolation_polynomial()` and the `inol` order), of the side tables
  (`post_fee_border_quad4` in `post.cc`, `border_nodes_quad4` in `area.cc`,
  `msf_border_nodes_quad4` in `calcul_force.cc`), of the macro generator (`macro.cc`) and of the
  suite: 889 of the 942 suite files with a 2D quad4 use it, and
  `validation-suite/test-2014/iface_3d.dat` uses it for the hex8. The 43 remaining legacy files
  (for example `validation-suite/test-2014/bt_factor.dat`) number their quad4 nodes
  counter-clockwise, which the GNU shape functions fold into a twisted element (its
  `element_intpnt_coord` puts the integration points at (0.333, 0.211) and the same mesh with the
  tensor numbering gives another result, 20 instead of the target 34.641); those baselines are the
  GNU's own values, not a documentation defect, but worth a look by the owner. The gate report in
  this Log (`w9-team-a-q1.txt`) covers commit 320da346, before 7adc8b24, so the orchestrator must
  run a new full docs gate on the new HEAD. No suite test was added: the wave 9 override forbids
  changes to test inputs and to `scripts/build_safe.sh`, and `scripts/docs/run_examples.py`, the
  documentation test of this wave, is outside the allowed edit surfaces.
  STATUS: done
- orchestrator 2026-12-23 23:49: tester PASS (WA1-WA5). Final docs gate `w9-team-a-f1` on `d6245907`: PASS (report ~/dev/tochnog-factory/reports/w9-team-a-f1.txt). Merged into port/integration. Open for the owner: the tester found 43 legacy suite inputs (e.g. `test-2014/bt_factor.dat`) that number quad4 nodes counter-clockwise, which the GNU shape functions treat as a twisted element.
  STATUS: done
