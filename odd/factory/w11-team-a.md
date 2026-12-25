# Wave 11, team A: keyword reference rewrite, Input and meshes

Branch `port/w11-team-a`, based on `port/integration`. Rules: `odd/factory/RULES.md` with the overrides below.
Spec: `odd/tasks/docs-audit-gnu-style.md` S1 and D11 (per-page rewrite of the keyword reference).

## Documentation overrides (wave 11)

This wave writes documentation only. These overrides replace the code rules of `odd/factory/RULES.md`; every
other rule there applies (surfaces, git, scratch, log protocol, STATUS line).

- Never change a `.cc`, `.h`, makefile, test input or `scripts/build_safe.sh`. The docs gate fails on any of them.
- Follow `ProjectDocs/style/documentation-style.md` for every page; it is the contract this wave enforces.
- Every claim about the program must be checked against the source in this worktree (grep, or the codegraph
  index): the record definition in `db_records.cc` (length, value types, index use), the routines that read
  the record, and every default value. Name files and functions, never line numbers. Where the current page,
  the GNU manual or the Professional manual disagree with the code, the code wins; describe what the code does
  and report the disagreement in your Log.
- Sources:
  - the GNU manual, `external-downloads/professional/Tochnog-Manual-3.0-2014.pdf` in the main checkout
    `/mnt/nas/Dropbox/Universidad/Desarrollo/tochnog/tochnog` (Dennis Roddeman, GNU GPL, as the program). Its
    text may be adapted when it is still true for this program.
  - the Professional manual is proprietary: use it only to know which topics exist. Never copy or closely
    paraphrase its sentences. Many current pages do, and this wave removes that text: write each description
    in your own words from the code. `python3 scripts/docs/check_pro_overlap.py <page.md>` must report 0 shared
    runs for every page you deliver (it reads `~/dev/tochnog-factory/ref/UserManual-professional.txt`).
  - extract PDF text with `pdftotext -layout -f <first> -l <last> <pdf> -` into your scratch directory only.
- A reference Tochnog binary built from `port/integration` is at `~/dev/tochnog-factory/bin/tochnog`. Run every
  example with `python3 scripts/docs/run_examples.py <page.md>` (memory limit and 120 s timeout). Never build
  Tochnog.
- Write in English, in the plain technical register of the GNU manuals: short sentences, defined terms, no
  marketing language.

## Unit

Rewrite each keyword reference page listed under "Allowed edit surfaces" (one page per record, file name
unchanged). For every page:
1. Use the canonical user headings of the style guide, in their order: `## Description`, `## Syntax`,
   `## Parameters`, `## Example`, then the optional `## Output` and `## Notes`, then
   `## Differences with the Professional version`, then the optional `## See also` and `## History`. No other
   `##` heading; merge or rename the current sections into these. Translate any Spanish text.
2. Description: what the record does and when a user needs it, checked against the code.
3. Syntax and Parameters: the exact input form, every value with its type, unit or range, and default, as
   `db_records.cc` and the reading routines define them.
4. Example: one minimal complete input in a ```` ```tochnog ```` block that runs with `run_examples.py`
   (shorten it until it runs within the limit). Keep a working example from the current page when it is still
   correct.
5. Differences with the Professional version: the known differences, each linked to its row in
   `ProjectDocs/DIVERGENCES-PROFESSIONAL.md`, or "None known."
6. Development history (dates, `C<nnn>` ids, sprint or wave names, commit hashes, task ids) moves to the final
   `## History` section, kept short, or is dropped when it says nothing a user needs.
7. Link only to pages that exist. A record you mention without a page stays in code font.
Commit in slices of about ten pages, and run the three gate commands on each slice before you commit it.
Do not edit `ProjectDocs/manual-user/README.md`, the book chapters or the developer pages: report problems in
them in your Log for the orchestrator.

## Shared pattern (wave 11)

Eight teams rewrite the 531 keyword reference pages of `ProjectDocs/manual-user/`, split by the topics of
`ProjectDocs/manual-user/README.md`. Each team edits only its own pages. Wave 12 does the developer pages.

## Allowed edit surfaces

ProjectDocs/manual-user/control_mesh_change_element_group.md
ProjectDocs/manual-user/control_mesh_convert.md
ProjectDocs/manual-user/control_mesh_convert_quad9_quad6.md
ProjectDocs/manual-user/control_mesh_convert_tria6_tria3.md
ProjectDocs/manual-user/control_mesh_copy.md
ProjectDocs/manual-user/control_mesh_cut_geometry.md
ProjectDocs/manual-user/control_mesh_delete_element.md
ProjectDocs/manual-user/control_mesh_delete_geometry_stop.md
ProjectDocs/manual-user/control_mesh_duplicate_element_group.md
ProjectDocs/manual-user/control_mesh_element_group_apply.md
ProjectDocs/manual-user/control_mesh_extrude.md
ProjectDocs/manual-user/control_mesh_extrude_element.md
ProjectDocs/manual-user/control_mesh_generate_interface.md
ProjectDocs/manual-user/control_mesh_generate_truss.md
ProjectDocs/manual-user/control_mesh_generate_truss_beam.md
ProjectDocs/manual-user/control_mesh_gid_batch.md
ProjectDocs/manual-user/control_mesh_keep_element.md
ProjectDocs/manual-user/control_mesh_keep_element_group.md
ProjectDocs/manual-user/control_mesh_keep_node.md
ProjectDocs/manual-user/control_mesh_macro.md
ProjectDocs/manual-user/control_mesh_macro_concentrate.md
ProjectDocs/manual-user/control_mesh_map.md
ProjectDocs/manual-user/control_mesh_merge_geometry.md
ProjectDocs/manual-user/control_mesh_mirror.md
ProjectDocs/manual-user/control_mesh_move.md
ProjectDocs/manual-user/control_mesh_once_per_control.md
ProjectDocs/manual-user/control_mesh_remove.md
ProjectDocs/manual-user/control_mesh_remove_really.md
ProjectDocs/manual-user/control_mesh_renumber_offsets.md
ProjectDocs/manual-user/control_mesh_rotate.md
ProjectDocs/manual-user/control_mesh_rotate_angle.md
ProjectDocs/manual-user/control_mesh_split.md
ProjectDocs/manual-user/control_mesh_switch.md
ProjectDocs/manual-user/control_mesh_truss_distribute_mpc.md
ProjectDocs/manual-user/geometry_element_group.md
ProjectDocs/manual-user/geometry_element_group_method.md
ProjectDocs/manual-user/geometry_factor.md
ProjectDocs/manual-user/geometry_list.md
ProjectDocs/manual-user/geometry_moving.md
ProjectDocs/manual-user/geometry_node_type.md
ProjectDocs/manual-user/geometry_options_2026.md
ProjectDocs/manual-user/include.md
ProjectDocs/manual-user/input_abaqus.md
ProjectDocs/manual-user/input_feflow_mesh.md
ProjectDocs/manual-user/input_gmsh.md
ProjectDocs/manual-user/input_word_length.md
ProjectDocs/manual-user/mesh_activate_gravity_time.md
ProjectDocs/manual-user/mesh_boundary.md
ProjectDocs/manual-user/mesh_correct.md
ProjectDocs/manual-user/mesh_element_group_apply.md
ProjectDocs/manual-user/mesh_gid.md
ProjectDocs/manual-user/mesh_interface_triangle.md
ProjectDocs/manual-user/mrange.md
ProjectDocs/manual-user/mstring.md
ProjectDocs/manual-user/node_bounded_index.md
ProjectDocs/manual-user/node_dof_family.md
ProjectDocs/manual-user/node_geometry_present.md
ProjectDocs/manual-user/node_lhside.md
ProjectDocs/manual-user/node_mesh.md
ProjectDocs/manual-user/node_rhside.md
ProjectDocs/manual-user/ranges.md
ProjectDocs/manual-user/start_if_not.md
odd/factory/w11-team-a.md

## Gate commands

    python3 scripts/docs/check_pages.py --strict ProjectDocs/manual-user/control_mesh_change_element_group.md ProjectDocs/manual-user/control_mesh_convert.md ProjectDocs/manual-user/control_mesh_convert_quad9_quad6.md ProjectDocs/manual-user/control_mesh_convert_tria6_tria3.md ProjectDocs/manual-user/control_mesh_copy.md ProjectDocs/manual-user/control_mesh_cut_geometry.md ProjectDocs/manual-user/control_mesh_delete_element.md ProjectDocs/manual-user/control_mesh_delete_geometry_stop.md ProjectDocs/manual-user/control_mesh_duplicate_element_group.md ProjectDocs/manual-user/control_mesh_element_group_apply.md ProjectDocs/manual-user/control_mesh_extrude.md ProjectDocs/manual-user/control_mesh_extrude_element.md ProjectDocs/manual-user/control_mesh_generate_interface.md ProjectDocs/manual-user/control_mesh_generate_truss.md ProjectDocs/manual-user/control_mesh_generate_truss_beam.md ProjectDocs/manual-user/control_mesh_gid_batch.md ProjectDocs/manual-user/control_mesh_keep_element.md ProjectDocs/manual-user/control_mesh_keep_element_group.md ProjectDocs/manual-user/control_mesh_keep_node.md ProjectDocs/manual-user/control_mesh_macro.md ProjectDocs/manual-user/control_mesh_macro_concentrate.md ProjectDocs/manual-user/control_mesh_map.md ProjectDocs/manual-user/control_mesh_merge_geometry.md ProjectDocs/manual-user/control_mesh_mirror.md ProjectDocs/manual-user/control_mesh_move.md ProjectDocs/manual-user/control_mesh_once_per_control.md ProjectDocs/manual-user/control_mesh_remove.md ProjectDocs/manual-user/control_mesh_remove_really.md ProjectDocs/manual-user/control_mesh_renumber_offsets.md ProjectDocs/manual-user/control_mesh_rotate.md ProjectDocs/manual-user/control_mesh_rotate_angle.md ProjectDocs/manual-user/control_mesh_split.md ProjectDocs/manual-user/control_mesh_switch.md ProjectDocs/manual-user/control_mesh_truss_distribute_mpc.md ProjectDocs/manual-user/geometry_element_group.md ProjectDocs/manual-user/geometry_element_group_method.md ProjectDocs/manual-user/geometry_factor.md ProjectDocs/manual-user/geometry_list.md ProjectDocs/manual-user/geometry_moving.md ProjectDocs/manual-user/geometry_node_type.md ProjectDocs/manual-user/geometry_options_2026.md ProjectDocs/manual-user/include.md ProjectDocs/manual-user/input_abaqus.md ProjectDocs/manual-user/input_feflow_mesh.md ProjectDocs/manual-user/input_gmsh.md ProjectDocs/manual-user/input_word_length.md ProjectDocs/manual-user/mesh_activate_gravity_time.md ProjectDocs/manual-user/mesh_boundary.md ProjectDocs/manual-user/mesh_correct.md ProjectDocs/manual-user/mesh_element_group_apply.md ProjectDocs/manual-user/mesh_gid.md ProjectDocs/manual-user/mesh_interface_triangle.md ProjectDocs/manual-user/mrange.md ProjectDocs/manual-user/mstring.md ProjectDocs/manual-user/node_bounded_index.md ProjectDocs/manual-user/node_dof_family.md ProjectDocs/manual-user/node_geometry_present.md ProjectDocs/manual-user/node_lhside.md ProjectDocs/manual-user/node_mesh.md ProjectDocs/manual-user/node_rhside.md ProjectDocs/manual-user/ranges.md ProjectDocs/manual-user/start_if_not.md
    python3 scripts/docs/run_examples.py ProjectDocs/manual-user/control_mesh_change_element_group.md ProjectDocs/manual-user/control_mesh_convert.md ProjectDocs/manual-user/control_mesh_convert_quad9_quad6.md ProjectDocs/manual-user/control_mesh_convert_tria6_tria3.md ProjectDocs/manual-user/control_mesh_copy.md ProjectDocs/manual-user/control_mesh_cut_geometry.md ProjectDocs/manual-user/control_mesh_delete_element.md ProjectDocs/manual-user/control_mesh_delete_geometry_stop.md ProjectDocs/manual-user/control_mesh_duplicate_element_group.md ProjectDocs/manual-user/control_mesh_element_group_apply.md ProjectDocs/manual-user/control_mesh_extrude.md ProjectDocs/manual-user/control_mesh_extrude_element.md ProjectDocs/manual-user/control_mesh_generate_interface.md ProjectDocs/manual-user/control_mesh_generate_truss.md ProjectDocs/manual-user/control_mesh_generate_truss_beam.md ProjectDocs/manual-user/control_mesh_gid_batch.md ProjectDocs/manual-user/control_mesh_keep_element.md ProjectDocs/manual-user/control_mesh_keep_element_group.md ProjectDocs/manual-user/control_mesh_keep_node.md ProjectDocs/manual-user/control_mesh_macro.md ProjectDocs/manual-user/control_mesh_macro_concentrate.md ProjectDocs/manual-user/control_mesh_map.md ProjectDocs/manual-user/control_mesh_merge_geometry.md ProjectDocs/manual-user/control_mesh_mirror.md ProjectDocs/manual-user/control_mesh_move.md ProjectDocs/manual-user/control_mesh_once_per_control.md ProjectDocs/manual-user/control_mesh_remove.md ProjectDocs/manual-user/control_mesh_remove_really.md ProjectDocs/manual-user/control_mesh_renumber_offsets.md ProjectDocs/manual-user/control_mesh_rotate.md ProjectDocs/manual-user/control_mesh_rotate_angle.md ProjectDocs/manual-user/control_mesh_split.md ProjectDocs/manual-user/control_mesh_switch.md ProjectDocs/manual-user/control_mesh_truss_distribute_mpc.md ProjectDocs/manual-user/geometry_element_group.md ProjectDocs/manual-user/geometry_element_group_method.md ProjectDocs/manual-user/geometry_factor.md ProjectDocs/manual-user/geometry_list.md ProjectDocs/manual-user/geometry_moving.md ProjectDocs/manual-user/geometry_node_type.md ProjectDocs/manual-user/geometry_options_2026.md ProjectDocs/manual-user/include.md ProjectDocs/manual-user/input_abaqus.md ProjectDocs/manual-user/input_feflow_mesh.md ProjectDocs/manual-user/input_gmsh.md ProjectDocs/manual-user/input_word_length.md ProjectDocs/manual-user/mesh_activate_gravity_time.md ProjectDocs/manual-user/mesh_boundary.md ProjectDocs/manual-user/mesh_correct.md ProjectDocs/manual-user/mesh_element_group_apply.md ProjectDocs/manual-user/mesh_gid.md ProjectDocs/manual-user/mesh_interface_triangle.md ProjectDocs/manual-user/mrange.md ProjectDocs/manual-user/mstring.md ProjectDocs/manual-user/node_bounded_index.md ProjectDocs/manual-user/node_dof_family.md ProjectDocs/manual-user/node_geometry_present.md ProjectDocs/manual-user/node_lhside.md ProjectDocs/manual-user/node_mesh.md ProjectDocs/manual-user/node_rhside.md ProjectDocs/manual-user/ranges.md ProjectDocs/manual-user/start_if_not.md
    python3 scripts/docs/check_pro_overlap.py ProjectDocs/manual-user/control_mesh_change_element_group.md ProjectDocs/manual-user/control_mesh_convert.md ProjectDocs/manual-user/control_mesh_convert_quad9_quad6.md ProjectDocs/manual-user/control_mesh_convert_tria6_tria3.md ProjectDocs/manual-user/control_mesh_copy.md ProjectDocs/manual-user/control_mesh_cut_geometry.md ProjectDocs/manual-user/control_mesh_delete_element.md ProjectDocs/manual-user/control_mesh_delete_geometry_stop.md ProjectDocs/manual-user/control_mesh_duplicate_element_group.md ProjectDocs/manual-user/control_mesh_element_group_apply.md ProjectDocs/manual-user/control_mesh_extrude.md ProjectDocs/manual-user/control_mesh_extrude_element.md ProjectDocs/manual-user/control_mesh_generate_interface.md ProjectDocs/manual-user/control_mesh_generate_truss.md ProjectDocs/manual-user/control_mesh_generate_truss_beam.md ProjectDocs/manual-user/control_mesh_gid_batch.md ProjectDocs/manual-user/control_mesh_keep_element.md ProjectDocs/manual-user/control_mesh_keep_element_group.md ProjectDocs/manual-user/control_mesh_keep_node.md ProjectDocs/manual-user/control_mesh_macro.md ProjectDocs/manual-user/control_mesh_macro_concentrate.md ProjectDocs/manual-user/control_mesh_map.md ProjectDocs/manual-user/control_mesh_merge_geometry.md ProjectDocs/manual-user/control_mesh_mirror.md ProjectDocs/manual-user/control_mesh_move.md ProjectDocs/manual-user/control_mesh_once_per_control.md ProjectDocs/manual-user/control_mesh_remove.md ProjectDocs/manual-user/control_mesh_remove_really.md ProjectDocs/manual-user/control_mesh_renumber_offsets.md ProjectDocs/manual-user/control_mesh_rotate.md ProjectDocs/manual-user/control_mesh_rotate_angle.md ProjectDocs/manual-user/control_mesh_split.md ProjectDocs/manual-user/control_mesh_switch.md ProjectDocs/manual-user/control_mesh_truss_distribute_mpc.md ProjectDocs/manual-user/geometry_element_group.md ProjectDocs/manual-user/geometry_element_group_method.md ProjectDocs/manual-user/geometry_factor.md ProjectDocs/manual-user/geometry_list.md ProjectDocs/manual-user/geometry_moving.md ProjectDocs/manual-user/geometry_node_type.md ProjectDocs/manual-user/geometry_options_2026.md ProjectDocs/manual-user/include.md ProjectDocs/manual-user/input_abaqus.md ProjectDocs/manual-user/input_feflow_mesh.md ProjectDocs/manual-user/input_gmsh.md ProjectDocs/manual-user/input_word_length.md ProjectDocs/manual-user/mesh_activate_gravity_time.md ProjectDocs/manual-user/mesh_boundary.md ProjectDocs/manual-user/mesh_correct.md ProjectDocs/manual-user/mesh_element_group_apply.md ProjectDocs/manual-user/mesh_gid.md ProjectDocs/manual-user/mesh_interface_triangle.md ProjectDocs/manual-user/mrange.md ProjectDocs/manual-user/mstring.md ProjectDocs/manual-user/node_bounded_index.md ProjectDocs/manual-user/node_dof_family.md ProjectDocs/manual-user/node_geometry_present.md ProjectDocs/manual-user/node_lhside.md ProjectDocs/manual-user/node_mesh.md ProjectDocs/manual-user/node_rhside.md ProjectDocs/manual-user/ranges.md ProjectDocs/manual-user/start_if_not.md

## Acceptance criteria

- WA1: every listed page has only the canonical headings in order, in English, with no development history
  outside `## History`; `check_pages.py --strict` reports 0 errors.
- WA2: every page's description, syntax, parameters and defaults match `db_records.cc` and the reading
  routines, which the page names.
- WA3: every page has an example that runs (`run_examples.py` 0 failures).
- WA4: `check_pro_overlap.py` reports 0 shared runs on every listed page.
- WA5: no file outside the allowed surfaces changes, and the docs gate passes.

## Log

- coder 2026-12-25 18:41 commit 6aa5461b: Rewrote pages 1-10 against `db_records.cc` and the mesh routines. Slice checks passed: strict pages 10/10 with 0 errors, examples 10/10, Professional overlap 0/10. Unit work continues.
- coder 2026-12-25 18:43 commit 536ca911: Rewrote pages 11-20, including the truss-beam alias and all macro forms. Slice checks passed: strict pages 10/10 with 0 errors, examples 10/10, Professional overlap 0/10. Unit work continues.
- coder 2026-12-25 18:51 commit 448db05b: Delegated pages 21-30, reviewed the diff, corrected titles and direct divergence links, and reran all slice checks: strict pages 10/10 with 0 errors, examples 10/10, Professional overlap 0/10. `control_mesh_macro_concentrate` has no reader and is marked partial; its missing divergence-tracker row is outside the allowed surfaces. The worker reported helper scratch under `/tmp`; it was left untouched because deletion outside the allowed surfaces is forbidden. Unit work continues.
- coder 2026-12-25 19:01 commit b51df4eb: Delegated pages 31-40, reviewed the source claims, corrected the caller-dependent `geometry_node_type` default and the separate `control_geometry_moving` index, and reran all slice checks: strict pages 10/10 with 0 errors, examples 10/10, Professional overlap 0/10. Source findings for the orchestrator: quadrilateral `geometry_factor` expects four values although its record holds at most three; planar-only `control_mesh_rotate_angle` and the identical `-any`/`-only` geometry-group methods have no tracker rows. The developer pages for `geometry_factor`, `control_mesh_switch`, and `control_mesh_rotate_angle` remain stale for wave 12. Unit work continues.
- coder 2026-12-25 19:12 commit 6b1047bb: Delegated pages 41-50, reviewed the diff, corrected the no-timestep scope of `control_mesh_element_group_apply`, and reran all slice checks: strict pages 10/10 with 0 errors, examples 10/10, Professional overlap 0/10. Tracker mismatches for the orchestrator: `input_abaqus_mesh`, `mesh_activate_gravity_time_strain_settlement`, and `control_mesh_activate_gravity_apply` are registered but have no reader; the pages are marked partial. `mesh_activate_gravity_vertical()` also uses vertical index 1 whenever `ndim != 3`, which needs a code review for 1D. Developer pages in this slice remain for wave 12. Unit work continues.
- coder 2026-12-25 19:24 commit 2afdba69: Completed pages 51-62 and the 62-page unit. Work commits: 6aa5461b, 536ca911, 448db05b, b51df4eb, 6b1047bb, 2afdba69. Final checks run by this coder: strict pages 62/62 with 0 errors; examples 62 run, 0 failed; Professional overlap 0/62; structural readback confirmed canonical heading order, one complete example per page, valid divergence links, and only the 62 assigned pages plus this team file changed. Tester: focus on the source-heavy `control_mesh_map`, `control_mesh_rotate`, `geometry_moving`, `mesh_gid`, and `mesh_interface_triangle` pages. Import examples use `-no` because the example runner supplies no companion files. Additional untracked items for the orchestrator: 3D `mesh_gid` circles, `mesh_interface_triangle` scope limits, `node_mesh` non-continuum limitations, the stale BACKLOG C95 text, and the developer `start_if_not` terminator description. The last worker reported one `/tmp` mktemp leak, left untouched under the deletion rule. The orchestrator docs gate remains pending for WA5.
  STATUS: done
- 2026-12-25 19:35 (orchestrator): coder r1 reviewed (62 of 62 pages). Docs gate w11-team-a-q1: GATE PASS (strict 0 errors, 62 examples 0 failed, pro-overlap 0). Report ~/dev/tochnog-factory/reports/w11-team-a-q1.txt. Tester round 1 launched.
- tester 2026-12-25 19:43 commit 71e67589: Reviewed the coder's diff (bcc86f43..7de30b4d, 62 pages) against `db_records.cc`, the reading routines and the style guide, and fixed 17 factual defects in 17 pages. Verdicts per acceptance criterion, from my own checks (I ran the three gate commands, not the gate scripts) and from the gate report the orchestrator named in the Log, `~/dev/tochnog-factory/reports/w11-team-a-q1.txt` (GATE PASS, commit 7de30b4d):
  - WA1 PASS: `check_pages.py --strict` on the 62 pages reports 0 errors (my run and the gate report); my own structural check adds the heading order, the presence of Description/Syntax/Parameters/Example/Differences and the `**Status:**` line on all 62 pages (0 issues); all pages are in English; no development history outside `## History`.
  - WA2 FAIL, now fixed in 71e67589: the descriptions, syntaxes, parameter counts, types, ranges and defaults did not always match the code. The 17 corrections: `control_mesh_change_element_group` (an element without an `element_group` record stops the run with `Error detected for data item : element_group`, confirmed by running the reference binary), `control_mesh_cut_geometry` (only `-quad6` interface elements are rejected), `control_mesh_delete_geometry_stop` (the threshold is `EPS_ELEMENT_DELETE_FACTOR` = 1.e-6, and a factor at or below it removes the element), `control_mesh_duplicate_element_group` (the integration-point state is not copied), `control_mesh_extrude` (the 3D requirement is not checked by the program, confirmed by running the reference binary in 2D: `Length too small of : node`; the old-group list of the contact springs needs more than one new group), `control_mesh_generate_truss` (every pair of nodes is connected once), `control_mesh_gid_batch` (the batch file is removed after a successful run), `control_mesh_merge_geometry` (the geometry test uses `node_start_refined`), `control_mesh_once_per_control` (the first-step flag is cleared before the one-shot operations), `input_abaqus` (`input_abaqus_mesh` is an ordinary record), `input_abaqus` + `input_feflow_mesh` + `input_word_length` (a line of 100 characters ends the read loop, it is not split), `mesh_interface_triangle` (the coordinate record holds at most 190 values, 21 triangles), `node_dof_family` (the import code is `input_control_input()`; `node_dof_previous_step` is accepted by the reader), `node_lhside` (the stress count is assembled in the element loop), `node_mesh` (the reader is `convect_intpnt_state()` in `map.cc`, not `control_mesh_map`), `node_rhside` (`node_rhside_previous` is read by `bounda_time_until_force` only).
  - WA3 PASS: `run_examples.py` on the 62 pages: 62 run, 0 failed (my run and the gate report).
  - WA4 PASS: `check_pro_overlap.py` on the 62 pages: 0 pages with shared prose (my run and the gate report). Every divergence link of the 62 pages points to a row id that exists in `ProjectDocs/DIVERGENCES-PROFESSIONAL.md`.
  - WA5 PASS: `git diff --name-only bcc86f43..HEAD` lists exactly the 62 assigned pages plus this team file, all `.md`; the orchestrator gate `w11-team-a-q1` reports GATE PASS with 63 changed files.
  After the fixes I reran the three gate commands on the 62 pages: strict 0 errors, examples 62 run and 0 failed, Professional overlap 0, heading order 0 issues; `md2texi.py` converts the 573 user pages with the same 2 warnings as before, both in pages outside this unit. No test was added: the wave override forbids changes to test inputs and to `scripts/build_safe.sh`, and the unit is documentation only, so the three gate commands are its test.
  Notes for the orchestrator: the divergence links use a fragment (`...DIVERGENCES-PROFESSIONAL.md#row-id`) but that file holds its ids in table rows, so no anchor exists for them in a Markdown viewer (the row id is written next to the link, so the row is still found); adding heading anchors there is outside this unit. The `mesh_activate_gravity_vertical()` reading of index 1 in a one-dimensional model that the coder already reported is still open in the code. The developer pages of `geometry_factor`, `control_mesh_switch` and `control_mesh_rotate_angle` remain stale for wave 12. The `/tmp` mktemp leak the coder reported was left untouched.
  STATUS: done
- 2026-12-25 19:55 (orchestrator): tester r1 PASS WA1-WA5, 17 pages corrected. Docs gate w11-team-a-f1: GATE PASS (/home/jtorreci/dev/tochnog-factory/reports/w11-team-a-f1.txt). Merged into port/integration. Open: mesh_activate_gravity_vertical() reads index 1 in a one-dimensional model; DIVERGENCES row ids have no Markdown anchors.
