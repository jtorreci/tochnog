# Wave 11, team H: keyword reference rewrite, Output and post-processing, second half

Branch `port/w11-team-h`, based on `port/integration`. Rules: `odd/factory/RULES.md` with the overrides below.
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

ProjectDocs/manual-user/control_print_vtk_node_type.md
ProjectDocs/manual-user/control_print_vtk_other.md
ProjectDocs/manual-user/control_zip.md
ProjectDocs/manual-user/post_apply.md
ProjectDocs/manual-user/post_calcul_absolute.md
ProjectDocs/manual-user/post_calcul_apparent_total.md
ProjectDocs/manual-user/post_calcul_k0.md
ProjectDocs/manual-user/post_calcul_label.md
ProjectDocs/manual-user/post_calcul_limit.md
ProjectDocs/manual-user/post_calcul_materi_stress_force.md
ProjectDocs/manual-user/post_calcul_materi_stress_force_average.md
ProjectDocs/manual-user/post_calcul_materi_stress_force_direction_exclude.md
ProjectDocs/manual-user/post_calcul_materi_stress_force_direction_exclude_epsilon.md
ProjectDocs/manual-user/post_calcul_materi_stress_force_direction_include.md
ProjectDocs/manual-user/post_calcul_materi_stress_force_direction_include_epsilon.md
ProjectDocs/manual-user/post_calcul_materi_stress_force_element_group.md
ProjectDocs/manual-user/post_calcul_materi_stress_force_outer.md
ProjectDocs/manual-user/post_calcul_materi_stress_force_plot_switch.md
ProjectDocs/manual-user/post_calcul_materi_stress_force_reference_point.md
ProjectDocs/manual-user/post_calcul_materi_stress_force_sig_records.md
ProjectDocs/manual-user/post_calcul_materi_stress_force_thickness_switch.md
ProjectDocs/manual-user/post_calcul_multiply.md
ProjectDocs/manual-user/post_calcul_safety_default.md
ProjectDocs/manual-user/post_calcul_safety_maximum.md
ProjectDocs/manual-user/post_calcul_safety_method.md
ProjectDocs/manual-user/post_calcul_size_tot.md
ProjectDocs/manual-user/post_calcul_static_pressure.md
ProjectDocs/manual-user/post_calcul_static_pressure_height.md
ProjectDocs/manual-user/post_calcul_static_pressure_height_element_group.md
ProjectDocs/manual-user/post_count.md
ProjectDocs/manual-user/post_count_result.md
ProjectDocs/manual-user/post_data.md
ProjectDocs/manual-user/post_data_factor.md
ProjectDocs/manual-user/post_data_result.md
ProjectDocs/manual-user/post_element_force.md
ProjectDocs/manual-user/post_force_edge_summed.md
ProjectDocs/manual-user/post_global_summed.md
ProjectDocs/manual-user/post_group_volume_summed.md
ProjectDocs/manual-user/post_node.md
ProjectDocs/manual-user/post_node_factor.md
ProjectDocs/manual-user/post_node_rhside_ratio_dof_type.md
ProjectDocs/manual-user/post_node_rhside_ratio_method.md
ProjectDocs/manual-user/post_point.md
ProjectDocs/manual-user/post_point_element_group.md
ProjectDocs/manual-user/post_point_eps_iso.md
ProjectDocs/manual-user/post_point_move.md
ProjectDocs/manual-user/post_point_node_type.md
ProjectDocs/manual-user/post_quadrilateral_element_group.md
ProjectDocs/manual-user/post_solve_material_state_pass.md
ProjectDocs/manual-user/post_strain_volume_initial.md
ProjectDocs/manual-user/postprocess_py.md
ProjectDocs/manual-user/print_data_name.md
ProjectDocs/manual-user/print_database_calculation.md
ProjectDocs/manual-user/print_dof_component_loop.md
ProjectDocs/manual-user/print_frd_freecad.md
ProjectDocs/manual-user/print_frd_prepomax.md
ProjectDocs/manual-user/print_gid_define.md
ProjectDocs/manual-user/print_gmsh_calculation.md
ProjectDocs/manual-user/print_gmsh_dummy.md
ProjectDocs/manual-user/print_gmsh_node_type.md
ProjectDocs/manual-user/print_group_data.md
ProjectDocs/manual-user/print_precision.md
ProjectDocs/manual-user/print_tecplot_calculation.md
ProjectDocs/manual-user/print_vtk_calculation.md
ProjectDocs/manual-user/print_vtk_coord.md
ProjectDocs/manual-user/print_vtk_group.md
ProjectDocs/manual-user/print_vtk_node_type.md
ProjectDocs/manual-user/zip.md
odd/factory/w11-team-h.md

## Gate commands

    python3 scripts/docs/check_pages.py --strict ProjectDocs/manual-user/control_print_vtk_node_type.md ProjectDocs/manual-user/control_print_vtk_other.md ProjectDocs/manual-user/control_zip.md ProjectDocs/manual-user/post_apply.md ProjectDocs/manual-user/post_calcul_absolute.md ProjectDocs/manual-user/post_calcul_apparent_total.md ProjectDocs/manual-user/post_calcul_k0.md ProjectDocs/manual-user/post_calcul_label.md ProjectDocs/manual-user/post_calcul_limit.md ProjectDocs/manual-user/post_calcul_materi_stress_force.md ProjectDocs/manual-user/post_calcul_materi_stress_force_average.md ProjectDocs/manual-user/post_calcul_materi_stress_force_direction_exclude.md ProjectDocs/manual-user/post_calcul_materi_stress_force_direction_exclude_epsilon.md ProjectDocs/manual-user/post_calcul_materi_stress_force_direction_include.md ProjectDocs/manual-user/post_calcul_materi_stress_force_direction_include_epsilon.md ProjectDocs/manual-user/post_calcul_materi_stress_force_element_group.md ProjectDocs/manual-user/post_calcul_materi_stress_force_outer.md ProjectDocs/manual-user/post_calcul_materi_stress_force_plot_switch.md ProjectDocs/manual-user/post_calcul_materi_stress_force_reference_point.md ProjectDocs/manual-user/post_calcul_materi_stress_force_sig_records.md ProjectDocs/manual-user/post_calcul_materi_stress_force_thickness_switch.md ProjectDocs/manual-user/post_calcul_multiply.md ProjectDocs/manual-user/post_calcul_safety_default.md ProjectDocs/manual-user/post_calcul_safety_maximum.md ProjectDocs/manual-user/post_calcul_safety_method.md ProjectDocs/manual-user/post_calcul_size_tot.md ProjectDocs/manual-user/post_calcul_static_pressure.md ProjectDocs/manual-user/post_calcul_static_pressure_height.md ProjectDocs/manual-user/post_calcul_static_pressure_height_element_group.md ProjectDocs/manual-user/post_count.md ProjectDocs/manual-user/post_count_result.md ProjectDocs/manual-user/post_data.md ProjectDocs/manual-user/post_data_factor.md ProjectDocs/manual-user/post_data_result.md ProjectDocs/manual-user/post_element_force.md ProjectDocs/manual-user/post_force_edge_summed.md ProjectDocs/manual-user/post_global_summed.md ProjectDocs/manual-user/post_group_volume_summed.md ProjectDocs/manual-user/post_node.md ProjectDocs/manual-user/post_node_factor.md ProjectDocs/manual-user/post_node_rhside_ratio_dof_type.md ProjectDocs/manual-user/post_node_rhside_ratio_method.md ProjectDocs/manual-user/post_point.md ProjectDocs/manual-user/post_point_element_group.md ProjectDocs/manual-user/post_point_eps_iso.md ProjectDocs/manual-user/post_point_move.md ProjectDocs/manual-user/post_point_node_type.md ProjectDocs/manual-user/post_quadrilateral_element_group.md ProjectDocs/manual-user/post_solve_material_state_pass.md ProjectDocs/manual-user/post_strain_volume_initial.md ProjectDocs/manual-user/postprocess_py.md ProjectDocs/manual-user/print_data_name.md ProjectDocs/manual-user/print_database_calculation.md ProjectDocs/manual-user/print_dof_component_loop.md ProjectDocs/manual-user/print_frd_freecad.md ProjectDocs/manual-user/print_frd_prepomax.md ProjectDocs/manual-user/print_gid_define.md ProjectDocs/manual-user/print_gmsh_calculation.md ProjectDocs/manual-user/print_gmsh_dummy.md ProjectDocs/manual-user/print_gmsh_node_type.md ProjectDocs/manual-user/print_group_data.md ProjectDocs/manual-user/print_precision.md ProjectDocs/manual-user/print_tecplot_calculation.md ProjectDocs/manual-user/print_vtk_calculation.md ProjectDocs/manual-user/print_vtk_coord.md ProjectDocs/manual-user/print_vtk_group.md ProjectDocs/manual-user/print_vtk_node_type.md ProjectDocs/manual-user/zip.md
    python3 scripts/docs/run_examples.py ProjectDocs/manual-user/control_print_vtk_node_type.md ProjectDocs/manual-user/control_print_vtk_other.md ProjectDocs/manual-user/control_zip.md ProjectDocs/manual-user/post_apply.md ProjectDocs/manual-user/post_calcul_absolute.md ProjectDocs/manual-user/post_calcul_apparent_total.md ProjectDocs/manual-user/post_calcul_k0.md ProjectDocs/manual-user/post_calcul_label.md ProjectDocs/manual-user/post_calcul_limit.md ProjectDocs/manual-user/post_calcul_materi_stress_force.md ProjectDocs/manual-user/post_calcul_materi_stress_force_average.md ProjectDocs/manual-user/post_calcul_materi_stress_force_direction_exclude.md ProjectDocs/manual-user/post_calcul_materi_stress_force_direction_exclude_epsilon.md ProjectDocs/manual-user/post_calcul_materi_stress_force_direction_include.md ProjectDocs/manual-user/post_calcul_materi_stress_force_direction_include_epsilon.md ProjectDocs/manual-user/post_calcul_materi_stress_force_element_group.md ProjectDocs/manual-user/post_calcul_materi_stress_force_outer.md ProjectDocs/manual-user/post_calcul_materi_stress_force_plot_switch.md ProjectDocs/manual-user/post_calcul_materi_stress_force_reference_point.md ProjectDocs/manual-user/post_calcul_materi_stress_force_sig_records.md ProjectDocs/manual-user/post_calcul_materi_stress_force_thickness_switch.md ProjectDocs/manual-user/post_calcul_multiply.md ProjectDocs/manual-user/post_calcul_safety_default.md ProjectDocs/manual-user/post_calcul_safety_maximum.md ProjectDocs/manual-user/post_calcul_safety_method.md ProjectDocs/manual-user/post_calcul_size_tot.md ProjectDocs/manual-user/post_calcul_static_pressure.md ProjectDocs/manual-user/post_calcul_static_pressure_height.md ProjectDocs/manual-user/post_calcul_static_pressure_height_element_group.md ProjectDocs/manual-user/post_count.md ProjectDocs/manual-user/post_count_result.md ProjectDocs/manual-user/post_data.md ProjectDocs/manual-user/post_data_factor.md ProjectDocs/manual-user/post_data_result.md ProjectDocs/manual-user/post_element_force.md ProjectDocs/manual-user/post_force_edge_summed.md ProjectDocs/manual-user/post_global_summed.md ProjectDocs/manual-user/post_group_volume_summed.md ProjectDocs/manual-user/post_node.md ProjectDocs/manual-user/post_node_factor.md ProjectDocs/manual-user/post_node_rhside_ratio_dof_type.md ProjectDocs/manual-user/post_node_rhside_ratio_method.md ProjectDocs/manual-user/post_point.md ProjectDocs/manual-user/post_point_element_group.md ProjectDocs/manual-user/post_point_eps_iso.md ProjectDocs/manual-user/post_point_move.md ProjectDocs/manual-user/post_point_node_type.md ProjectDocs/manual-user/post_quadrilateral_element_group.md ProjectDocs/manual-user/post_solve_material_state_pass.md ProjectDocs/manual-user/post_strain_volume_initial.md ProjectDocs/manual-user/postprocess_py.md ProjectDocs/manual-user/print_data_name.md ProjectDocs/manual-user/print_database_calculation.md ProjectDocs/manual-user/print_dof_component_loop.md ProjectDocs/manual-user/print_frd_freecad.md ProjectDocs/manual-user/print_frd_prepomax.md ProjectDocs/manual-user/print_gid_define.md ProjectDocs/manual-user/print_gmsh_calculation.md ProjectDocs/manual-user/print_gmsh_dummy.md ProjectDocs/manual-user/print_gmsh_node_type.md ProjectDocs/manual-user/print_group_data.md ProjectDocs/manual-user/print_precision.md ProjectDocs/manual-user/print_tecplot_calculation.md ProjectDocs/manual-user/print_vtk_calculation.md ProjectDocs/manual-user/print_vtk_coord.md ProjectDocs/manual-user/print_vtk_group.md ProjectDocs/manual-user/print_vtk_node_type.md ProjectDocs/manual-user/zip.md
    python3 scripts/docs/check_pro_overlap.py ProjectDocs/manual-user/control_print_vtk_node_type.md ProjectDocs/manual-user/control_print_vtk_other.md ProjectDocs/manual-user/control_zip.md ProjectDocs/manual-user/post_apply.md ProjectDocs/manual-user/post_calcul_absolute.md ProjectDocs/manual-user/post_calcul_apparent_total.md ProjectDocs/manual-user/post_calcul_k0.md ProjectDocs/manual-user/post_calcul_label.md ProjectDocs/manual-user/post_calcul_limit.md ProjectDocs/manual-user/post_calcul_materi_stress_force.md ProjectDocs/manual-user/post_calcul_materi_stress_force_average.md ProjectDocs/manual-user/post_calcul_materi_stress_force_direction_exclude.md ProjectDocs/manual-user/post_calcul_materi_stress_force_direction_exclude_epsilon.md ProjectDocs/manual-user/post_calcul_materi_stress_force_direction_include.md ProjectDocs/manual-user/post_calcul_materi_stress_force_direction_include_epsilon.md ProjectDocs/manual-user/post_calcul_materi_stress_force_element_group.md ProjectDocs/manual-user/post_calcul_materi_stress_force_outer.md ProjectDocs/manual-user/post_calcul_materi_stress_force_plot_switch.md ProjectDocs/manual-user/post_calcul_materi_stress_force_reference_point.md ProjectDocs/manual-user/post_calcul_materi_stress_force_sig_records.md ProjectDocs/manual-user/post_calcul_materi_stress_force_thickness_switch.md ProjectDocs/manual-user/post_calcul_multiply.md ProjectDocs/manual-user/post_calcul_safety_default.md ProjectDocs/manual-user/post_calcul_safety_maximum.md ProjectDocs/manual-user/post_calcul_safety_method.md ProjectDocs/manual-user/post_calcul_size_tot.md ProjectDocs/manual-user/post_calcul_static_pressure.md ProjectDocs/manual-user/post_calcul_static_pressure_height.md ProjectDocs/manual-user/post_calcul_static_pressure_height_element_group.md ProjectDocs/manual-user/post_count.md ProjectDocs/manual-user/post_count_result.md ProjectDocs/manual-user/post_data.md ProjectDocs/manual-user/post_data_factor.md ProjectDocs/manual-user/post_data_result.md ProjectDocs/manual-user/post_element_force.md ProjectDocs/manual-user/post_force_edge_summed.md ProjectDocs/manual-user/post_global_summed.md ProjectDocs/manual-user/post_group_volume_summed.md ProjectDocs/manual-user/post_node.md ProjectDocs/manual-user/post_node_factor.md ProjectDocs/manual-user/post_node_rhside_ratio_dof_type.md ProjectDocs/manual-user/post_node_rhside_ratio_method.md ProjectDocs/manual-user/post_point.md ProjectDocs/manual-user/post_point_element_group.md ProjectDocs/manual-user/post_point_eps_iso.md ProjectDocs/manual-user/post_point_move.md ProjectDocs/manual-user/post_point_node_type.md ProjectDocs/manual-user/post_quadrilateral_element_group.md ProjectDocs/manual-user/post_solve_material_state_pass.md ProjectDocs/manual-user/post_strain_volume_initial.md ProjectDocs/manual-user/postprocess_py.md ProjectDocs/manual-user/print_data_name.md ProjectDocs/manual-user/print_database_calculation.md ProjectDocs/manual-user/print_dof_component_loop.md ProjectDocs/manual-user/print_frd_freecad.md ProjectDocs/manual-user/print_frd_prepomax.md ProjectDocs/manual-user/print_gid_define.md ProjectDocs/manual-user/print_gmsh_calculation.md ProjectDocs/manual-user/print_gmsh_dummy.md ProjectDocs/manual-user/print_gmsh_node_type.md ProjectDocs/manual-user/print_group_data.md ProjectDocs/manual-user/print_precision.md ProjectDocs/manual-user/print_tecplot_calculation.md ProjectDocs/manual-user/print_vtk_calculation.md ProjectDocs/manual-user/print_vtk_coord.md ProjectDocs/manual-user/print_vtk_group.md ProjectDocs/manual-user/print_vtk_node_type.md ProjectDocs/manual-user/zip.md

## Acceptance criteria

- WH1: every listed page has only the canonical headings in order, in English, with no development history
  outside `## History`; `check_pages.py --strict` reports 0 errors.
- WH2: every page's description, syntax, parameters and defaults match `db_records.cc` and the reading
  routines, which the page names.
- WH3: every page has an example that runs (`run_examples.py` 0 failures).
- WH4: `check_pro_overlap.py` reports 0 shared runs on every listed page.
- WH5: no file outside the allowed surfaces changes, and the docs gate passes.

## Log
- 2026-12-25 21:00 (orchestrator): coder r1 (MiniMax) reviewed: 6 commits, 67 of 68 pages; it wrote no Log entry and left `ProjectDocs/manual-user/post_point_move.md` unchanged (that page has no example: run_examples ran 67). Docs gate w11-team-h-q1: GATE PASS (strict 0 errors, 67 examples 0 failed, pro-overlap 0). Report ~/dev/tochnog-factory/reports/w11-team-h-q1.txt. Tester round 1 launched; tester: review the 67 pages and also bring `post_point_move.md` to the unit contract (example included), or report why it cannot be.
- tester 2026-12-25 21:10 commit 7a859853: round 1 review of all 68 pages (coder r1 bc8be7a1..5502abe3, gate report ~/dev/tochnog-factory/reports/w11-team-h-q1.txt: strict 0 errors, 67 examples 0 failed, pro-overlap 0). Read RULES.md, AGENTS.md, the style guide, the audit report, the D11 spec and the team file. Checked every page against the source (`db_records.cc` metadata for each record, `calcul.cc`, `calcul_force.cc`, `post.cc`, `groundfl.cc`, `print_vt.cc`, `print_fr.cc`, `print_gm.cc`, `print_te.cc`, `print_hi.cc`, `print_gi.cc`, `print_dx.cc`, `print_db.cc`, `print.cc`, `input.cc`, `top.cc`, `miscel.cc`, `elem.cc`, `initia.cc`, `database.cc`, `tochnog.h`, `tools/postprocess.py`), and ran every `tochnog` example myself with the reference binary `~/dev/tochnog-factory/bin/tochnog` (4 GB limit, timeout, LC_ALL=C) to check the files and numbers the Examples describe. `post_point_move.md` was already at the contract at base (canonical headings, English, a complete example that runs rc=0, pro-overlap 0); I added its missing source reference and the Output nuance, and it passes all three checks.
  Fixed on the 29 pages of 7a859853: wrong example file names `t2.*` (the runs write `example1.*`) in control_print_vtk_node_type, control_print_vtk_other, control_zip, zip, print_database_calculation; the control_print_vtk_node_type example prescribed zero velocity so its POINTS block showed no deformation (now the right edge moves by 1 and POINTS has x=2 while `VECTORS coord` has x=1); the control_zip example compressed nothing and printed the failure warning (now uses `control_print_gid 0 -yes`, leaves `example1.flavia.msh.gz`/`.res.gz`, the `.dbs` stays uncompressed and the warning is explained: the shell loop returns the status of its `*.dbs` glob, which is normally empty at that point); print_precision claimed the gmsh and history files follow the record (they do not: `print_gm.cc` writes `%.12e`, `print_hi.cc` and `print_node.cc` set no precision) and its example showed no fractional value (now 1.23456789012 -> 1.235); print_gid_define claimed a nonexistent `control_print_gid_define` record and said the switch has no effect in either program (the Professional manual 6.984 applies it, the GNU ignores it); post_apply and post_element_force placed the post gate in `step_close()` (it is in `top()`); post_element_force described `_force`/`_inertia` as added to the result (the 1D branch replaces the elastic section device with the lumped gravity/inertia share), quoted the error text without the colon and cited the nonexistent row `C84-REFUSE` in History; post_calcul_label self-contradictory example text, per-item limit 16 (`MCALCUL_ITEM`, 4800 total `MCALCUL`) and the exact pair-limit message from `database.cc`; post_data_factor/post_node_factor claimed `check_data -yes` warns (the default `input_check_required()` in `input.cc` stops the input); post_global_summed inertia note; post_node_rhside_ratio_method also accepts 0; post_node_rhside_ratio_dof_type names `db_number()`; the materi_stress_force pages called mom1/mom2 "about the thickness/length direction" (the code uses the thickness/length ARM), the dx sentence (one object per scalar item and one rank-1 object per vector item, verified in a run), and the Lobatto-to-Gauss rule (Lobatto points on the axis); post_point_move Output is conditional on the point being found and `dtime`; post_solve_material_state_pass names `top.cc` and `elem.cc`; post_strain_volume_initial: `input.cc` calls `strain_volume_setup()`, not at the very end. Added the missing source references on control_print_vtk_node_type, control_print_vtk_other, control_zip, zip, print_data_name, print_database_calculation, print_gid_define, print_precision, post_point_move, post_solve_material_state_pass, post_point_eps_iso, post_point_element_group, post_point_node_type, post_node_rhside_ratio_dof_type; added the divergence links to print_precision (`PRINT-PREC`), post_point (6 rows), post_point_element_group, post_point_eps_iso, post_point_node_type (`POST-POINT-SEARCH`), post_strain_volume_initial (3 rows). Verified in runs that the numeric example claims hold (materi_stress_force 0.1082/0.1565/0.2204/-0.000143/-0.0783 with `-yes`, dx object names, print_* file contents, postprocess.py against `tools/postprocess.py`).
  My own checks after the fixes: `check_pages.py --strict` 68 pages 0 errors; `run_examples.py` 67 blocks 0 failed (`postprocess_py.md` has a shell command, no `tochnog` block, so it adds no block); `check_pro_overlap.py` 68 pages 0 shared prose; `git diff bcc86f43..HEAD` touches only the allowed surfaces plus this team file.
  Verdict: WH1 PASS (only canonical headings in order, English, history only in `## History`, strict 0 errors). WH2 PASS (descriptions, syntax, parameters and defaults checked against `db_records.cc` and the reading routines, every page names them). WH3 PASS (every `tochnog` example runs, 67 run 0 failed; the postprocess_py example is a command, not a tochnog input). WH4 PASS (0 shared runs on all 68). WH5 PASS (no file outside the allowed surfaces; the three gate commands pass on all 68 pages in my own runs; the full gate q2 is the orchestrator's to run).
  Open for the orchestrator (outside my edit surfaces, no page change possible without a row): `ProjectDocs/DIVERGENCES-PROFESSIONAL.md` has no row for six differences the pages document truthfully: `print_gid_define` (GNU ignores what the Professional manual 6.984 applies), `print_frd_freecad` (GNU writes the own `post_calcul` name instead of `PEEQ`), `control_print_vtk_other` (partial subset of the fields), `post_calcul_limit`/`post_calcul_multiply` (extra reason line before the error message), `post_calcul_safety_method` (`-prival` order not re-measured), `post_node_rhside_ratio_method` (Professional accepts `-yes`), `postprocess_py`, `print_data_name` and `post_node_rhside_ratio_dof_type` (GNU record names). Also `post_quadrilateral_element_group` says "No known differences" though its sample points use the same `post_point` search as `C78`/`PPD`; whether the Professional locates patch points differently is unverified. `ProjectDocs/manual-user/control_print_materi_stress_force.md` (not in my surfaces) still says "NOT implemented yet ... printed values are 0" and its Notes are stale; its file header is accurate now.
  STATUS: done
- 2026-12-25 21:20 (orchestrator): tester r1 (deepseek-flash) PASS WH1-WH5, 29 pages corrected; post_point_move.md now follows the contract; postprocess_py.md documents a command, so its example is not a tochnog input (67 examples). Docs gate w11-team-h-f1: GATE PASS (/home/jtorreci/dev/tochnog-factory/reports/w11-team-h-f1.txt). Merged into port/integration.
