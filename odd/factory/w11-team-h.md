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
