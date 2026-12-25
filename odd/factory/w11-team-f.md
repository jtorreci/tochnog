# Wave 11, team F: keyword reference rewrite, Solvers and control, second part

Branch `port/w11-team-f`, based on `port/integration`. Rules: `odd/factory/RULES.md` with the overrides below.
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

## Known issues in these pages

- `control_repeat_save.md` has Spanish headings (wave 10 team D).

## Allowed edit surfaces

ProjectDocs/manual-user/control_repeat_save.md
ProjectDocs/manual-user/control_repeat_save_calculate.md
ProjectDocs/manual-user/control_reset_dof.md
ProjectDocs/manual-user/control_reset_dof_scoping.md
ProjectDocs/manual-user/control_reset_family.md
ProjectDocs/manual-user/control_restart.md
ProjectDocs/manual-user/control_safety_slip.md
ProjectDocs/manual-user/control_system_call.md
ProjectDocs/manual-user/control_timestep.md
ProjectDocs/manual-user/control_timestep_adjust_minimum_iterations.md
ProjectDocs/manual-user/control_timestep_iterations_automatic.md
ProjectDocs/manual-user/control_timestep_iterations_automatic_minimum_maximum_wished.md
ProjectDocs/manual-user/control_timestep_until_data.md
ProjectDocs/manual-user/control_timestep_until_maximum.md
ProjectDocs/manual-user/control_timestep_until_minimum.md
ProjectDocs/manual-user/control_truss_rope_apply.md
ProjectDocs/manual-user/convection_apply.md
ProjectDocs/manual-user/convection_intpnt_apply.md
ProjectDocs/manual-user/data_family.md
ProjectDocs/manual-user/data_item_type_check.md
ProjectDocs/manual-user/delete_factor_element_matrix_scaling.md
ProjectDocs/manual-user/dependency_apply.md
ProjectDocs/manual-user/dependency_item.md
ProjectDocs/manual-user/derivatives.md
ProjectDocs/manual-user/dof_element_dof.md
ProjectDocs/manual-user/edge_node_restriction.md
ProjectDocs/manual-user/generated_element_dof_init.md
ProjectDocs/manual-user/global_element_dof_apply.md
ProjectDocs/manual-user/global_element_dof_from_node_dof.md
ProjectDocs/manual-user/global_node_dof_empty.md
ProjectDocs/manual-user/group_beam_direction_z.md
ProjectDocs/manual-user/group_beam_inertia.md
ProjectDocs/manual-user/group_beam_memory.md
ProjectDocs/manual-user/group_contact_spring_direction_automatic_planes.md
ProjectDocs/manual-user/group_dof_initial.md
ProjectDocs/manual-user/group_element_selective_reduced_integration.md
ProjectDocs/manual-user/group_integration_method_reduced.md
ProjectDocs/manual-user/group_spring_direction.md
ProjectDocs/manual-user/group_spring_memory.md
ProjectDocs/manual-user/group_spring_stiffness_nonlinear.md
ProjectDocs/manual-user/group_time.md
ProjectDocs/manual-user/group_time_fill.md
ProjectDocs/manual-user/group_truss_initial_force.md
ProjectDocs/manual-user/group_truss_memory.md
ProjectDocs/manual-user/inertia_apply.md
ProjectDocs/manual-user/linear_calculation_apply.md
ProjectDocs/manual-user/linear_solver_interface.md
ProjectDocs/manual-user/matrix_amgcl.md
ProjectDocs/manual-user/matrix_cholmod_umfpack.md
ProjectDocs/manual-user/matrix_pardiso.md
ProjectDocs/manual-user/mesh.md
ProjectDocs/manual-user/message.md
ProjectDocs/manual-user/multithread_correctness.md
ProjectDocs/manual-user/names_2026_aliases.md
ProjectDocs/manual-user/number_steps.md
ProjectDocs/manual-user/point_search_prefilter.md
ProjectDocs/manual-user/processors.md
ProjectDocs/manual-user/processors_maximum.md
ProjectDocs/manual-user/processors_partition.md
ProjectDocs/manual-user/record_value_number_check.md
ProjectDocs/manual-user/refine_locally_bar2.md
ProjectDocs/manual-user/sine_load_layout.md
ProjectDocs/manual-user/solver.md
ProjectDocs/manual-user/solver_bicg_band_width.md
ProjectDocs/manual-user/solver_bicg_csr_operator.md
ProjectDocs/manual-user/solver_build_selection.md
ProjectDocs/manual-user/solver_matrix_symmetric.md
ProjectDocs/manual-user/solver_memory.md
ProjectDocs/manual-user/timestep_predict_velocity.md
ProjectDocs/manual-user/to_pres.md
ProjectDocs/manual-user/tochnog_version.md
ProjectDocs/manual-user/volume_factor_x.md
odd/factory/w11-team-f.md

## Gate commands

    python3 scripts/docs/check_pages.py --strict ProjectDocs/manual-user/control_repeat_save.md ProjectDocs/manual-user/control_repeat_save_calculate.md ProjectDocs/manual-user/control_reset_dof.md ProjectDocs/manual-user/control_reset_dof_scoping.md ProjectDocs/manual-user/control_reset_family.md ProjectDocs/manual-user/control_restart.md ProjectDocs/manual-user/control_safety_slip.md ProjectDocs/manual-user/control_system_call.md ProjectDocs/manual-user/control_timestep.md ProjectDocs/manual-user/control_timestep_adjust_minimum_iterations.md ProjectDocs/manual-user/control_timestep_iterations_automatic.md ProjectDocs/manual-user/control_timestep_iterations_automatic_minimum_maximum_wished.md ProjectDocs/manual-user/control_timestep_until_data.md ProjectDocs/manual-user/control_timestep_until_maximum.md ProjectDocs/manual-user/control_timestep_until_minimum.md ProjectDocs/manual-user/control_truss_rope_apply.md ProjectDocs/manual-user/convection_apply.md ProjectDocs/manual-user/convection_intpnt_apply.md ProjectDocs/manual-user/data_family.md ProjectDocs/manual-user/data_item_type_check.md ProjectDocs/manual-user/delete_factor_element_matrix_scaling.md ProjectDocs/manual-user/dependency_apply.md ProjectDocs/manual-user/dependency_item.md ProjectDocs/manual-user/derivatives.md ProjectDocs/manual-user/dof_element_dof.md ProjectDocs/manual-user/edge_node_restriction.md ProjectDocs/manual-user/generated_element_dof_init.md ProjectDocs/manual-user/global_element_dof_apply.md ProjectDocs/manual-user/global_element_dof_from_node_dof.md ProjectDocs/manual-user/global_node_dof_empty.md ProjectDocs/manual-user/group_beam_direction_z.md ProjectDocs/manual-user/group_beam_inertia.md ProjectDocs/manual-user/group_beam_memory.md ProjectDocs/manual-user/group_contact_spring_direction_automatic_planes.md ProjectDocs/manual-user/group_dof_initial.md ProjectDocs/manual-user/group_element_selective_reduced_integration.md ProjectDocs/manual-user/group_integration_method_reduced.md ProjectDocs/manual-user/group_spring_direction.md ProjectDocs/manual-user/group_spring_memory.md ProjectDocs/manual-user/group_spring_stiffness_nonlinear.md ProjectDocs/manual-user/group_time.md ProjectDocs/manual-user/group_time_fill.md ProjectDocs/manual-user/group_truss_initial_force.md ProjectDocs/manual-user/group_truss_memory.md ProjectDocs/manual-user/inertia_apply.md ProjectDocs/manual-user/linear_calculation_apply.md ProjectDocs/manual-user/linear_solver_interface.md ProjectDocs/manual-user/matrix_amgcl.md ProjectDocs/manual-user/matrix_cholmod_umfpack.md ProjectDocs/manual-user/matrix_pardiso.md ProjectDocs/manual-user/mesh.md ProjectDocs/manual-user/message.md ProjectDocs/manual-user/multithread_correctness.md ProjectDocs/manual-user/names_2026_aliases.md ProjectDocs/manual-user/number_steps.md ProjectDocs/manual-user/point_search_prefilter.md ProjectDocs/manual-user/processors.md ProjectDocs/manual-user/processors_maximum.md ProjectDocs/manual-user/processors_partition.md ProjectDocs/manual-user/record_value_number_check.md ProjectDocs/manual-user/refine_locally_bar2.md ProjectDocs/manual-user/sine_load_layout.md ProjectDocs/manual-user/solver.md ProjectDocs/manual-user/solver_bicg_band_width.md ProjectDocs/manual-user/solver_bicg_csr_operator.md ProjectDocs/manual-user/solver_build_selection.md ProjectDocs/manual-user/solver_matrix_symmetric.md ProjectDocs/manual-user/solver_memory.md ProjectDocs/manual-user/timestep_predict_velocity.md ProjectDocs/manual-user/to_pres.md ProjectDocs/manual-user/tochnog_version.md ProjectDocs/manual-user/volume_factor_x.md
    python3 scripts/docs/run_examples.py ProjectDocs/manual-user/control_repeat_save.md ProjectDocs/manual-user/control_repeat_save_calculate.md ProjectDocs/manual-user/control_reset_dof.md ProjectDocs/manual-user/control_reset_dof_scoping.md ProjectDocs/manual-user/control_reset_family.md ProjectDocs/manual-user/control_restart.md ProjectDocs/manual-user/control_safety_slip.md ProjectDocs/manual-user/control_system_call.md ProjectDocs/manual-user/control_timestep.md ProjectDocs/manual-user/control_timestep_adjust_minimum_iterations.md ProjectDocs/manual-user/control_timestep_iterations_automatic.md ProjectDocs/manual-user/control_timestep_iterations_automatic_minimum_maximum_wished.md ProjectDocs/manual-user/control_timestep_until_data.md ProjectDocs/manual-user/control_timestep_until_maximum.md ProjectDocs/manual-user/control_timestep_until_minimum.md ProjectDocs/manual-user/control_truss_rope_apply.md ProjectDocs/manual-user/convection_apply.md ProjectDocs/manual-user/convection_intpnt_apply.md ProjectDocs/manual-user/data_family.md ProjectDocs/manual-user/data_item_type_check.md ProjectDocs/manual-user/delete_factor_element_matrix_scaling.md ProjectDocs/manual-user/dependency_apply.md ProjectDocs/manual-user/dependency_item.md ProjectDocs/manual-user/derivatives.md ProjectDocs/manual-user/dof_element_dof.md ProjectDocs/manual-user/edge_node_restriction.md ProjectDocs/manual-user/generated_element_dof_init.md ProjectDocs/manual-user/global_element_dof_apply.md ProjectDocs/manual-user/global_element_dof_from_node_dof.md ProjectDocs/manual-user/global_node_dof_empty.md ProjectDocs/manual-user/group_beam_direction_z.md ProjectDocs/manual-user/group_beam_inertia.md ProjectDocs/manual-user/group_beam_memory.md ProjectDocs/manual-user/group_contact_spring_direction_automatic_planes.md ProjectDocs/manual-user/group_dof_initial.md ProjectDocs/manual-user/group_element_selective_reduced_integration.md ProjectDocs/manual-user/group_integration_method_reduced.md ProjectDocs/manual-user/group_spring_direction.md ProjectDocs/manual-user/group_spring_memory.md ProjectDocs/manual-user/group_spring_stiffness_nonlinear.md ProjectDocs/manual-user/group_time.md ProjectDocs/manual-user/group_time_fill.md ProjectDocs/manual-user/group_truss_initial_force.md ProjectDocs/manual-user/group_truss_memory.md ProjectDocs/manual-user/inertia_apply.md ProjectDocs/manual-user/linear_calculation_apply.md ProjectDocs/manual-user/linear_solver_interface.md ProjectDocs/manual-user/matrix_amgcl.md ProjectDocs/manual-user/matrix_cholmod_umfpack.md ProjectDocs/manual-user/matrix_pardiso.md ProjectDocs/manual-user/mesh.md ProjectDocs/manual-user/message.md ProjectDocs/manual-user/multithread_correctness.md ProjectDocs/manual-user/names_2026_aliases.md ProjectDocs/manual-user/number_steps.md ProjectDocs/manual-user/point_search_prefilter.md ProjectDocs/manual-user/processors.md ProjectDocs/manual-user/processors_maximum.md ProjectDocs/manual-user/processors_partition.md ProjectDocs/manual-user/record_value_number_check.md ProjectDocs/manual-user/refine_locally_bar2.md ProjectDocs/manual-user/sine_load_layout.md ProjectDocs/manual-user/solver.md ProjectDocs/manual-user/solver_bicg_band_width.md ProjectDocs/manual-user/solver_bicg_csr_operator.md ProjectDocs/manual-user/solver_build_selection.md ProjectDocs/manual-user/solver_matrix_symmetric.md ProjectDocs/manual-user/solver_memory.md ProjectDocs/manual-user/timestep_predict_velocity.md ProjectDocs/manual-user/to_pres.md ProjectDocs/manual-user/tochnog_version.md ProjectDocs/manual-user/volume_factor_x.md
    python3 scripts/docs/check_pro_overlap.py ProjectDocs/manual-user/control_repeat_save.md ProjectDocs/manual-user/control_repeat_save_calculate.md ProjectDocs/manual-user/control_reset_dof.md ProjectDocs/manual-user/control_reset_dof_scoping.md ProjectDocs/manual-user/control_reset_family.md ProjectDocs/manual-user/control_restart.md ProjectDocs/manual-user/control_safety_slip.md ProjectDocs/manual-user/control_system_call.md ProjectDocs/manual-user/control_timestep.md ProjectDocs/manual-user/control_timestep_adjust_minimum_iterations.md ProjectDocs/manual-user/control_timestep_iterations_automatic.md ProjectDocs/manual-user/control_timestep_iterations_automatic_minimum_maximum_wished.md ProjectDocs/manual-user/control_timestep_until_data.md ProjectDocs/manual-user/control_timestep_until_maximum.md ProjectDocs/manual-user/control_timestep_until_minimum.md ProjectDocs/manual-user/control_truss_rope_apply.md ProjectDocs/manual-user/convection_apply.md ProjectDocs/manual-user/convection_intpnt_apply.md ProjectDocs/manual-user/data_family.md ProjectDocs/manual-user/data_item_type_check.md ProjectDocs/manual-user/delete_factor_element_matrix_scaling.md ProjectDocs/manual-user/dependency_apply.md ProjectDocs/manual-user/dependency_item.md ProjectDocs/manual-user/derivatives.md ProjectDocs/manual-user/dof_element_dof.md ProjectDocs/manual-user/edge_node_restriction.md ProjectDocs/manual-user/generated_element_dof_init.md ProjectDocs/manual-user/global_element_dof_apply.md ProjectDocs/manual-user/global_element_dof_from_node_dof.md ProjectDocs/manual-user/global_node_dof_empty.md ProjectDocs/manual-user/group_beam_direction_z.md ProjectDocs/manual-user/group_beam_inertia.md ProjectDocs/manual-user/group_beam_memory.md ProjectDocs/manual-user/group_contact_spring_direction_automatic_planes.md ProjectDocs/manual-user/group_dof_initial.md ProjectDocs/manual-user/group_element_selective_reduced_integration.md ProjectDocs/manual-user/group_integration_method_reduced.md ProjectDocs/manual-user/group_spring_direction.md ProjectDocs/manual-user/group_spring_memory.md ProjectDocs/manual-user/group_spring_stiffness_nonlinear.md ProjectDocs/manual-user/group_time.md ProjectDocs/manual-user/group_time_fill.md ProjectDocs/manual-user/group_truss_initial_force.md ProjectDocs/manual-user/group_truss_memory.md ProjectDocs/manual-user/inertia_apply.md ProjectDocs/manual-user/linear_calculation_apply.md ProjectDocs/manual-user/linear_solver_interface.md ProjectDocs/manual-user/matrix_amgcl.md ProjectDocs/manual-user/matrix_cholmod_umfpack.md ProjectDocs/manual-user/matrix_pardiso.md ProjectDocs/manual-user/mesh.md ProjectDocs/manual-user/message.md ProjectDocs/manual-user/multithread_correctness.md ProjectDocs/manual-user/names_2026_aliases.md ProjectDocs/manual-user/number_steps.md ProjectDocs/manual-user/point_search_prefilter.md ProjectDocs/manual-user/processors.md ProjectDocs/manual-user/processors_maximum.md ProjectDocs/manual-user/processors_partition.md ProjectDocs/manual-user/record_value_number_check.md ProjectDocs/manual-user/refine_locally_bar2.md ProjectDocs/manual-user/sine_load_layout.md ProjectDocs/manual-user/solver.md ProjectDocs/manual-user/solver_bicg_band_width.md ProjectDocs/manual-user/solver_bicg_csr_operator.md ProjectDocs/manual-user/solver_build_selection.md ProjectDocs/manual-user/solver_matrix_symmetric.md ProjectDocs/manual-user/solver_memory.md ProjectDocs/manual-user/timestep_predict_velocity.md ProjectDocs/manual-user/to_pres.md ProjectDocs/manual-user/tochnog_version.md ProjectDocs/manual-user/volume_factor_x.md

## Acceptance criteria

- WF1: every listed page has only the canonical headings in order, in English, with no development history
  outside `## History`; `check_pages.py --strict` reports 0 errors.
- WF2: every page's description, syntax, parameters and defaults match `db_records.cc` and the reading
  routines, which the page names.
- WF3: every page has an example that runs (`run_examples.py` 0 failures).
- WF4: `check_pro_overlap.py` reports 0 shared runs on every listed page.
- WF5: no file outside the allowed surfaces changes, and the docs gate passes.

## Log
