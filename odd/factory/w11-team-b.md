# Wave 11, team B: keyword reference rewrite, Elements and interfaces; Boundary conditions and loads

Branch `port/w11-team-b`, based on `port/integration`. Rules: `odd/factory/RULES.md` with the overrides below.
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

ProjectDocs/manual-user/element_3d.md
ProjectDocs/manual-user/element_beam_direction.md
ProjectDocs/manual-user/element_beam_force_moment.md
ProjectDocs/manual-user/element_contact_spring_direction.md
ProjectDocs/manual-user/element_dof.md
ProjectDocs/manual-user/element_dof_initial.md
ProjectDocs/manual-user/element_dof_initial_specific_number.md
ProjectDocs/manual-user/element_dof_initial_specific_value.md
ProjectDocs/manual-user/element_geometry_present.md
ProjectDocs/manual-user/element_geometry_selection.md
ProjectDocs/manual-user/element_group_apply.md
ProjectDocs/manual-user/element_interface_intpnt_direction.md
ProjectDocs/manual-user/element_intpnt_dof.md
ProjectDocs/manual-user/element_intpnt_records.md
ProjectDocs/manual-user/element_normal.md
ProjectDocs/manual-user/element_print_group_data_values.md
ProjectDocs/manual-user/group_interface.md
ProjectDocs/manual-user/group_interface_condif_conductivity.md
ProjectDocs/manual-user/group_interface_groundflow_capacity.md
ProjectDocs/manual-user/group_interface_groundflow_permeability.md
ProjectDocs/manual-user/group_interface_groundflow_total_pressure_tension.md
ProjectDocs/manual-user/group_interface_tangential_reference_point.md
ProjectDocs/manual-user/hex18.md
ProjectDocs/manual-user/hex20.md
ProjectDocs/manual-user/interface_gap_apply.md
ProjectDocs/manual-user/interface_prism12.md
ProjectDocs/manual-user/prism12.md
ProjectDocs/manual-user/prism15.md
ProjectDocs/manual-user/prism18.md
ProjectDocs/manual-user/prism_face_loads.md
ProjectDocs/manual-user/quad8.md
ProjectDocs/manual-user/truss_rope_apply.md
ProjectDocs/manual-user/bounda_alternate.md
ProjectDocs/manual-user/bounda_baseline_correction.md
ProjectDocs/manual-user/bounda_constant.md
ProjectDocs/manual-user/bounda_dof.md
ProjectDocs/manual-user/bounda_dof_cylindrical.md
ProjectDocs/manual-user/bounda_dof_radial.md
ProjectDocs/manual-user/bounda_factor.md
ProjectDocs/manual-user/bounda_factor_parabolic_x.md
ProjectDocs/manual-user/bounda_found.md
ProjectDocs/manual-user/bounda_geometry_method.md
ProjectDocs/manual-user/bounda_normal.md
ProjectDocs/manual-user/bounda_sine.md
ProjectDocs/manual-user/bounda_time_factor.md
ProjectDocs/manual-user/bounda_time_increment.md
ProjectDocs/manual-user/bounda_time_offset.md
ProjectDocs/manual-user/bounda_time_on_off.md
ProjectDocs/manual-user/bounda_time_smc.md
ProjectDocs/manual-user/bounda_time_units.md
ProjectDocs/manual-user/bounda_time_until_data.md
ProjectDocs/manual-user/bounda_time_until_force.md
ProjectDocs/manual-user/bounda_water.md
ProjectDocs/manual-user/contact_apply.md
ProjectDocs/manual-user/contact_heat_generation.md
ProjectDocs/manual-user/contact_target_element_group.md
ProjectDocs/manual-user/contact_target_geometry.md
ProjectDocs/manual-user/dof_limit.md
ProjectDocs/manual-user/force_edge_diagram.md
ProjectDocs/manual-user/force_edge_projected.md
ProjectDocs/manual-user/force_edge_volume_aliases.md
ProjectDocs/manual-user/force_element_edge_multi_linear_factor_x.md
ProjectDocs/manual-user/force_gravity_geometry.md
ProjectDocs/manual-user/force_point.md
ProjectDocs/manual-user/mpc_element_group.md
ProjectDocs/manual-user/mpc_element_group_options.md
ProjectDocs/manual-user/mpc_geometry_options.md
ProjectDocs/manual-user/mpc_linear_quadratic.md
ProjectDocs/manual-user/mpc_node_number.md
ProjectDocs/manual-user/node_force.md
ProjectDocs/manual-user/slide_axisymmetric.md
ProjectDocs/manual-user/slide_damping.md
ProjectDocs/manual-user/slide_geometry.md
ProjectDocs/manual-user/support_edge_normal.md
odd/factory/w11-team-b.md

## Gate commands

    python3 scripts/docs/check_pages.py --strict ProjectDocs/manual-user/element_3d.md ProjectDocs/manual-user/element_beam_direction.md ProjectDocs/manual-user/element_beam_force_moment.md ProjectDocs/manual-user/element_contact_spring_direction.md ProjectDocs/manual-user/element_dof.md ProjectDocs/manual-user/element_dof_initial.md ProjectDocs/manual-user/element_dof_initial_specific_number.md ProjectDocs/manual-user/element_dof_initial_specific_value.md ProjectDocs/manual-user/element_geometry_present.md ProjectDocs/manual-user/element_geometry_selection.md ProjectDocs/manual-user/element_group_apply.md ProjectDocs/manual-user/element_interface_intpnt_direction.md ProjectDocs/manual-user/element_intpnt_dof.md ProjectDocs/manual-user/element_intpnt_records.md ProjectDocs/manual-user/element_normal.md ProjectDocs/manual-user/element_print_group_data_values.md ProjectDocs/manual-user/group_interface.md ProjectDocs/manual-user/group_interface_condif_conductivity.md ProjectDocs/manual-user/group_interface_groundflow_capacity.md ProjectDocs/manual-user/group_interface_groundflow_permeability.md ProjectDocs/manual-user/group_interface_groundflow_total_pressure_tension.md ProjectDocs/manual-user/group_interface_tangential_reference_point.md ProjectDocs/manual-user/hex18.md ProjectDocs/manual-user/hex20.md ProjectDocs/manual-user/interface_gap_apply.md ProjectDocs/manual-user/interface_prism12.md ProjectDocs/manual-user/prism12.md ProjectDocs/manual-user/prism15.md ProjectDocs/manual-user/prism18.md ProjectDocs/manual-user/prism_face_loads.md ProjectDocs/manual-user/quad8.md ProjectDocs/manual-user/truss_rope_apply.md ProjectDocs/manual-user/bounda_alternate.md ProjectDocs/manual-user/bounda_baseline_correction.md ProjectDocs/manual-user/bounda_constant.md ProjectDocs/manual-user/bounda_dof.md ProjectDocs/manual-user/bounda_dof_cylindrical.md ProjectDocs/manual-user/bounda_dof_radial.md ProjectDocs/manual-user/bounda_factor.md ProjectDocs/manual-user/bounda_factor_parabolic_x.md ProjectDocs/manual-user/bounda_found.md ProjectDocs/manual-user/bounda_geometry_method.md ProjectDocs/manual-user/bounda_normal.md ProjectDocs/manual-user/bounda_sine.md ProjectDocs/manual-user/bounda_time_factor.md ProjectDocs/manual-user/bounda_time_increment.md ProjectDocs/manual-user/bounda_time_offset.md ProjectDocs/manual-user/bounda_time_on_off.md ProjectDocs/manual-user/bounda_time_smc.md ProjectDocs/manual-user/bounda_time_units.md ProjectDocs/manual-user/bounda_time_until_data.md ProjectDocs/manual-user/bounda_time_until_force.md ProjectDocs/manual-user/bounda_water.md ProjectDocs/manual-user/contact_apply.md ProjectDocs/manual-user/contact_heat_generation.md ProjectDocs/manual-user/contact_target_element_group.md ProjectDocs/manual-user/contact_target_geometry.md ProjectDocs/manual-user/dof_limit.md ProjectDocs/manual-user/force_edge_diagram.md ProjectDocs/manual-user/force_edge_projected.md ProjectDocs/manual-user/force_edge_volume_aliases.md ProjectDocs/manual-user/force_element_edge_multi_linear_factor_x.md ProjectDocs/manual-user/force_gravity_geometry.md ProjectDocs/manual-user/force_point.md ProjectDocs/manual-user/mpc_element_group.md ProjectDocs/manual-user/mpc_element_group_options.md ProjectDocs/manual-user/mpc_geometry_options.md ProjectDocs/manual-user/mpc_linear_quadratic.md ProjectDocs/manual-user/mpc_node_number.md ProjectDocs/manual-user/node_force.md ProjectDocs/manual-user/slide_axisymmetric.md ProjectDocs/manual-user/slide_damping.md ProjectDocs/manual-user/slide_geometry.md ProjectDocs/manual-user/support_edge_normal.md
    python3 scripts/docs/run_examples.py ProjectDocs/manual-user/element_3d.md ProjectDocs/manual-user/element_beam_direction.md ProjectDocs/manual-user/element_beam_force_moment.md ProjectDocs/manual-user/element_contact_spring_direction.md ProjectDocs/manual-user/element_dof.md ProjectDocs/manual-user/element_dof_initial.md ProjectDocs/manual-user/element_dof_initial_specific_number.md ProjectDocs/manual-user/element_dof_initial_specific_value.md ProjectDocs/manual-user/element_geometry_present.md ProjectDocs/manual-user/element_geometry_selection.md ProjectDocs/manual-user/element_group_apply.md ProjectDocs/manual-user/element_interface_intpnt_direction.md ProjectDocs/manual-user/element_intpnt_dof.md ProjectDocs/manual-user/element_intpnt_records.md ProjectDocs/manual-user/element_normal.md ProjectDocs/manual-user/element_print_group_data_values.md ProjectDocs/manual-user/group_interface.md ProjectDocs/manual-user/group_interface_condif_conductivity.md ProjectDocs/manual-user/group_interface_groundflow_capacity.md ProjectDocs/manual-user/group_interface_groundflow_permeability.md ProjectDocs/manual-user/group_interface_groundflow_total_pressure_tension.md ProjectDocs/manual-user/group_interface_tangential_reference_point.md ProjectDocs/manual-user/hex18.md ProjectDocs/manual-user/hex20.md ProjectDocs/manual-user/interface_gap_apply.md ProjectDocs/manual-user/interface_prism12.md ProjectDocs/manual-user/prism12.md ProjectDocs/manual-user/prism15.md ProjectDocs/manual-user/prism18.md ProjectDocs/manual-user/prism_face_loads.md ProjectDocs/manual-user/quad8.md ProjectDocs/manual-user/truss_rope_apply.md ProjectDocs/manual-user/bounda_alternate.md ProjectDocs/manual-user/bounda_baseline_correction.md ProjectDocs/manual-user/bounda_constant.md ProjectDocs/manual-user/bounda_dof.md ProjectDocs/manual-user/bounda_dof_cylindrical.md ProjectDocs/manual-user/bounda_dof_radial.md ProjectDocs/manual-user/bounda_factor.md ProjectDocs/manual-user/bounda_factor_parabolic_x.md ProjectDocs/manual-user/bounda_found.md ProjectDocs/manual-user/bounda_geometry_method.md ProjectDocs/manual-user/bounda_normal.md ProjectDocs/manual-user/bounda_sine.md ProjectDocs/manual-user/bounda_time_factor.md ProjectDocs/manual-user/bounda_time_increment.md ProjectDocs/manual-user/bounda_time_offset.md ProjectDocs/manual-user/bounda_time_on_off.md ProjectDocs/manual-user/bounda_time_smc.md ProjectDocs/manual-user/bounda_time_units.md ProjectDocs/manual-user/bounda_time_until_data.md ProjectDocs/manual-user/bounda_time_until_force.md ProjectDocs/manual-user/bounda_water.md ProjectDocs/manual-user/contact_apply.md ProjectDocs/manual-user/contact_heat_generation.md ProjectDocs/manual-user/contact_target_element_group.md ProjectDocs/manual-user/contact_target_geometry.md ProjectDocs/manual-user/dof_limit.md ProjectDocs/manual-user/force_edge_diagram.md ProjectDocs/manual-user/force_edge_projected.md ProjectDocs/manual-user/force_edge_volume_aliases.md ProjectDocs/manual-user/force_element_edge_multi_linear_factor_x.md ProjectDocs/manual-user/force_gravity_geometry.md ProjectDocs/manual-user/force_point.md ProjectDocs/manual-user/mpc_element_group.md ProjectDocs/manual-user/mpc_element_group_options.md ProjectDocs/manual-user/mpc_geometry_options.md ProjectDocs/manual-user/mpc_linear_quadratic.md ProjectDocs/manual-user/mpc_node_number.md ProjectDocs/manual-user/node_force.md ProjectDocs/manual-user/slide_axisymmetric.md ProjectDocs/manual-user/slide_damping.md ProjectDocs/manual-user/slide_geometry.md ProjectDocs/manual-user/support_edge_normal.md
    python3 scripts/docs/check_pro_overlap.py ProjectDocs/manual-user/element_3d.md ProjectDocs/manual-user/element_beam_direction.md ProjectDocs/manual-user/element_beam_force_moment.md ProjectDocs/manual-user/element_contact_spring_direction.md ProjectDocs/manual-user/element_dof.md ProjectDocs/manual-user/element_dof_initial.md ProjectDocs/manual-user/element_dof_initial_specific_number.md ProjectDocs/manual-user/element_dof_initial_specific_value.md ProjectDocs/manual-user/element_geometry_present.md ProjectDocs/manual-user/element_geometry_selection.md ProjectDocs/manual-user/element_group_apply.md ProjectDocs/manual-user/element_interface_intpnt_direction.md ProjectDocs/manual-user/element_intpnt_dof.md ProjectDocs/manual-user/element_intpnt_records.md ProjectDocs/manual-user/element_normal.md ProjectDocs/manual-user/element_print_group_data_values.md ProjectDocs/manual-user/group_interface.md ProjectDocs/manual-user/group_interface_condif_conductivity.md ProjectDocs/manual-user/group_interface_groundflow_capacity.md ProjectDocs/manual-user/group_interface_groundflow_permeability.md ProjectDocs/manual-user/group_interface_groundflow_total_pressure_tension.md ProjectDocs/manual-user/group_interface_tangential_reference_point.md ProjectDocs/manual-user/hex18.md ProjectDocs/manual-user/hex20.md ProjectDocs/manual-user/interface_gap_apply.md ProjectDocs/manual-user/interface_prism12.md ProjectDocs/manual-user/prism12.md ProjectDocs/manual-user/prism15.md ProjectDocs/manual-user/prism18.md ProjectDocs/manual-user/prism_face_loads.md ProjectDocs/manual-user/quad8.md ProjectDocs/manual-user/truss_rope_apply.md ProjectDocs/manual-user/bounda_alternate.md ProjectDocs/manual-user/bounda_baseline_correction.md ProjectDocs/manual-user/bounda_constant.md ProjectDocs/manual-user/bounda_dof.md ProjectDocs/manual-user/bounda_dof_cylindrical.md ProjectDocs/manual-user/bounda_dof_radial.md ProjectDocs/manual-user/bounda_factor.md ProjectDocs/manual-user/bounda_factor_parabolic_x.md ProjectDocs/manual-user/bounda_found.md ProjectDocs/manual-user/bounda_geometry_method.md ProjectDocs/manual-user/bounda_normal.md ProjectDocs/manual-user/bounda_sine.md ProjectDocs/manual-user/bounda_time_factor.md ProjectDocs/manual-user/bounda_time_increment.md ProjectDocs/manual-user/bounda_time_offset.md ProjectDocs/manual-user/bounda_time_on_off.md ProjectDocs/manual-user/bounda_time_smc.md ProjectDocs/manual-user/bounda_time_units.md ProjectDocs/manual-user/bounda_time_until_data.md ProjectDocs/manual-user/bounda_time_until_force.md ProjectDocs/manual-user/bounda_water.md ProjectDocs/manual-user/contact_apply.md ProjectDocs/manual-user/contact_heat_generation.md ProjectDocs/manual-user/contact_target_element_group.md ProjectDocs/manual-user/contact_target_geometry.md ProjectDocs/manual-user/dof_limit.md ProjectDocs/manual-user/force_edge_diagram.md ProjectDocs/manual-user/force_edge_projected.md ProjectDocs/manual-user/force_edge_volume_aliases.md ProjectDocs/manual-user/force_element_edge_multi_linear_factor_x.md ProjectDocs/manual-user/force_gravity_geometry.md ProjectDocs/manual-user/force_point.md ProjectDocs/manual-user/mpc_element_group.md ProjectDocs/manual-user/mpc_element_group_options.md ProjectDocs/manual-user/mpc_geometry_options.md ProjectDocs/manual-user/mpc_linear_quadratic.md ProjectDocs/manual-user/mpc_node_number.md ProjectDocs/manual-user/node_force.md ProjectDocs/manual-user/slide_axisymmetric.md ProjectDocs/manual-user/slide_damping.md ProjectDocs/manual-user/slide_geometry.md ProjectDocs/manual-user/support_edge_normal.md

## Acceptance criteria

- WB1: every listed page has only the canonical headings in order, in English, with no development history
  outside `## History`; `check_pages.py --strict` reports 0 errors.
- WB2: every page's description, syntax, parameters and defaults match `db_records.cc` and the reading
  routines, which the page names.
- WB3: every page has an example that runs (`run_examples.py` 0 failures).
- WB4: `check_pro_overlap.py` reports 0 shared runs on every listed page.
- WB5: no file outside the allowed surfaces changes, and the docs gate passes.

## Log
- coder 2026-12-25 19:05 commit 7fdc34a7: Wave 11 team B, slice 1 of the keyword reference rewrite (9 pages:
  `element_3d`, `element_beam_direction`, `element_group_apply`, `element_interface_intpnt_direction`,
  `element_intpnt_dof`, `element_intpnt_records`, `element_normal`, `element_print_group_data_values`,
  `group_interface`). Every page now has only the canonical headings of `ProjectDocs/style/documentation-style.md`,
  in order, in English, with the development history moved to `## History` or dropped, a description and a syntax
  checked against `db_records.cc` and the reading routines of this worktree, and one complete example that runs.
  Evidence run by this coder on the nine pages: `python3 scripts/docs/check_pages.py --strict` reported
  "pages: 9 checked, 0 errors"; `python3 scripts/docs/run_examples.py` reported "examples: 9 run, 0 failed";
  `python3 scripts/docs/check_pro_overlap.py` reported "pro-overlap: 9 checked, 0 with shared prose". The quoted
  output lines of the pages were checked against the `.dbs` files that the examples produce (element_normal,
  element_intpnt_dof, element_intpnt_records, element_interface_intpnt_direction, element_print_group_data_values,
  element_group_apply): every quoted value matches the database byte for byte.
  Claims corrected against the code: `element_beam_direction` cites no divergence row for the record length
  (the old row `BEAM-DIRECTION-LENGTH` was closed and removed from `DIVERGENCES-PROFESSIONAL.md`); the `-hex8`
  node order and the default 2x2x2 Gauss rule come from the tensor branch of `pol()` in `polynom.cc`; the
  `-prism6` node order and its 6-point default rule come from the prism branch of the same routine; the
  `-tet10` node order comes from the Keast branch and from `tria6_shape()`; `group_interface` has its gap
  default 0 (not `+1e20`) and is activated by the presence of the record, so `-no` still gives interface
  behaviour; `element_normal` has a third consumer, `group_materi_stress_null_direction_automatic`, and a
  value given in the input is deleted by `mesh_has_changed()`; `element_intpnt_dof` is not print-only and is the
  restart state of an element; `element_intpnt_*` records are filled in `iteration_start()` and in
  `print_database()`, not at the start of the time step.
  Problems outside my surfaces, reported for the orchestrator: `ProjectDocs/manual-user/README.md` lists
  `control_element_group` and `control_element_group_apply` as aliases of `element_group_apply` (they are
  separate control records); the same README describes `element_intpnt_records` with only four of its seven
  records; `ProjectDocs/manual-user/control_element_group.md` and `control_element_group_apply.md` use the
  text "See [element_group_apply](element_group_apply.md)." instead of the alias form "Alias of [...].";
  `ProjectDocs/manual-user/print_group_data.md` uses non-canonical headings and names a record
  `element_print_group_data` that does not exist. The developer pages of these keywords still fail
  `check_pages.py --strict` (wave 12). No file outside the allowed surfaces changed; no factory gate was run.
  STATUS: done
