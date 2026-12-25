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
  text "See `element_group_apply`." instead of the alias form "Alias of [...].";
  `ProjectDocs/manual-user/print_group_data.md` uses non-canonical headings and names a record
  `element_print_group_data` that does not exist. The developer pages of these keywords still fail
  `check_pages.py --strict` (wave 12). No file outside the allowed surfaces changed; no factory gate was run.
  STATUS: done
- coder 2026-12-25 21:40 commit df9038e5: Wave 11 team B, round 1 coder unit complete. All 74 keyword reference
  pages of the allowed surfaces were rewritten to the canonical structure of `ProjectDocs/style/documentation-style.md`:
  only the canonical `##` headings in their canonical order, English prose in the plain technical register, the
  development history moved to `## History` or dropped, a description, a syntax, a parameter table and a complete
  runnable example per page, and the known differences with the Professional version, each linked to its row of
  `ProjectDocs/DIVERGENCES-PROFESSIONAL.md` or stated in plain words when no row covers it.
  Work commits (slices of about ten pages, one slice boundary per commit, as the unit prescribes):
  `7fdc34a7` (9 pages: element_3d, element_beam_direction, element_group_apply,
  element_interface_intpnt_direction, element_intpnt_dof, element_intpnt_records, element_normal,
  element_print_group_data_values, group_interface), `f1dbb23a` (9 pages: group_interface_condif_conductivity,
  group_interface_groundflow_capacity, group_interface_groundflow_permeability,
  group_interface_groundflow_total_pressure_tension, group_interface_tangential_reference_point, hex18, hex20,
  interface_gap_apply, interface_prism12), `f733a0c5` (6 pages: prism12, prism15, prism18, prism_face_loads,
  quad8, truss_rope_apply), `a28fdd1d` (8 pages: element_beam_force_moment, element_contact_spring_direction,
  element_dof, element_dof_initial, element_dof_initial_specific_number,
  element_dof_initial_specific_value, element_geometry_present, element_geometry_selection), `ef162082`
  (12 pages: bounda_alternate, bounda_baseline_correction, bounda_constant, bounda_dof, bounda_dof_cylindrical,
  bounda_dof_radial, bounda_factor, bounda_factor_parabolic_x, bounda_found, bounda_geometry_method,
  bounda_normal, bounda_sine), `4051c346` (12 pages: bounda_time_factor, bounda_time_increment, bounda_time_offset,
  bounda_time_on_off, bounda_time_smc, bounda_time_units, bounda_time_until_data, bounda_time_until_force,
  bounda_water, contact_apply, contact_heat_generation, contact_target_element_group), `804a6370` (11 pages:
  contact_target_geometry, dof_limit, force_edge_diagram, force_edge_projected, force_edge_volume_aliases,
  force_element_edge_multi_linear_factor_x, force_gravity_geometry, force_point, mpc_element_group,
  mpc_element_group_options, mpc_geometry_options), `df9038e5` (7 pages: mpc_linear_quadratic, mpc_node_number,
  node_force, slide_axisymmetric, slide_damping, slide_geometry, support_edge_normal). The log entry of the first
  slice is in `e29b55d9`.
  Evidence run by this coder on the whole surface, with the exact commands of the team file: `python3
  scripts/docs/check_pages.py --strict` over the 74 pages reported "pages: 74 checked, 0 errors" (exit 0);
  `python3 scripts/docs/run_examples.py` over the 74 pages reported "examples: 74 run, 0 failed" (exit 0);
  `python3 scripts/docs/check_pro_overlap.py` over the 74 pages reported "pro-overlap: 74 checked, 0 with shared
  prose" (exit 0). A structural check of my own over the 74 pages confirmed that each one has a title, a
  `**Status:**` line, only canonical headings in the canonical order, the five mandatory sections
  (`Description`, `Syntax`, `Parameters`, `Example`, `Differences with the Professional version`), one `tochnog`
  example block, no Spanish text outside code and no private path. `git diff --name-only bcc86f43..HEAD` lists
  only the 74 pages of the allowed surfaces and this team file; no `.cc`, `.h`, makefile, test input or
  `scripts/build_safe.sh` changed. The quoted output lines of the pages were compared with the `.dbs` files that
  the examples produce. No factory gate was run: the orchestrator runs it and writes the report path here.
  Claims of the old pages that the code contradicts, and that the pages now state correctly:
  `group_interface` has its gap default 0 (not `+1e20`) and is activated by the presence of the record, so
  `group_interface 0 -no` still gives interface behaviour; `element_normal` has a third consumer
  (`group_materi_stress_null_direction_automatic`) and a value given in the input is deleted by
  `mesh_has_changed()`; `element_intpnt_dof` is not print-only and is the restart state of an element;
  `element_intpnt_*` records are filled in `iteration_start()` and in `print_database()`, not at the start of the
  time step; `element_dof` is read by `safety_slip_evaluate()` in `safety_slip.cc`; `element_dof_initial` maps its
  values by the `dof_label` index and reuses the last value when fewer values than dofs are given;
  `element_dof_initial_specific_value` accepts one value or at least `1+ndim` values, so a fourth value in 2D is
  silently ignored; `element_contactspring_direction` is written by `contactspring()` in `conspr.cc` and is read
  back as the stored orientation of the spring; `bounda_dof` accepts `-node_set` (the audit report of 2026-12-23
  says it does not exist; only `-range 1:100` does not exist) and refuses `-element_group` and `-element_geometry`
  silently; `bounda_dof_radial` and `bounda_dof_cylindrical` are inert when the first three values are zero;
  `bounda_found` has no consumer at all; `bounda_water` computes the pressure head
  `factor*rho*g*(wl-y) + rho*g*y` and never reads the `bounda_time` load; `bounda_time_on_off` and
  `bounda_time_offset` leave the dof free, not prescribed to zero; `contact_apply` has no index;
  `force_element_edge_multi_linear_factor_x` gives 0 left of the first x but the last factor to the right of the
  last x; `dof_limit` holds exactly `2*ini.npuknwn` values; `slide_friction` is read at the node number;
  `slide_axisymmetric` is read at index 0 only; `support_edge_normal` needs `materi_displacement` and its whole
  family, plasticity included, is implemented in `area.cc`; `node_force` is an input record, not an output one;
  `mpc_node_number` ties of free dofs are condensed onto the masters, and `mpc_apply` does switch the machinery
  off; `control_mesh_refine_locally` refuses a mesh with element types other than `-tria3 -tria6 -tet4 -tet10
  -bar2 -bar3`; the conversion of a `-quad8` runs at every step start, not only before the first step.
  Problems outside my surfaces, for the orchestrator (none fixed, the wave writes documentation only):
  (1) CODE DEFECT, `interface.cc` `interface_element()`: the updated-geometry branch of the 3D frame uses
  `&coord[1*ini.ndim]` and `&coord[2*ini.ndim]` for every element except `-prism12`, so a `-hex18` interface gets
  a zero normal and carries no stress under the default `group_interface_materi_memory -updated_linear`; the
  `-total_linear` branch already uses `ic1`/`ic2`. (2) CODE GAP, `point_el.cc`: no branch for `-hex18`, so
  `post_point` over a `-hex18` stops on an assertion. (3) CODE OBSERVATION, `polynom.cc`: the `-PRISM15` and
  `-PRISM18` branches have no `ndim != 3` check, so a 2D `-prism15` input runs instead of giving an input error.
  (4) `ProjectDocs/manual-user/README.md`: it lists `control_element_group` and `control_element_group_apply` as
  aliases of `element_group_apply`, `control_truss_rope_apply` as an alias of `truss_rope_apply`,
  `element_dof_initial_specific_value` as an alias of `element_dof_initial_specific_number` and
  `element_dof` as "output only"; it describes `element_intpnt_records` with only four of its seven records,
  `bounda_found` as a diagnostic that reports whether a record was applied, `bounda_dof` as an alias of
  `bounda_unknown`, `bounda_time_offset` as an offset of `bounda_time_increment`, `contact_apply` as the group of
  the contact records, `interface_prism12` as "mechanical only", `group_interface_groundflow_capacity` as "lumped
  storage" and the `-quad8` as a quadratic solid; it has no entry for `bounda_time_smc_offset` and
  `bounda_time_smc_units`. (5) `ProjectDocs/manual-user/control_element_group.md` and
  `control_element_group_apply.md` use the text "See `element_group_apply`." instead of
  the alias form "Alias of [...]."; `print_group_data.md` uses non-canonical headings and names a record
  `element_print_group_data` that does not exist; `control_mesh_split.md` states that the GNU has no `-prism18`
  element, which is false; `mpc_node_number.md` (outside my surfaces at the time of writing) said that the
  generators `mpc_geometry` and `mpc_element_group` were pending, which is false. (6) The developer pages of these
  keywords still fail `check_pages.py --strict` (Spanish headings, `file:line` references, the deleted
  `tochnog-mod.h`, `database.cc` instead of `db_records.cc`); among them
  `manual-developer/bounda_water.md`, `bounda_time_on_off.md`, `contact_apply.md`, `prism12.md`,
  `prism_face_loads.md`, `quad8.md`, `mpc_linear_quadratic.md`, `support_edge_normal.md` and
  `hex18.md` contradict the code in the ways the user pages now correct; this is wave 12 work.
  (7) `ProjectDocs/DIVERGENCES-PROFESSIONAL.md` has no row for `bounda_water`, `bounda_time_offset`,
  `bounda_time_units`, `bounda_time_until_data`, `contact_apply`, the `-topres` token, the `-element_group` and
  `-element_geometry` selectors of `bounda_dof`, the `slide_friction` index, the `slide_penalty` and
  `node_slide_displacement` records, the zero normal of a `-hex18` interface and the coincident side 2 of a
  converted `-hex18`; those pages say so in plain words. The row `EGP-PLUS-DISP` lists its user page without the
  `manual-user/` prefix and without a link. (8) `ProjectDocs/report/documentation-audit-2026-12-23.md` section 2.2
  states that `bounda_dof` offers `-node_set`, "which does not exist"; it exists in `bounda.cc`.
  Route: the seven remaining slices were delegated to `gentle-ai-worker` writers with disjoint allowed edit
  surfaces (the Context backstop fired and the Writer rule holds: the slices are independent), and the coder
  reviewed every diff, re-ran the three gate commands per slice and per whole surface, and wrote the pages of
  the first slice and the corrections of the last slice inline. Delivery strategy: `feature-branch-chain`, the
  chain of the eight work-unit commits named above; push, pull request and merge remain the owner decisions.
  STATUS: done
- 2026-12-25 20:05 (orchestrator): coder r1 reviewed (74 of 74 pages). Docs gate w11-team-b-q1: GATE FAIL only on two links to `element_group_apply.md` written in this team log (the pages themselves: strict 0 errors, 74 examples 0 failed, pro-overlap 0). Tester: write that record name in code font in this log, not as a link. Report ~/dev/tochnog-factory/reports/w11-team-b-q1.txt. Tester round 1 launched.
- tester 2026-12-25 20:09 commit df44ebf8: Round 1 review of `bcc86f43..df44ebf8` covered all 74 pages against
  `db_records.cc` and their reading/writing routines. Corrected 12 pages: added the missing source attribution to
  eight `bounda_*` pages and to `point_el()` on `interface_prism12`; distinguished the absolute natural-coordinate
  update tolerance from the element-size-scaled distance test on `force_point`; corrected the 2D axis description of
  `bounda_dof_cylindrical`; documented the no-friction-law branch of `contactspring()`; completed the default
  iteration cases in `top()` on `bounda_alternate`; and included `load_factor` in the baseline correction formula.
  Replaced the two broken links in earlier Log entries with code-font record names as the orchestrator requested.
  The proposed `element_geometry_selection` node-count correction was rejected after running its example: the
  generated `.dbs` has 10 elements and 10 nodes because refinement adds five nodes and deletion removes one orphan.
  Own checks on the corrected tree: `check_pages.py --strict` over the 74 user pages: 0 errors; the docs-gate link
  invocation (non-strict) over those pages plus this team file: 75 checked, 0 errors; `run_examples.py`: 74 run,
  0 failed; `check_pro_overlap.py`: 74 checked, 0 with shared prose. A separate run preserved every `.dbs` and
  matched all 121 quoted output record lines after whitespace normalisation, including the `interface_gap_apply
  -yes` variant and the 2D beam validation input (both rc=0). Source-reference scan: all 74 pages name a `.cc`
  file; 218 file references and 176 function references resolve, 0 unresolved. Surface check from `bcc86f43`
  through the working tree: 75 changed paths, 0 outside the allowed surfaces, no code or test input; `git diff
  --check` passed. Native assess: passive, structural readback only. No factory gate was run.
  Verdicts: WB1 PASS; WB2 PASS after the corrections above; WB3 PASS; WB4 PASS. WB5 FAIL on the latest available
  gate report, `~/dev/tochnog-factory/reports/w11-team-b-q1.txt`, solely because of the two Log links; that defect
  is fixed in `df44ebf8` and the surface and link checks now pass, but a new full docs gate is still required.
  Outside my surfaces, for the orchestrator: `PRINT-DECISIONS` in `ProjectDocs/DIVERGENCES-PROFESSIONAL.md` calls
  the `force_point` location tolerance approximately 1e-7, while `EPS_SIZE` in `point_el.cc` is 1e-6;
  `ProjectDocs/manual-developer/bounda_alternate.md` still describes an old inner-loop bug that the current
  `skip_bounda` branch does not have, and `manual-developer/bounda_found.md` claims a live database consumer
  although none exists (wave 12). Delivery remains the recorded `feature-branch-chain`; this tester correction is
  the next slice boundary. Next step: orchestrator full gate on the corrected HEAD.
  STATUS: done
- 2026-12-25 20:20 (orchestrator): tester r1 verdicts reviewed (corrections committed). WB5/WC5 settled by docs gate w11-team-b-f1: GATE PASS (/home/jtorreci/dev/tochnog-factory/reports/w11-team-b-f1.txt). Merged into port/integration.
