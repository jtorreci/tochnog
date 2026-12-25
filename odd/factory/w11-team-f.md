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

- coder 2026-12-25 20:40 commit df7afbe0..6f665050: rewrote the 72 keyword reference pages of this team
  into the canonical user-page layout of `ProjectDocs/style/documentation-style.md`. Every page now has, in this
  order, `## Description`, `## Syntax`, `## Parameters`, `## Example` and
  `## Differences with the Professional version`, plus the optional `## Output`, `## Notes`, `## See also` and
  `## History`; a `**Status:**` line under the title; one complete `tochnog` input per page; the record
  metadata (value type, length, index or no index, default) taken from `db_records.cc`
  (`db_records_initialize()`) and the routine that reads the record; the differences linked to their row id in
  `ProjectDocs/DIVERGENCES-PROFESSIONAL.md`; and the development history only inside `## History`. The Spanish
  headings of `control_repeat_save.md`, `control_repeat_save_calculate.md`, `control_reset_family.md` and
  `to_pres.md` are gone. Commits, one slice of seven to nine pages each: `df7afbe0` (control repeat and reset),
  `29c8a90b` (control time step), `f7607000` (load and dependency), `277e434f` (data and dof), `12814fdf`
  (element group), `5d55084b` (group time and inertia), `dafe01b2` (matrix and mesh), `a0aa098f` (processor
  and solver), `6f665050` (remaining solver). Evidence: the three gate commands of this team file were run on
  every slice before its commit, and again on the whole set at the end:
  `python3 scripts/docs/check_pages.py --strict <72 pages>` -> "pages: 72 checked, 0 errors";
  `python3 scripts/docs/run_examples.py <72 pages>` -> "examples: 72 run, 0 failed";
  `python3 scripts/docs/check_pro_overlap.py <72 pages>` -> "pro-overlap: 72 checked, 0 with shared prose".
  `git diff --name-only bcc86f43..HEAD` lists exactly the 72 allowed pages, all under
  `ProjectDocs/manual-user/`; no source, test, script, index, book or developer page was touched. The gate
  report of this round is written by the orchestrator, not by me.
  - Disagreements found; the code wins in every case, and the page says what the code does:
    - `mesh`: the GNU manual 3.0 says the default of each specifier is `-follow_material`; `top()` in
      `top.cc` defaults to `-fixed_in_space`.
    - `processors`: the old page, the developer page and the GNU manual 3.0 say the default is 1; `top()` in
      `top.cc` uses `processors_maximum` (default `-yes`) and therefore every CPU of the affinity mask, capped
      at 64 (`MTHREAD`).
    - `control_timestep_iterations_automatic`: the old page says `minimal_timestep` is not consumed; `top()` in
      `top.cc` uses it as the reduction floor and as the minimal-time-step stop.
    - `control_timestep_iterations_automatic_minimum_maximum_wished`: the old page says the maximum may be 2;
      the code requires `1 <= minimum < wished < maximum`, so a maximum of 2 is rejected.
    - `control_timestep_until_data`: the old page says the time steps of the index stop; the code breaks only
      the step loop of the current pair of the `control_timestep` record, so a following pair still takes a
      step.
    - `control_restart`: the old page says the restart happens at the start of the control index; `restart()`
      runs in `step_close()` of that index.
    - `control_reset_dof`: the record name is `control_reset_value_logarithmic` (`_first` is an accepted
      alias) and `control_reset_value_square_root` takes the absolute value inside the root; the value records
      add up (constant, dof diagram and the spatial records), they are not alternatives.
    - `control_repeat_save_calculate`: the old page describes a `switch`; the code never reads the value, the
      presence of the record at the index enables the calculation.
    - `control_system_call`: the old page says the argument is a non-negative integer; the code formats any
      long and applies no range check.
    - `delete_factor_element_matrix_scaling`: the old page says that with `f = 1` the element is untouched;
      `elem()` in `elem.cc` zeroes the element matrix and `element_lhside` for every active factor above
      1.e-6.
    - `linear_calculation_apply`: the old page quoted the Professional plastic value -5.074 as a GNU result.
    - `group_beam_memory`: the old page used `12 E I v / L^3`; the stored value is `3 E I v / L^3`.
    - `group_dof_initial`: the error text is `... missing for group <index>`, without a colon.
    - `group_element_selective_reduced_integration`: an unknown value is only rejected on the 2D-quad4 and
      3D-hex8 path of `sri_active()`.
    - `solver_bicg_band_width`: the old page described the `nprinc-1` underestimate as the current state; the
      code measures the exact band now. `solver_build_selection`: the oneMKL wheel is about 230 MB
      (`scripts/fetch_mkl.sh`), not 530 MB. `to_pres`: the old claim about `ground8` is stale, the multiple
      phreatic level is resolved by `groundflow_phreatic_coord()` in `groundfl.cc`.
    - `number_steps`: `number_iterations` is written at every equilibrium iteration in `step_start()`, not at
      the end of the step.
    - `timestep_predict_velocity`: with `timestep_iterations_automatic_apply -no` an explicit
      `control_timestep_iterations` at the index is still used.
    - The GNU manual has no entry for `solver_matrix_symmetric`, `volume_factor_x`, `tochnog_version`,
      `to_pres`, `processors_maximum` and `processors_partition`, and its `group_beam_inertia` (one value),
      `group_beam_memory` and `group_integration_method` (no `-reduced`) are older than the code.
  - Difference ids named by the old pages that have no row in `ProjectDocs/DIVERGENCES-PROFESSIONAL.md`
    (`C41`, `C94`, `C106`, `C145`, `C156`, `C178`, `C180`, `C8`, `C39-UPD2`, `C130-BICG-ZERO-STIFFNESS`,
    `C39-DEATH`, `EMPTY-NODE-VELI`, `NODE-NO-STIFFNESS-VELOCITY`, `C156-STEP-COUNTERS`, `LAST-STEP-STRETCH`,
    `AUDIT K15`, `PROC-MAX`, `RESET-INTERFACE-TIMING`): they are closed items of the "Not listed" paragraph.
    The affected pages now say "No known differences." or keep the fact in `## Notes` without an id.
  - For the tester: the pages that describe a family and not a single record are `control_reset_dof_scoping`,
    `control_reset_family`, `data_family`, `data_item_type_check`, `edge_node_restriction`,
    `group_contact_spring_direction_automatic_planes`, `names_2026_aliases`, `record_value_number_check`,
    `refine_locally_bar2`, `sine_load_layout`, `solver_build_selection`, `multithread_correctness` and
    `point_search_prefilter`; their titles keep the descriptive form and do not repeat the file stem. Check
    the reading routines named in each page (`repeat.cc`, `data.cc`, `beam.cc`, `truss.cc`, `spring.cc`,
    `top.cc`, `so_bicg.cc`, `volume.cc`, `groundfl.cc`, `map.cc`, `contact.cc`, `db_records.cc`), the defaults
    of every switch, and that every difference id used exists in
    `ProjectDocs/DIVERGENCES-PROFESSIONAL.md`.
  - For the orchestrator: `ProjectDocs/manual-user/README.md` already lists all 72 pages and needs no change.
    The developer pages of these records still carry the non-canonical headings (`## Implementación`,
    `## Design notes`, `## Files and functions`, ...) and some Spanish; that is the wave 12 surface. Two
    observations outside the documentation scope: `print_mesh_dof` does not resolve a negative dof label at the
    dump point (the `dof_label` array is filled after `data()` loads `DOF_LABEL`), and the reference binary
    needs `materi_displacement` to be initialised next to `materi_velocity` and `materi_stress` when the group
    memory is `-total_linear`.
  STATUS: done
- 2026-12-25 20:50 (orchestrator): coder r1 reviewed (72 of 72 pages). Docs gate w11-team-f-q1: GATE PASS (strict 0 errors, 72 examples 0 failed, pro-overlap 0). Report ~/dev/tochnog-factory/reports/w11-team-f-q1.txt. Tester round 1 launched.
- tester 2026-12-25 21:18 commit 8691fcaf: reviewed `git diff bcc86f43..fe91d3cf` for all 72 pages against the unit,
  style guide, `db_records.cc`, the named reading routines and `ProjectDocs/DIVERGENCES-PROFESSIONAL.md`. Three
  independent read-only source audits covered pages 1-24, 25-48 and 49-72; I confirmed their findings against
  the source before editing. Corrected 25 pages in `8691fcaf`: surface indexing, GiD naming and the ellipsoid
  variation limit in `control_safety_slip`; automatic-step history omission, the `check()` name and the timestep
  floor; maximum/minimum error attribution; end-of-step timing in the `data_family` example; derivative handling
  of ordinary prescribed and empty-group dofs; the default dependency method; `-maximal` convection stabilization;
  the fixed length of `control_reset_value_constant`; indexed type-error lines; input handling of
  `dof_element_dof`; the `materi_stress` requirement of selective reduced integration; `group_time_fill` readers;
  accepted `group_dof_initial_specific_value` counts; the empty-group qualification for mesh exclusions; output
  wording and the PARDISO guard; CSR output wording; `OPTIONS_MESH` readers; step-counter reset/update rules;
  `target_item` INTEGER support; the required `tochnog_version` index; `TN_SKIP_SUITE` versus `TN_SKIP_UNIT`; and
  the right endpoint of `volume_factor_x`. `refine_locally_bar2` is now partial: `refine_locally()` in
  `refine_l.cc` admits `-bar3` in its initial shape check but duplicates the `-bar2` side-list branch and has no
  `-bar3` branch, so `-bar3` falls to the `-tet10` assert/branch. This is a source defect reported here, not a
  documentation feature; no code change is allowed in this unit.
  - WF1: PASS. My `python3 scripts/docs/check_pages.py --strict <72 pages>` after the fixes printed `pages: 72
    checked, 0 errors`. A separate structural readback checked canonical order and required sections, one
    `tochnog` block per page, a valid Status line, final optional History and strict UTF-8: 72 pages, 0 issues.
  - WF2: PASS after `8691fcaf`. Every page received source-backed review; the 25 pages with confirmed semantic
    defects were corrected and re-read. The review included metadata/defaults, reading routines and all cited
    Professional-difference ids. No source file was edited.
  - WF3: PASS. My `python3 scripts/docs/run_examples.py <72 pages>` after the fixes printed `examples: 72 run, 0
    failed` (exit 0), including the corrected `data_family` gate of 0.15.
  - WF4: PASS. My `python3 scripts/docs/check_pro_overlap.py <72 pages>` after the fixes printed `pro-overlap:
    72 checked, 0 with shared prose`.
  - WF5: PASS for scope and the latest orchestrator gate. `git diff --name-only bcc86f43..HEAD` before this Log
    commit listed exactly 73 allowed paths (72 pages plus this team file), and `git diff --check` passed. The
    latest gate report `~/dev/tochnog-factory/reports/w11-team-f-q1.txt` records GATE PASS on `fe91d3cf` (strict
    0, examples 0 failed, overlap 0). The three post-fix checks above were run directly by me. The orchestrator's
    post-tester full docs gate on the new HEAD is still pending, as required by the role protocol; I did not run
    `scripts/factory/gate.sh` or `scripts/factory/docs_gate.sh`.
  - Native assessment of the uncommitted correction diff: passive (`non_executable_only`), reviewDue false;
    parent structural readback completed. No failed checks remain. The only pending check is the orchestrator's
    post-tester gate described in WF5.
  STATUS: done
- 2026-12-25 21:30 (orchestrator): tester r1 (Kimi) PASS WF1-WF5, 25 pages corrected. Docs gate w11-team-f-f1: GATE PASS (/home/jtorreci/dev/tochnog-factory/reports/w11-team-f-f1.txt). Merged into port/integration.
