# Wave 11, team D: keyword reference rewrite, Materials and constitutive models, second half

Branch `port/w11-team-d`, based on `port/integration`. Rules: `odd/factory/RULES.md` with the overrides below.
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

- `group_materi_plasti_visco_power.md` still describes a legacy third value (wave 10 team D).
- `materi_strain_plasti_druckprag.md` has Spanish headings (wave 10 team D).
- `strain_settlement_parameters.md` describes one vertical creep addition, but the current routine adds it twice (wave 10 team C); describe what the code does and report the defect in your Log.

## Allowed edit surfaces

ProjectDocs/manual-user/group_materi_plasti_visco_exponential.md
ProjectDocs/manual-user/group_materi_plasti_visco_exponential_name.md
ProjectDocs/manual-user/group_materi_plasti_visco_power.md
ProjectDocs/manual-user/group_materi_plasti_visco_power_name.md
ProjectDocs/manual-user/group_materi_stokes.md
ProjectDocs/manual-user/group_materi_stress_null.md
ProjectDocs/manual-user/group_materi_umat_pardiso_decompose.md
ProjectDocs/manual-user/group_materi_undrained_capacity.md
ProjectDocs/manual-user/group_materi_viscosity.md
ProjectDocs/manual-user/group_plasti_apply.md
ProjectDocs/manual-user/group_truss_elasti_elongation_force_diagram.md
ProjectDocs/manual-user/group_truss_expansion.md
ProjectDocs/manual-user/integration_quadrature_and_stress_recovery.md
ProjectDocs/manual-user/materi_acceleration.md
ProjectDocs/manual-user/materi_damage_apply.md
ProjectDocs/manual-user/materi_damage_effective_stress.md
ProjectDocs/manual-user/materi_displacement_relative.md
ProjectDocs/manual-user/materi_dynamic.md
ProjectDocs/manual-user/materi_elasti_young_power_apply.md
ProjectDocs/manual-user/materi_failure_apply.md
ProjectDocs/manual-user/materi_history_variable.md
ProjectDocs/manual-user/materi_plasti_camclay_history.md
ProjectDocs/manual-user/materi_plasti_cap1_history.md
ProjectDocs/manual-user/materi_plasti_diprisco_history.md
ProjectDocs/manual-user/materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history.md
ProjectDocs/manual-user/materi_plasti_hardsoil_history.md
ProjectDocs/manual-user/materi_plasti_hypo_history.md
ProjectDocs/manual-user/materi_plasti_hypo_substepping.md
ProjectDocs/manual-user/materi_plasti_hypo_substepping_order.md
ProjectDocs/manual-user/materi_plasti_kappa.md
ProjectDocs/manual-user/materi_plasti_kappa_shear.md
ProjectDocs/manual-user/materi_plasti_maximum_iterations.md
ProjectDocs/manual-user/materi_plasti_phimob.md
ProjectDocs/manual-user/materi_plasti_rho.md
ProjectDocs/manual-user/materi_plasti_tension_apply.md
ProjectDocs/manual-user/materi_plasti_visco_apply.md
ProjectDocs/manual-user/materi_strain_energy.md
ProjectDocs/manual-user/materi_strain_plasti_camclay.md
ProjectDocs/manual-user/materi_strain_plasti_cap.md
ProjectDocs/manual-user/materi_strain_plasti_compression.md
ProjectDocs/manual-user/materi_strain_plasti_diprisco.md
ProjectDocs/manual-user/materi_strain_plasti_druckprag.md
ProjectDocs/manual-user/materi_strain_plasti_generalised_non_associate_cam_clay_for_bonded_soils.md
ProjectDocs/manual-user/materi_strain_plasti_hardsoil.md
ProjectDocs/manual-user/materi_strain_plasti_mohr_coul.md
ProjectDocs/manual-user/materi_strain_plasti_tension.md
ProjectDocs/manual-user/materi_strain_plasti_vonmises.md
ProjectDocs/manual-user/materi_strain_total_compression_kappa.md
ProjectDocs/manual-user/materi_strain_total_kappa.md
ProjectDocs/manual-user/materi_strain_total_shear_kappa.md
ProjectDocs/manual-user/materi_strain_total_tension_kappa.md
ProjectDocs/manual-user/materi_stress_pressure_history.md
ProjectDocs/manual-user/nodal_strain_recovery.md
ProjectDocs/manual-user/nodal_stress_post_solve_sync.md
ProjectDocs/manual-user/nodal_stress_recovery.md
ProjectDocs/manual-user/nonlocal.md
ProjectDocs/manual-user/plasti_apply.md
ProjectDocs/manual-user/plasti_flow_direction.md
ProjectDocs/manual-user/slide_plasti_friction.md
ProjectDocs/manual-user/strain_settlement_parameters.md
ProjectDocs/manual-user/strain_volume_element.md
odd/factory/w11-team-d.md

## Gate commands

    python3 scripts/docs/check_pages.py --strict ProjectDocs/manual-user/group_materi_plasti_visco_exponential.md ProjectDocs/manual-user/group_materi_plasti_visco_exponential_name.md ProjectDocs/manual-user/group_materi_plasti_visco_power.md ProjectDocs/manual-user/group_materi_plasti_visco_power_name.md ProjectDocs/manual-user/group_materi_stokes.md ProjectDocs/manual-user/group_materi_stress_null.md ProjectDocs/manual-user/group_materi_umat_pardiso_decompose.md ProjectDocs/manual-user/group_materi_undrained_capacity.md ProjectDocs/manual-user/group_materi_viscosity.md ProjectDocs/manual-user/group_plasti_apply.md ProjectDocs/manual-user/group_truss_elasti_elongation_force_diagram.md ProjectDocs/manual-user/group_truss_expansion.md ProjectDocs/manual-user/integration_quadrature_and_stress_recovery.md ProjectDocs/manual-user/materi_acceleration.md ProjectDocs/manual-user/materi_damage_apply.md ProjectDocs/manual-user/materi_damage_effective_stress.md ProjectDocs/manual-user/materi_displacement_relative.md ProjectDocs/manual-user/materi_dynamic.md ProjectDocs/manual-user/materi_elasti_young_power_apply.md ProjectDocs/manual-user/materi_failure_apply.md ProjectDocs/manual-user/materi_history_variable.md ProjectDocs/manual-user/materi_plasti_camclay_history.md ProjectDocs/manual-user/materi_plasti_cap1_history.md ProjectDocs/manual-user/materi_plasti_diprisco_history.md ProjectDocs/manual-user/materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history.md ProjectDocs/manual-user/materi_plasti_hardsoil_history.md ProjectDocs/manual-user/materi_plasti_hypo_history.md ProjectDocs/manual-user/materi_plasti_hypo_substepping.md ProjectDocs/manual-user/materi_plasti_hypo_substepping_order.md ProjectDocs/manual-user/materi_plasti_kappa.md ProjectDocs/manual-user/materi_plasti_kappa_shear.md ProjectDocs/manual-user/materi_plasti_maximum_iterations.md ProjectDocs/manual-user/materi_plasti_phimob.md ProjectDocs/manual-user/materi_plasti_rho.md ProjectDocs/manual-user/materi_plasti_tension_apply.md ProjectDocs/manual-user/materi_plasti_visco_apply.md ProjectDocs/manual-user/materi_strain_energy.md ProjectDocs/manual-user/materi_strain_plasti_camclay.md ProjectDocs/manual-user/materi_strain_plasti_cap.md ProjectDocs/manual-user/materi_strain_plasti_compression.md ProjectDocs/manual-user/materi_strain_plasti_diprisco.md ProjectDocs/manual-user/materi_strain_plasti_druckprag.md ProjectDocs/manual-user/materi_strain_plasti_generalised_non_associate_cam_clay_for_bonded_soils.md ProjectDocs/manual-user/materi_strain_plasti_hardsoil.md ProjectDocs/manual-user/materi_strain_plasti_mohr_coul.md ProjectDocs/manual-user/materi_strain_plasti_tension.md ProjectDocs/manual-user/materi_strain_plasti_vonmises.md ProjectDocs/manual-user/materi_strain_total_compression_kappa.md ProjectDocs/manual-user/materi_strain_total_kappa.md ProjectDocs/manual-user/materi_strain_total_shear_kappa.md ProjectDocs/manual-user/materi_strain_total_tension_kappa.md ProjectDocs/manual-user/materi_stress_pressure_history.md ProjectDocs/manual-user/nodal_strain_recovery.md ProjectDocs/manual-user/nodal_stress_post_solve_sync.md ProjectDocs/manual-user/nodal_stress_recovery.md ProjectDocs/manual-user/nonlocal.md ProjectDocs/manual-user/plasti_apply.md ProjectDocs/manual-user/plasti_flow_direction.md ProjectDocs/manual-user/slide_plasti_friction.md ProjectDocs/manual-user/strain_settlement_parameters.md ProjectDocs/manual-user/strain_volume_element.md
    python3 scripts/docs/run_examples.py ProjectDocs/manual-user/group_materi_plasti_visco_exponential.md ProjectDocs/manual-user/group_materi_plasti_visco_exponential_name.md ProjectDocs/manual-user/group_materi_plasti_visco_power.md ProjectDocs/manual-user/group_materi_plasti_visco_power_name.md ProjectDocs/manual-user/group_materi_stokes.md ProjectDocs/manual-user/group_materi_stress_null.md ProjectDocs/manual-user/group_materi_umat_pardiso_decompose.md ProjectDocs/manual-user/group_materi_undrained_capacity.md ProjectDocs/manual-user/group_materi_viscosity.md ProjectDocs/manual-user/group_plasti_apply.md ProjectDocs/manual-user/group_truss_elasti_elongation_force_diagram.md ProjectDocs/manual-user/group_truss_expansion.md ProjectDocs/manual-user/integration_quadrature_and_stress_recovery.md ProjectDocs/manual-user/materi_acceleration.md ProjectDocs/manual-user/materi_damage_apply.md ProjectDocs/manual-user/materi_damage_effective_stress.md ProjectDocs/manual-user/materi_displacement_relative.md ProjectDocs/manual-user/materi_dynamic.md ProjectDocs/manual-user/materi_elasti_young_power_apply.md ProjectDocs/manual-user/materi_failure_apply.md ProjectDocs/manual-user/materi_history_variable.md ProjectDocs/manual-user/materi_plasti_camclay_history.md ProjectDocs/manual-user/materi_plasti_cap1_history.md ProjectDocs/manual-user/materi_plasti_diprisco_history.md ProjectDocs/manual-user/materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history.md ProjectDocs/manual-user/materi_plasti_hardsoil_history.md ProjectDocs/manual-user/materi_plasti_hypo_history.md ProjectDocs/manual-user/materi_plasti_hypo_substepping.md ProjectDocs/manual-user/materi_plasti_hypo_substepping_order.md ProjectDocs/manual-user/materi_plasti_kappa.md ProjectDocs/manual-user/materi_plasti_kappa_shear.md ProjectDocs/manual-user/materi_plasti_maximum_iterations.md ProjectDocs/manual-user/materi_plasti_phimob.md ProjectDocs/manual-user/materi_plasti_rho.md ProjectDocs/manual-user/materi_plasti_tension_apply.md ProjectDocs/manual-user/materi_plasti_visco_apply.md ProjectDocs/manual-user/materi_strain_energy.md ProjectDocs/manual-user/materi_strain_plasti_camclay.md ProjectDocs/manual-user/materi_strain_plasti_cap.md ProjectDocs/manual-user/materi_strain_plasti_compression.md ProjectDocs/manual-user/materi_strain_plasti_diprisco.md ProjectDocs/manual-user/materi_strain_plasti_druckprag.md ProjectDocs/manual-user/materi_strain_plasti_generalised_non_associate_cam_clay_for_bonded_soils.md ProjectDocs/manual-user/materi_strain_plasti_hardsoil.md ProjectDocs/manual-user/materi_strain_plasti_mohr_coul.md ProjectDocs/manual-user/materi_strain_plasti_tension.md ProjectDocs/manual-user/materi_strain_plasti_vonmises.md ProjectDocs/manual-user/materi_strain_total_compression_kappa.md ProjectDocs/manual-user/materi_strain_total_kappa.md ProjectDocs/manual-user/materi_strain_total_shear_kappa.md ProjectDocs/manual-user/materi_strain_total_tension_kappa.md ProjectDocs/manual-user/materi_stress_pressure_history.md ProjectDocs/manual-user/nodal_strain_recovery.md ProjectDocs/manual-user/nodal_stress_post_solve_sync.md ProjectDocs/manual-user/nodal_stress_recovery.md ProjectDocs/manual-user/nonlocal.md ProjectDocs/manual-user/plasti_apply.md ProjectDocs/manual-user/plasti_flow_direction.md ProjectDocs/manual-user/slide_plasti_friction.md ProjectDocs/manual-user/strain_settlement_parameters.md ProjectDocs/manual-user/strain_volume_element.md
    python3 scripts/docs/check_pro_overlap.py ProjectDocs/manual-user/group_materi_plasti_visco_exponential.md ProjectDocs/manual-user/group_materi_plasti_visco_exponential_name.md ProjectDocs/manual-user/group_materi_plasti_visco_power.md ProjectDocs/manual-user/group_materi_plasti_visco_power_name.md ProjectDocs/manual-user/group_materi_stokes.md ProjectDocs/manual-user/group_materi_stress_null.md ProjectDocs/manual-user/group_materi_umat_pardiso_decompose.md ProjectDocs/manual-user/group_materi_undrained_capacity.md ProjectDocs/manual-user/group_materi_viscosity.md ProjectDocs/manual-user/group_plasti_apply.md ProjectDocs/manual-user/group_truss_elasti_elongation_force_diagram.md ProjectDocs/manual-user/group_truss_expansion.md ProjectDocs/manual-user/integration_quadrature_and_stress_recovery.md ProjectDocs/manual-user/materi_acceleration.md ProjectDocs/manual-user/materi_damage_apply.md ProjectDocs/manual-user/materi_damage_effective_stress.md ProjectDocs/manual-user/materi_displacement_relative.md ProjectDocs/manual-user/materi_dynamic.md ProjectDocs/manual-user/materi_elasti_young_power_apply.md ProjectDocs/manual-user/materi_failure_apply.md ProjectDocs/manual-user/materi_history_variable.md ProjectDocs/manual-user/materi_plasti_camclay_history.md ProjectDocs/manual-user/materi_plasti_cap1_history.md ProjectDocs/manual-user/materi_plasti_diprisco_history.md ProjectDocs/manual-user/materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history.md ProjectDocs/manual-user/materi_plasti_hardsoil_history.md ProjectDocs/manual-user/materi_plasti_hypo_history.md ProjectDocs/manual-user/materi_plasti_hypo_substepping.md ProjectDocs/manual-user/materi_plasti_hypo_substepping_order.md ProjectDocs/manual-user/materi_plasti_kappa.md ProjectDocs/manual-user/materi_plasti_kappa_shear.md ProjectDocs/manual-user/materi_plasti_maximum_iterations.md ProjectDocs/manual-user/materi_plasti_phimob.md ProjectDocs/manual-user/materi_plasti_rho.md ProjectDocs/manual-user/materi_plasti_tension_apply.md ProjectDocs/manual-user/materi_plasti_visco_apply.md ProjectDocs/manual-user/materi_strain_energy.md ProjectDocs/manual-user/materi_strain_plasti_camclay.md ProjectDocs/manual-user/materi_strain_plasti_cap.md ProjectDocs/manual-user/materi_strain_plasti_compression.md ProjectDocs/manual-user/materi_strain_plasti_diprisco.md ProjectDocs/manual-user/materi_strain_plasti_druckprag.md ProjectDocs/manual-user/materi_strain_plasti_generalised_non_associate_cam_clay_for_bonded_soils.md ProjectDocs/manual-user/materi_strain_plasti_hardsoil.md ProjectDocs/manual-user/materi_strain_plasti_mohr_coul.md ProjectDocs/manual-user/materi_strain_plasti_tension.md ProjectDocs/manual-user/materi_strain_plasti_vonmises.md ProjectDocs/manual-user/materi_strain_total_compression_kappa.md ProjectDocs/manual-user/materi_strain_total_kappa.md ProjectDocs/manual-user/materi_strain_total_shear_kappa.md ProjectDocs/manual-user/materi_strain_total_tension_kappa.md ProjectDocs/manual-user/materi_stress_pressure_history.md ProjectDocs/manual-user/nodal_strain_recovery.md ProjectDocs/manual-user/nodal_stress_post_solve_sync.md ProjectDocs/manual-user/nodal_stress_recovery.md ProjectDocs/manual-user/nonlocal.md ProjectDocs/manual-user/plasti_apply.md ProjectDocs/manual-user/plasti_flow_direction.md ProjectDocs/manual-user/slide_plasti_friction.md ProjectDocs/manual-user/strain_settlement_parameters.md ProjectDocs/manual-user/strain_volume_element.md

## Acceptance criteria

- WD1: every listed page has only the canonical headings in order, in English, with no development history
  outside `## History`; `check_pages.py --strict` reports 0 errors.
- WD2: every page's description, syntax, parameters and defaults match `db_records.cc` and the reading
  routines, which the page names.
- WD3: every page has an example that runs (`run_examples.py` 0 failures).
- WD4: `check_pro_overlap.py` reports 0 shared runs on every listed page.
- WD5: no file outside the allowed surfaces changes, and the docs gate passes.

## Log
