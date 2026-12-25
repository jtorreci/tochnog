# Wave 11, team E: keyword reference rewrite, Groundflow and other fields; Checks and diagnostics; Solvers and control, first part

Branch `port/w11-team-e`, based on `port/integration`. Rules: `odd/factory/RULES.md` with the overrides below.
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

ProjectDocs/manual-user/condif_convection_edge_normal.md
ProjectDocs/manual-user/condif_heat_edge_normal.md
ProjectDocs/manual-user/condif_heat_volume.md
ProjectDocs/manual-user/condif_radiation_edge_normal.md
ProjectDocs/manual-user/control_groundflow_consolidation_apply.md
ProjectDocs/manual-user/control_groundflow_nonsaturated_apply.md
ProjectDocs/manual-user/control_groundflow_seepage_apply.md
ProjectDocs/manual-user/groundflow_apply.md
ProjectDocs/manual-user/groundflow_consolidation_apply.md
ProjectDocs/manual-user/groundflow_flux_edge_normal.md
ProjectDocs/manual-user/groundflow_nonsaturated_apply.md
ProjectDocs/manual-user/groundflow_phreatic_level.md
ProjectDocs/manual-user/groundflow_phreatic_level_multiple.md
ProjectDocs/manual-user/groundflow_phreatic_level_static.md
ProjectDocs/manual-user/groundflow_phreatic_only.md
ProjectDocs/manual-user/groundflow_pore_pressure_groups.md
ProjectDocs/manual-user/groundflow_pressure_atmospheric.md
ProjectDocs/manual-user/groundflow_pressure_factor.md
ProjectDocs/manual-user/groundflow_pressure_gradient.md
ProjectDocs/manual-user/groundflow_seepage_eps.md
ProjectDocs/manual-user/groundflow_seepage_geometry.md
ProjectDocs/manual-user/groundflow_seepage_node.md
ProjectDocs/manual-user/groundflow_total_pressure_limit.md
ProjectDocs/manual-user/groundflow_velocity_sign.md
ProjectDocs/manual-user/group_condif_conductivity.md
ProjectDocs/manual-user/group_groundflow_consolidation_apply.md
ProjectDocs/manual-user/group_groundflow_expansion.md
ProjectDocs/manual-user/group_groundflow_nonsaturated_eps_permeability.md
ProjectDocs/manual-user/group_groundflow_nonsaturated_vangenuchten.md
ProjectDocs/manual-user/group_groundflow_permeability.md
ProjectDocs/manual-user/group_groundflow_permeability_vertical_stress.md
ProjectDocs/manual-user/group_groundflow_total_pressure_tension.md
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
ProjectDocs/manual-user/control_check_data.md
ProjectDocs/manual-user/error_exit_output.md
ProjectDocs/manual-user/area_element_group.md
ProjectDocs/manual-user/area_element_group_sequence_no_selectors.md
ProjectDocs/manual-user/axisymmetric_edge_load.md
ProjectDocs/manual-user/bicg_zero_diagonal.md
ProjectDocs/manual-user/change_dataitem_geometry.md
ProjectDocs/manual-user/change_dataitem_time_method.md
ProjectDocs/manual-user/control_bounda_relax.md
ProjectDocs/manual-user/control_change_dataitem_apply.md
ProjectDocs/manual-user/control_contact_apply.md
ProjectDocs/manual-user/control_data_activate.md
ProjectDocs/manual-user/control_data_arithmetic.md
ProjectDocs/manual-user/control_data_copy.md
ProjectDocs/manual-user/control_data_copy_index.md
ProjectDocs/manual-user/control_dependency_apply.md
ProjectDocs/manual-user/control_distribute.md
ProjectDocs/manual-user/control_element_group.md
ProjectDocs/manual-user/control_element_group_apply.md
ProjectDocs/manual-user/control_input.md
ProjectDocs/manual-user/control_materi_updated_apply.md
ProjectDocs/manual-user/control_post_element_force.md
odd/factory/w11-team-e.md

## Gate commands

    python3 scripts/docs/check_pages.py --strict ProjectDocs/manual-user/condif_convection_edge_normal.md ProjectDocs/manual-user/condif_heat_edge_normal.md ProjectDocs/manual-user/condif_heat_volume.md ProjectDocs/manual-user/condif_radiation_edge_normal.md ProjectDocs/manual-user/control_groundflow_consolidation_apply.md ProjectDocs/manual-user/control_groundflow_nonsaturated_apply.md ProjectDocs/manual-user/control_groundflow_seepage_apply.md ProjectDocs/manual-user/groundflow_apply.md ProjectDocs/manual-user/groundflow_consolidation_apply.md ProjectDocs/manual-user/groundflow_flux_edge_normal.md ProjectDocs/manual-user/groundflow_nonsaturated_apply.md ProjectDocs/manual-user/groundflow_phreatic_level.md ProjectDocs/manual-user/groundflow_phreatic_level_multiple.md ProjectDocs/manual-user/groundflow_phreatic_level_static.md ProjectDocs/manual-user/groundflow_phreatic_only.md ProjectDocs/manual-user/groundflow_pore_pressure_groups.md ProjectDocs/manual-user/groundflow_pressure_atmospheric.md ProjectDocs/manual-user/groundflow_pressure_factor.md ProjectDocs/manual-user/groundflow_pressure_gradient.md ProjectDocs/manual-user/groundflow_seepage_eps.md ProjectDocs/manual-user/groundflow_seepage_geometry.md ProjectDocs/manual-user/groundflow_seepage_node.md ProjectDocs/manual-user/groundflow_total_pressure_limit.md ProjectDocs/manual-user/groundflow_velocity_sign.md ProjectDocs/manual-user/group_condif_conductivity.md ProjectDocs/manual-user/group_groundflow_consolidation_apply.md ProjectDocs/manual-user/group_groundflow_expansion.md ProjectDocs/manual-user/group_groundflow_nonsaturated_eps_permeability.md ProjectDocs/manual-user/group_groundflow_nonsaturated_vangenuchten.md ProjectDocs/manual-user/group_groundflow_permeability.md ProjectDocs/manual-user/group_groundflow_permeability_vertical_stress.md ProjectDocs/manual-user/group_groundflow_total_pressure_tension.md ProjectDocs/manual-user/check_data.md ProjectDocs/manual-user/check_element_node.md ProjectDocs/manual-user/check_element_shape.md ProjectDocs/manual-user/check_error.md ProjectDocs/manual-user/check_memory.md ProjectDocs/manual-user/check_memory_usage.md ProjectDocs/manual-user/check_nan.md ProjectDocs/manual-user/check_solver.md ProjectDocs/manual-user/check_target.md ProjectDocs/manual-user/check_used.md ProjectDocs/manual-user/check_warning.md ProjectDocs/manual-user/control_check_data.md ProjectDocs/manual-user/error_exit_output.md ProjectDocs/manual-user/area_element_group.md ProjectDocs/manual-user/area_element_group_sequence_no_selectors.md ProjectDocs/manual-user/axisymmetric_edge_load.md ProjectDocs/manual-user/bicg_zero_diagonal.md ProjectDocs/manual-user/change_dataitem_geometry.md ProjectDocs/manual-user/change_dataitem_time_method.md ProjectDocs/manual-user/control_bounda_relax.md ProjectDocs/manual-user/control_change_dataitem_apply.md ProjectDocs/manual-user/control_contact_apply.md ProjectDocs/manual-user/control_data_activate.md ProjectDocs/manual-user/control_data_arithmetic.md ProjectDocs/manual-user/control_data_copy.md ProjectDocs/manual-user/control_data_copy_index.md ProjectDocs/manual-user/control_dependency_apply.md ProjectDocs/manual-user/control_distribute.md ProjectDocs/manual-user/control_element_group.md ProjectDocs/manual-user/control_element_group_apply.md ProjectDocs/manual-user/control_input.md ProjectDocs/manual-user/control_materi_updated_apply.md ProjectDocs/manual-user/control_post_element_force.md
    python3 scripts/docs/run_examples.py ProjectDocs/manual-user/condif_convection_edge_normal.md ProjectDocs/manual-user/condif_heat_edge_normal.md ProjectDocs/manual-user/condif_heat_volume.md ProjectDocs/manual-user/condif_radiation_edge_normal.md ProjectDocs/manual-user/control_groundflow_consolidation_apply.md ProjectDocs/manual-user/control_groundflow_nonsaturated_apply.md ProjectDocs/manual-user/control_groundflow_seepage_apply.md ProjectDocs/manual-user/groundflow_apply.md ProjectDocs/manual-user/groundflow_consolidation_apply.md ProjectDocs/manual-user/groundflow_flux_edge_normal.md ProjectDocs/manual-user/groundflow_nonsaturated_apply.md ProjectDocs/manual-user/groundflow_phreatic_level.md ProjectDocs/manual-user/groundflow_phreatic_level_multiple.md ProjectDocs/manual-user/groundflow_phreatic_level_static.md ProjectDocs/manual-user/groundflow_phreatic_only.md ProjectDocs/manual-user/groundflow_pore_pressure_groups.md ProjectDocs/manual-user/groundflow_pressure_atmospheric.md ProjectDocs/manual-user/groundflow_pressure_factor.md ProjectDocs/manual-user/groundflow_pressure_gradient.md ProjectDocs/manual-user/groundflow_seepage_eps.md ProjectDocs/manual-user/groundflow_seepage_geometry.md ProjectDocs/manual-user/groundflow_seepage_node.md ProjectDocs/manual-user/groundflow_total_pressure_limit.md ProjectDocs/manual-user/groundflow_velocity_sign.md ProjectDocs/manual-user/group_condif_conductivity.md ProjectDocs/manual-user/group_groundflow_consolidation_apply.md ProjectDocs/manual-user/group_groundflow_expansion.md ProjectDocs/manual-user/group_groundflow_nonsaturated_eps_permeability.md ProjectDocs/manual-user/group_groundflow_nonsaturated_vangenuchten.md ProjectDocs/manual-user/group_groundflow_permeability.md ProjectDocs/manual-user/group_groundflow_permeability_vertical_stress.md ProjectDocs/manual-user/group_groundflow_total_pressure_tension.md ProjectDocs/manual-user/check_data.md ProjectDocs/manual-user/check_element_node.md ProjectDocs/manual-user/check_element_shape.md ProjectDocs/manual-user/check_error.md ProjectDocs/manual-user/check_memory.md ProjectDocs/manual-user/check_memory_usage.md ProjectDocs/manual-user/check_nan.md ProjectDocs/manual-user/check_solver.md ProjectDocs/manual-user/check_target.md ProjectDocs/manual-user/check_used.md ProjectDocs/manual-user/check_warning.md ProjectDocs/manual-user/control_check_data.md ProjectDocs/manual-user/error_exit_output.md ProjectDocs/manual-user/area_element_group.md ProjectDocs/manual-user/area_element_group_sequence_no_selectors.md ProjectDocs/manual-user/axisymmetric_edge_load.md ProjectDocs/manual-user/bicg_zero_diagonal.md ProjectDocs/manual-user/change_dataitem_geometry.md ProjectDocs/manual-user/change_dataitem_time_method.md ProjectDocs/manual-user/control_bounda_relax.md ProjectDocs/manual-user/control_change_dataitem_apply.md ProjectDocs/manual-user/control_contact_apply.md ProjectDocs/manual-user/control_data_activate.md ProjectDocs/manual-user/control_data_arithmetic.md ProjectDocs/manual-user/control_data_copy.md ProjectDocs/manual-user/control_data_copy_index.md ProjectDocs/manual-user/control_dependency_apply.md ProjectDocs/manual-user/control_distribute.md ProjectDocs/manual-user/control_element_group.md ProjectDocs/manual-user/control_element_group_apply.md ProjectDocs/manual-user/control_input.md ProjectDocs/manual-user/control_materi_updated_apply.md ProjectDocs/manual-user/control_post_element_force.md
    python3 scripts/docs/check_pro_overlap.py ProjectDocs/manual-user/condif_convection_edge_normal.md ProjectDocs/manual-user/condif_heat_edge_normal.md ProjectDocs/manual-user/condif_heat_volume.md ProjectDocs/manual-user/condif_radiation_edge_normal.md ProjectDocs/manual-user/control_groundflow_consolidation_apply.md ProjectDocs/manual-user/control_groundflow_nonsaturated_apply.md ProjectDocs/manual-user/control_groundflow_seepage_apply.md ProjectDocs/manual-user/groundflow_apply.md ProjectDocs/manual-user/groundflow_consolidation_apply.md ProjectDocs/manual-user/groundflow_flux_edge_normal.md ProjectDocs/manual-user/groundflow_nonsaturated_apply.md ProjectDocs/manual-user/groundflow_phreatic_level.md ProjectDocs/manual-user/groundflow_phreatic_level_multiple.md ProjectDocs/manual-user/groundflow_phreatic_level_static.md ProjectDocs/manual-user/groundflow_phreatic_only.md ProjectDocs/manual-user/groundflow_pore_pressure_groups.md ProjectDocs/manual-user/groundflow_pressure_atmospheric.md ProjectDocs/manual-user/groundflow_pressure_factor.md ProjectDocs/manual-user/groundflow_pressure_gradient.md ProjectDocs/manual-user/groundflow_seepage_eps.md ProjectDocs/manual-user/groundflow_seepage_geometry.md ProjectDocs/manual-user/groundflow_seepage_node.md ProjectDocs/manual-user/groundflow_total_pressure_limit.md ProjectDocs/manual-user/groundflow_velocity_sign.md ProjectDocs/manual-user/group_condif_conductivity.md ProjectDocs/manual-user/group_groundflow_consolidation_apply.md ProjectDocs/manual-user/group_groundflow_expansion.md ProjectDocs/manual-user/group_groundflow_nonsaturated_eps_permeability.md ProjectDocs/manual-user/group_groundflow_nonsaturated_vangenuchten.md ProjectDocs/manual-user/group_groundflow_permeability.md ProjectDocs/manual-user/group_groundflow_permeability_vertical_stress.md ProjectDocs/manual-user/group_groundflow_total_pressure_tension.md ProjectDocs/manual-user/check_data.md ProjectDocs/manual-user/check_element_node.md ProjectDocs/manual-user/check_element_shape.md ProjectDocs/manual-user/check_error.md ProjectDocs/manual-user/check_memory.md ProjectDocs/manual-user/check_memory_usage.md ProjectDocs/manual-user/check_nan.md ProjectDocs/manual-user/check_solver.md ProjectDocs/manual-user/check_target.md ProjectDocs/manual-user/check_used.md ProjectDocs/manual-user/check_warning.md ProjectDocs/manual-user/control_check_data.md ProjectDocs/manual-user/error_exit_output.md ProjectDocs/manual-user/area_element_group.md ProjectDocs/manual-user/area_element_group_sequence_no_selectors.md ProjectDocs/manual-user/axisymmetric_edge_load.md ProjectDocs/manual-user/bicg_zero_diagonal.md ProjectDocs/manual-user/change_dataitem_geometry.md ProjectDocs/manual-user/change_dataitem_time_method.md ProjectDocs/manual-user/control_bounda_relax.md ProjectDocs/manual-user/control_change_dataitem_apply.md ProjectDocs/manual-user/control_contact_apply.md ProjectDocs/manual-user/control_data_activate.md ProjectDocs/manual-user/control_data_arithmetic.md ProjectDocs/manual-user/control_data_copy.md ProjectDocs/manual-user/control_data_copy_index.md ProjectDocs/manual-user/control_dependency_apply.md ProjectDocs/manual-user/control_distribute.md ProjectDocs/manual-user/control_element_group.md ProjectDocs/manual-user/control_element_group_apply.md ProjectDocs/manual-user/control_input.md ProjectDocs/manual-user/control_materi_updated_apply.md ProjectDocs/manual-user/control_post_element_force.md

## Acceptance criteria

- WE1: every listed page has only the canonical headings in order, in English, with no development history
  outside `## History`; `check_pages.py --strict` reports 0 errors.
- WE2: every page's description, syntax, parameters and defaults match `db_records.cc` and the reading
  routines, which the page names.
- WE3: every page has an example that runs (`run_examples.py` 0 failures).
- WE4: `check_pro_overlap.py` reports 0 shared runs on every listed page.
- WE5: no file outside the allowed surfaces changes, and the docs gate passes.

## Log

- coder 2026-12-25 19:46 commit 5751cc09: progress, slice 1 (pages 1-10) rewritten and committed; `check_pages.py --strict`: 0 errors; `run_examples.py`: 10 run, 0 failed; `check_pro_overlap.py`: 0 shared runs. Corrected the heat-edge `_node` semantics to per-node filtering and documented `control_groundflow_seepage_apply` as parsed but not consumed. The remaining 55 pages are pending.
  STATUS: done
- coder 2026-12-25 19:50 commit 7a0c5774: progress, slice 2 (pages 11-20) rewritten and committed; `check_pages.py --strict`: 0 errors; `run_examples.py`: 10 run, 0 failed after correcting two invalid `post_calcul` combinations and removing permeability from the no-pressure-unknown static example; `check_pro_overlap.py`: 0 shared runs. Documented the pressure-dependent behavior of static levels and the unfilled `groundflow_pressure_gradient` dofs. The remaining 45 pages are pending.
  STATUS: done
- coder 2026-12-25 19:59 commit c8d934c6: progress, slice 3 (pages 21-32) rewritten by a bounded worker and reviewed by the parent, plus numerical-example corrections in pages 16, 18 and 20; cumulative checks on pages 1-32: `check_pages.py --strict` 0 errors, `run_examples.py` 32 run/0 failed, `check_pro_overlap.py` 0 shared runs. Documented the node-seepage and expansion records as partial, the group consolidation `-no`-only semantics, and the internal plastic-strain eigenvalue calculation. Parent review added explicit high total-pressure limits where examples claim nonzero velocity or uncapped pressure. Source issues outside the allowed surfaces for orchestrator triage: possible uninitialized `pe` in `groundfl.cc` `groundflow()` without base permeability, and a suspicious `fixed_length` assignment for `GROUP_GROUNDFLOW_PERMEABILITY_NONLINEAR_PARAMETERS` in `db_records.cc`. The remaining 33 pages are pending.
  STATUS: done
- coder 2026-12-25 20:07 commit 5a3f5b60: progress, slice 4 (pages 33-45) rewritten by a bounded worker and reviewed by the parent; `check_pages.py --strict`: 0 errors; `run_examples.py`: 13 run, 0 failed; `check_pro_overlap.py`: 0 shared runs. Parent review corrected an overgeneralization about equal Gauss weights. Documented the late unread `check_memory_usage_result`, the `print_database_calculation` interaction that can make `check_used` report all items used, and stop-path limits for `.dbs`/error GiD output. Source issue outside scope: an `exit_tn_on_error()` stop before start geometry with `materi_displacement` can fail while printing `node_dof`, suppressing both snapshots. Outside-scope documentation issues: `ProjectDocs/manual-developer/check_solver.md` names the stale `so.cc` implementation instead of `so_linear.cc`, and the user README `check_target` entry says targets are neglected even though they are still evaluated. The remaining 20 pages are pending.
  STATUS: done
- coder 2026-12-25 20:15 commit e111e0c5: progress, slice 5 (pages 46-55) rewritten by a bounded worker and reviewed by the parent; `check_pages.py --strict`: 0 errors; `run_examples.py`: 10 run, 0 failed after the worker corrected the initial area/axisymmetric examples; `check_pro_overlap.py`: 0 shared runs. Parent review restored the filename-matching sequence title, removed Professional-mechanism prose from the parse-only relaxation page, and clarified database output. Verified that selectorless sequence records perform no re-grouping in `group.cc`. Outside scope: the user README, developer page and convergence tracker still claim a selectorless group transition; `change_dataitem_geometry` passes its record enum as the geometry projection type, so closed entities select their ring unless `-project_inside` is set. The remaining 10 pages are pending.
  STATUS: done
- coder 2026-12-25 20:23 commit 4ee49d3d: completed slice 6 (pages 56-65) and the full 65-page unit. Final local checks: `check_pages.py --strict` 65 pages/0 errors; `run_examples.py` 65 complete examples/0 failed; `check_pro_overlap.py` 65 pages/0 shared runs. Custom structural readback confirmed filename-matching H1 titles, required headings in order, Status lines, one example per page, and 66 committed paths all inside the allowed surfaces (65 pages plus this Log). `git diff --check` passes. Native assessment: passive risk, structural readback only, no independent verifier required. WE5's factory docs gate was not run by rule; its report remains for the orchestrator. Additional outside-scope stale developer pages for `control_data_arithmetic`, `control_dependency_apply`, and the two `control_element_group*` pages were identified by the worker and left unchanged.
  STATUS: done
- 2026-12-25 20:35 (orchestrator): coder r2 reviewed (65 of 65 pages; r1 never started because run_role.sh accepted only teams a-d). Docs gate w11-team-e-q1: GATE PASS (strict 0 errors, 65 examples 0 failed, pro-overlap 0). Report ~/dev/tochnog-factory/reports/w11-team-e-q1.txt. Tester round 1 launched.
- 2026-12-25 21:10 (orchestrator): tester r1 (MiniMax) exited 0 after 30 min with 12 corrected pages left uncommitted and no verdict in this Log. The orchestrator reviewed the diff (required geometry companion records, record length rules, divergence row ids, Professional wording) and committed it as 84f0650f. Tester round 2 (Kimi) launched to finish the review and record the verdicts W E1-W E5.
- tester 2026-12-25 21:49 commit 8f4e536b: progress, round 2 independent review of the 65-page diff against `db_records.cc` and the reading routines is under way. On current HEAD I ran `check_pages.py --strict` (65 pages, 0 errors), `run_examples.py` (65 run, 0 failed), and `check_pro_overlap.py` (65 pages, 0 shared prose). The latest factory report is `~/dev/tochnog-factory/reports/w11-team-e-q1.txt`, GATE PASS at 6403e6c9, before the round 1 corrections in 84f0650f. Source review found additional factual issues; I am confirming and correcting the in-surface pages before giving verdicts.
  STATUS: done
- tester 2026-12-25 21:59 commit 494e3b37: completed round 2. Reviewed all 65 pages against `db_records.cc` and their reading routines and corrected 38 pages: edge-selector semantics, required unknowns and dimensions, phreatic-level lookup and syntax, the shipped user-routine stub, seepage behavior, van Genuchten capacity sign, group-copy length rules, solver thresholds, control companion layouts, function names, and Professional difference text. Final checks on the corrected tree: `check_pages.py --strict` 65 pages/0 errors; `run_examples.py` 65 run/0 failed; `check_pro_overlap.py` 65 pages/0 shared prose; `git diff --check` clean; surface readback 66 changed paths (65 pages plus this Log), 0 outside. Native assessment: passive, structural parent readback completed, no independent verifier required.
  - WE1: PASS. Strict checking reports 0 errors on all 65 pages; parent readback found canonical ordered headings, English reference text, and history confined to `## History`.
  - WE2: PASS. The source review covered every page and the 38-page correction commit resolves the confirmed code/documentation mismatches found in round 2.
  - WE3: PASS. I ran `run_examples.py` on the final corrected tree: 65 examples, 0 failures.
  - WE4: PASS. I ran `check_pro_overlap.py` on the final corrected tree: 65 pages, 0 shared prose.
  - WE5: PASS for the allowed-surface check and the latest available factory gate. The branch has 0 paths outside the allowed surfaces. Report `~/dev/tochnog-factory/reports/w11-team-e-q1.txt` is GATE PASS at 6403e6c9; it predates 84f0650f and 494e3b37. The final corrected tree passes all three component commands above, but the orchestrator still needs to run the post-tester docs gate. I ran neither factory gate script.
  - Outside-surface follow-ups for the orchestrator: add divergence rows for the `groundflow_phreatic_only` group-type error, selectorless `area_element_group_sequence` behavior, and destructive `control_data_activate -no` / no-op later `-yes`; reconcile the `ERROR-EXIT-PRINT` row's "data part" wording with the actual GiD-ready/no-node/parallel/target conditions; triage why `check.cc` requires `groundflow_pressure` for multiple phreatic levels even though `groundfl.cc` contains a mechanics-only `_static -yes` branch. The parse-only `groundflow_pressure_gradient` and `group_groundflow_expansion` pages also need Professional comparison before deciding whether new divergence rows are required.
  STATUS: done
- 2026-12-25 22:10 (orchestrator): tester r2 (Kimi) PASS WE1-WE5, 38 pages corrected. Docs gate w11-team-e-f2 on the final tree: GATE PASS (/home/jtorreci/dev/tochnog-factory/reports/w11-team-e-f2.txt). Merged into port/integration.
