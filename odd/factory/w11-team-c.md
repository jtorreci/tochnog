# Wave 11, team C: keyword reference rewrite, Materials and constitutive models, first half

Branch `port/w11-team-c`, based on `port/integration`. Rules: `odd/factory/RULES.md` with the overrides below.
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

- `group_materi_elasti_camclay_pressure_min.md` has Spanish headings (wave 10 team D).
- `group_materi_hyper_besseling.md` spells the reduced-polynomial record with an underscore, but `hyper_law()` consumes `group_materi_hyper_reducedpolynomial` (wave 10 team C).
- `group_materi_plasti_cap1.md` documents the parameters as `phi c`, but `plasti_rule()` and `set_stress()` consume `c phi` (wave 10 team C).

## Allowed edit surfaces

ProjectDocs/manual-user/control_materi_plasti_hardsoil_gammap_initial.md
ProjectDocs/manual-user/control_plasti_apply.md
ProjectDocs/manual-user/direct_plastic_strain.md
ProjectDocs/manual-user/element_interface_intpnt_strain_average.md
ProjectDocs/manual-user/element_interface_intpnt_stress_average.md
ProjectDocs/manual-user/element_spring_strain.md
ProjectDocs/manual-user/element_truss_strain.md
ProjectDocs/manual-user/group_beam_force_moment_plasti.md
ProjectDocs/manual-user/group_interface_materi_expansion_normal.md
ProjectDocs/manual-user/group_materi_damage_mazars.md
ProjectDocs/manual-user/group_materi_elasti_borja_tamagnini.md
ProjectDocs/manual-user/group_materi_elasti_c.md
ProjectDocs/manual-user/group_materi_elasti_camclay_pressure_min.md
ProjectDocs/manual-user/group_materi_elasti_hardsoil.md
ProjectDocs/manual-user/group_materi_elasti_k0.md
ProjectDocs/manual-user/group_materi_elasti_lade.md
ProjectDocs/manual-user/group_materi_elasti_poisson.md
ProjectDocs/manual-user/group_materi_elasti_poisson_power.md
ProjectDocs/manual-user/group_materi_elasti_shear_factor.md
ProjectDocs/manual-user/group_materi_elasti_stress_pressure_history_factor.md
ProjectDocs/manual-user/group_materi_elasti_young_power.md
ProjectDocs/manual-user/group_materi_elasti_young_user.md
ProjectDocs/manual-user/group_materi_expansion_linear.md
ProjectDocs/manual-user/group_materi_expansion_volume.md
ProjectDocs/manual-user/group_materi_failure_crunching.md
ProjectDocs/manual-user/group_materi_failure_void_fraction.md
ProjectDocs/manual-user/group_materi_history_variable_user.md
ProjectDocs/manual-user/group_materi_hyper_besseling.md
ProjectDocs/manual-user/group_materi_maxwell_chain.md
ProjectDocs/manual-user/group_materi_membrane.md
ProjectDocs/manual-user/group_materi_memory_default.md
ProjectDocs/manual-user/group_materi_memory_total_linear.md
ProjectDocs/manual-user/group_materi_memory_updated_area.md
ProjectDocs/manual-user/group_materi_memory_updated_jaumann.md
ProjectDocs/manual-user/group_materi_memory_updated_linear.md
ProjectDocs/manual-user/group_materi_plasti_bounda.md
ProjectDocs/manual-user/group_materi_plasti_camclay_incremental.md
ProjectDocs/manual-user/group_materi_plasti_cap1.md
ProjectDocs/manual-user/group_materi_plasti_cap2.md
ProjectDocs/manual-user/group_materi_plasti_diprisco_density.md
ProjectDocs/manual-user/group_materi_plasti_druckprag.md
ProjectDocs/manual-user/group_materi_plasti_element_group.md
ProjectDocs/manual-user/group_materi_plasti_element_group_factor.md
ProjectDocs/manual-user/group_materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils.md
ProjectDocs/manual-user/group_materi_plasti_hardsoil.md
ProjectDocs/manual-user/group_materi_plasti_hypo_intergranularstrain.md
ProjectDocs/manual-user/group_materi_plasti_hypo_masin.md
ProjectDocs/manual-user/group_materi_plasti_hypo_minimum_void_ratio.md
ProjectDocs/manual-user/group_materi_plasti_hypo_niemunis_visco.md
ProjectDocs/manual-user/group_materi_plasti_hypo_strain_isa.md
ProjectDocs/manual-user/group_materi_plasti_hypo_void_ratio_linear.md
ProjectDocs/manual-user/group_materi_plasti_hypo_wolfersdorff.md
ProjectDocs/manual-user/group_materi_plasti_hypo_wolffersdorff_niemunis.md
ProjectDocs/manual-user/group_materi_plasti_mohr_coul.md
ProjectDocs/manual-user/group_materi_plasti_mohr_coul_direct.md
ProjectDocs/manual-user/group_materi_plasti_mohr_coul_direct_hardening_softening.md
ProjectDocs/manual-user/group_materi_plasti_mohr_coul_hardening_softening.md
ProjectDocs/manual-user/group_materi_plasti_mpc.md
ProjectDocs/manual-user/group_materi_plasti_residual_stiffness.md
ProjectDocs/manual-user/group_materi_plasti_sanisand.md
ProjectDocs/manual-user/group_materi_plasti_tension.md
odd/factory/w11-team-c.md

## Gate commands

    python3 scripts/docs/check_pages.py --strict ProjectDocs/manual-user/control_materi_plasti_hardsoil_gammap_initial.md ProjectDocs/manual-user/control_plasti_apply.md ProjectDocs/manual-user/direct_plastic_strain.md ProjectDocs/manual-user/element_interface_intpnt_strain_average.md ProjectDocs/manual-user/element_interface_intpnt_stress_average.md ProjectDocs/manual-user/element_spring_strain.md ProjectDocs/manual-user/element_truss_strain.md ProjectDocs/manual-user/group_beam_force_moment_plasti.md ProjectDocs/manual-user/group_interface_materi_expansion_normal.md ProjectDocs/manual-user/group_materi_damage_mazars.md ProjectDocs/manual-user/group_materi_elasti_borja_tamagnini.md ProjectDocs/manual-user/group_materi_elasti_c.md ProjectDocs/manual-user/group_materi_elasti_camclay_pressure_min.md ProjectDocs/manual-user/group_materi_elasti_hardsoil.md ProjectDocs/manual-user/group_materi_elasti_k0.md ProjectDocs/manual-user/group_materi_elasti_lade.md ProjectDocs/manual-user/group_materi_elasti_poisson.md ProjectDocs/manual-user/group_materi_elasti_poisson_power.md ProjectDocs/manual-user/group_materi_elasti_shear_factor.md ProjectDocs/manual-user/group_materi_elasti_stress_pressure_history_factor.md ProjectDocs/manual-user/group_materi_elasti_young_power.md ProjectDocs/manual-user/group_materi_elasti_young_user.md ProjectDocs/manual-user/group_materi_expansion_linear.md ProjectDocs/manual-user/group_materi_expansion_volume.md ProjectDocs/manual-user/group_materi_failure_crunching.md ProjectDocs/manual-user/group_materi_failure_void_fraction.md ProjectDocs/manual-user/group_materi_history_variable_user.md ProjectDocs/manual-user/group_materi_hyper_besseling.md ProjectDocs/manual-user/group_materi_maxwell_chain.md ProjectDocs/manual-user/group_materi_membrane.md ProjectDocs/manual-user/group_materi_memory_default.md ProjectDocs/manual-user/group_materi_memory_total_linear.md ProjectDocs/manual-user/group_materi_memory_updated_area.md ProjectDocs/manual-user/group_materi_memory_updated_jaumann.md ProjectDocs/manual-user/group_materi_memory_updated_linear.md ProjectDocs/manual-user/group_materi_plasti_bounda.md ProjectDocs/manual-user/group_materi_plasti_camclay_incremental.md ProjectDocs/manual-user/group_materi_plasti_cap1.md ProjectDocs/manual-user/group_materi_plasti_cap2.md ProjectDocs/manual-user/group_materi_plasti_diprisco_density.md ProjectDocs/manual-user/group_materi_plasti_druckprag.md ProjectDocs/manual-user/group_materi_plasti_element_group.md ProjectDocs/manual-user/group_materi_plasti_element_group_factor.md ProjectDocs/manual-user/group_materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils.md ProjectDocs/manual-user/group_materi_plasti_hardsoil.md ProjectDocs/manual-user/group_materi_plasti_hypo_intergranularstrain.md ProjectDocs/manual-user/group_materi_plasti_hypo_masin.md ProjectDocs/manual-user/group_materi_plasti_hypo_minimum_void_ratio.md ProjectDocs/manual-user/group_materi_plasti_hypo_niemunis_visco.md ProjectDocs/manual-user/group_materi_plasti_hypo_strain_isa.md ProjectDocs/manual-user/group_materi_plasti_hypo_void_ratio_linear.md ProjectDocs/manual-user/group_materi_plasti_hypo_wolfersdorff.md ProjectDocs/manual-user/group_materi_plasti_hypo_wolffersdorff_niemunis.md ProjectDocs/manual-user/group_materi_plasti_mohr_coul.md ProjectDocs/manual-user/group_materi_plasti_mohr_coul_direct.md ProjectDocs/manual-user/group_materi_plasti_mohr_coul_direct_hardening_softening.md ProjectDocs/manual-user/group_materi_plasti_mohr_coul_hardening_softening.md ProjectDocs/manual-user/group_materi_plasti_mpc.md ProjectDocs/manual-user/group_materi_plasti_residual_stiffness.md ProjectDocs/manual-user/group_materi_plasti_sanisand.md ProjectDocs/manual-user/group_materi_plasti_tension.md
    python3 scripts/docs/run_examples.py ProjectDocs/manual-user/control_materi_plasti_hardsoil_gammap_initial.md ProjectDocs/manual-user/control_plasti_apply.md ProjectDocs/manual-user/direct_plastic_strain.md ProjectDocs/manual-user/element_interface_intpnt_strain_average.md ProjectDocs/manual-user/element_interface_intpnt_stress_average.md ProjectDocs/manual-user/element_spring_strain.md ProjectDocs/manual-user/element_truss_strain.md ProjectDocs/manual-user/group_beam_force_moment_plasti.md ProjectDocs/manual-user/group_interface_materi_expansion_normal.md ProjectDocs/manual-user/group_materi_damage_mazars.md ProjectDocs/manual-user/group_materi_elasti_borja_tamagnini.md ProjectDocs/manual-user/group_materi_elasti_c.md ProjectDocs/manual-user/group_materi_elasti_camclay_pressure_min.md ProjectDocs/manual-user/group_materi_elasti_hardsoil.md ProjectDocs/manual-user/group_materi_elasti_k0.md ProjectDocs/manual-user/group_materi_elasti_lade.md ProjectDocs/manual-user/group_materi_elasti_poisson.md ProjectDocs/manual-user/group_materi_elasti_poisson_power.md ProjectDocs/manual-user/group_materi_elasti_shear_factor.md ProjectDocs/manual-user/group_materi_elasti_stress_pressure_history_factor.md ProjectDocs/manual-user/group_materi_elasti_young_power.md ProjectDocs/manual-user/group_materi_elasti_young_user.md ProjectDocs/manual-user/group_materi_expansion_linear.md ProjectDocs/manual-user/group_materi_expansion_volume.md ProjectDocs/manual-user/group_materi_failure_crunching.md ProjectDocs/manual-user/group_materi_failure_void_fraction.md ProjectDocs/manual-user/group_materi_history_variable_user.md ProjectDocs/manual-user/group_materi_hyper_besseling.md ProjectDocs/manual-user/group_materi_maxwell_chain.md ProjectDocs/manual-user/group_materi_membrane.md ProjectDocs/manual-user/group_materi_memory_default.md ProjectDocs/manual-user/group_materi_memory_total_linear.md ProjectDocs/manual-user/group_materi_memory_updated_area.md ProjectDocs/manual-user/group_materi_memory_updated_jaumann.md ProjectDocs/manual-user/group_materi_memory_updated_linear.md ProjectDocs/manual-user/group_materi_plasti_bounda.md ProjectDocs/manual-user/group_materi_plasti_camclay_incremental.md ProjectDocs/manual-user/group_materi_plasti_cap1.md ProjectDocs/manual-user/group_materi_plasti_cap2.md ProjectDocs/manual-user/group_materi_plasti_diprisco_density.md ProjectDocs/manual-user/group_materi_plasti_druckprag.md ProjectDocs/manual-user/group_materi_plasti_element_group.md ProjectDocs/manual-user/group_materi_plasti_element_group_factor.md ProjectDocs/manual-user/group_materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils.md ProjectDocs/manual-user/group_materi_plasti_hardsoil.md ProjectDocs/manual-user/group_materi_plasti_hypo_intergranularstrain.md ProjectDocs/manual-user/group_materi_plasti_hypo_masin.md ProjectDocs/manual-user/group_materi_plasti_hypo_minimum_void_ratio.md ProjectDocs/manual-user/group_materi_plasti_hypo_niemunis_visco.md ProjectDocs/manual-user/group_materi_plasti_hypo_strain_isa.md ProjectDocs/manual-user/group_materi_plasti_hypo_void_ratio_linear.md ProjectDocs/manual-user/group_materi_plasti_hypo_wolfersdorff.md ProjectDocs/manual-user/group_materi_plasti_hypo_wolffersdorff_niemunis.md ProjectDocs/manual-user/group_materi_plasti_mohr_coul.md ProjectDocs/manual-user/group_materi_plasti_mohr_coul_direct.md ProjectDocs/manual-user/group_materi_plasti_mohr_coul_direct_hardening_softening.md ProjectDocs/manual-user/group_materi_plasti_mohr_coul_hardening_softening.md ProjectDocs/manual-user/group_materi_plasti_mpc.md ProjectDocs/manual-user/group_materi_plasti_residual_stiffness.md ProjectDocs/manual-user/group_materi_plasti_sanisand.md ProjectDocs/manual-user/group_materi_plasti_tension.md
    python3 scripts/docs/check_pro_overlap.py ProjectDocs/manual-user/control_materi_plasti_hardsoil_gammap_initial.md ProjectDocs/manual-user/control_plasti_apply.md ProjectDocs/manual-user/direct_plastic_strain.md ProjectDocs/manual-user/element_interface_intpnt_strain_average.md ProjectDocs/manual-user/element_interface_intpnt_stress_average.md ProjectDocs/manual-user/element_spring_strain.md ProjectDocs/manual-user/element_truss_strain.md ProjectDocs/manual-user/group_beam_force_moment_plasti.md ProjectDocs/manual-user/group_interface_materi_expansion_normal.md ProjectDocs/manual-user/group_materi_damage_mazars.md ProjectDocs/manual-user/group_materi_elasti_borja_tamagnini.md ProjectDocs/manual-user/group_materi_elasti_c.md ProjectDocs/manual-user/group_materi_elasti_camclay_pressure_min.md ProjectDocs/manual-user/group_materi_elasti_hardsoil.md ProjectDocs/manual-user/group_materi_elasti_k0.md ProjectDocs/manual-user/group_materi_elasti_lade.md ProjectDocs/manual-user/group_materi_elasti_poisson.md ProjectDocs/manual-user/group_materi_elasti_poisson_power.md ProjectDocs/manual-user/group_materi_elasti_shear_factor.md ProjectDocs/manual-user/group_materi_elasti_stress_pressure_history_factor.md ProjectDocs/manual-user/group_materi_elasti_young_power.md ProjectDocs/manual-user/group_materi_elasti_young_user.md ProjectDocs/manual-user/group_materi_expansion_linear.md ProjectDocs/manual-user/group_materi_expansion_volume.md ProjectDocs/manual-user/group_materi_failure_crunching.md ProjectDocs/manual-user/group_materi_failure_void_fraction.md ProjectDocs/manual-user/group_materi_history_variable_user.md ProjectDocs/manual-user/group_materi_hyper_besseling.md ProjectDocs/manual-user/group_materi_maxwell_chain.md ProjectDocs/manual-user/group_materi_membrane.md ProjectDocs/manual-user/group_materi_memory_default.md ProjectDocs/manual-user/group_materi_memory_total_linear.md ProjectDocs/manual-user/group_materi_memory_updated_area.md ProjectDocs/manual-user/group_materi_memory_updated_jaumann.md ProjectDocs/manual-user/group_materi_memory_updated_linear.md ProjectDocs/manual-user/group_materi_plasti_bounda.md ProjectDocs/manual-user/group_materi_plasti_camclay_incremental.md ProjectDocs/manual-user/group_materi_plasti_cap1.md ProjectDocs/manual-user/group_materi_plasti_cap2.md ProjectDocs/manual-user/group_materi_plasti_diprisco_density.md ProjectDocs/manual-user/group_materi_plasti_druckprag.md ProjectDocs/manual-user/group_materi_plasti_element_group.md ProjectDocs/manual-user/group_materi_plasti_element_group_factor.md ProjectDocs/manual-user/group_materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils.md ProjectDocs/manual-user/group_materi_plasti_hardsoil.md ProjectDocs/manual-user/group_materi_plasti_hypo_intergranularstrain.md ProjectDocs/manual-user/group_materi_plasti_hypo_masin.md ProjectDocs/manual-user/group_materi_plasti_hypo_minimum_void_ratio.md ProjectDocs/manual-user/group_materi_plasti_hypo_niemunis_visco.md ProjectDocs/manual-user/group_materi_plasti_hypo_strain_isa.md ProjectDocs/manual-user/group_materi_plasti_hypo_void_ratio_linear.md ProjectDocs/manual-user/group_materi_plasti_hypo_wolfersdorff.md ProjectDocs/manual-user/group_materi_plasti_hypo_wolffersdorff_niemunis.md ProjectDocs/manual-user/group_materi_plasti_mohr_coul.md ProjectDocs/manual-user/group_materi_plasti_mohr_coul_direct.md ProjectDocs/manual-user/group_materi_plasti_mohr_coul_direct_hardening_softening.md ProjectDocs/manual-user/group_materi_plasti_mohr_coul_hardening_softening.md ProjectDocs/manual-user/group_materi_plasti_mpc.md ProjectDocs/manual-user/group_materi_plasti_residual_stiffness.md ProjectDocs/manual-user/group_materi_plasti_sanisand.md ProjectDocs/manual-user/group_materi_plasti_tension.md

## Acceptance criteria

- WC1: every listed page has only the canonical headings in order, in English, with no development history
  outside `## History`; `check_pages.py --strict` reports 0 errors.
- WC2: every page's description, syntax, parameters and defaults match `db_records.cc` and the reading
  routines, which the page names.
- WC3: every page has an example that runs (`run_examples.py` 0 failures).
- WC4: `check_pro_overlap.py` reports 0 shared runs on every listed page.
- WC5: no file outside the allowed surfaces changes, and the docs gate passes.

## Log

- coder progress 2026-12-25 18:47 commit 3f979c33: rewrote pages 1-10. Own checks: strict pages 10/0 errors,
  examples 10/0 failed, Professional overlap 10/0. Source corrections include integrated velocity for hardsoil,
  the interface alias strain factor, and spring strain being written by the nonlinear-stiffness branch.
  Delivery uses the feature-branch chain; this is the first ten-page slice boundary.
- coder progress 2026-12-25 18:47 commit 96ceff15: delegated pages 11-20 through the context backstop and reviewed
  the complete diff. Parent-rerun checks: strict pages 10/0 errors, examples 10/0 failed, Professional overlap
  10/0. Source review confirmed the absolute-pressure Poisson power law and the elastic-factor application order.
  This is the second ten-page slice boundary in the feature-branch chain.
- coder progress 2026-12-25 19:11 commit e52baa7f: delegated pages 21-30 and reviewed the complete diff.
  Replaced a worker example that used Blatz-Ko on the Besseling page; the actual Besseling example now runs.
  Parent-rerun checks: strict pages 10/0 errors, examples 10/0 failed, Professional overlap 10/0. Third slice
  boundary recorded. Out-of-scope issues for the orchestrator: the user README still combines linear and volume
  expansion in the linear entry, and `materi_elasti_young_power_apply.md` retains non-canonical Spanish headings.
  The worker also reported scratch files under `/tmp`, contrary to the factory scratch rule; no such files are in
  the worktree, and later worker instructions require the team scratch directory explicitly.
- coder progress 2026-12-25 19:11 commit 7295eb6b: delegated pages 31-40 and reviewed the complete diff.
  Parent-rerun checks: strict pages 10/0 errors, examples 10/0 failed, Professional overlap 10/0. Fourth slice
  boundary recorded. `cap1` now documents the code order `c phi M lambda* kappa* K_ref p_ref m`. Existing
  `validation-suite/test-2014/mcap1.dat` and `test-2026/cap1_c1his_analytic1.dat` still pass `0.5 10` in the old
  order even though the code reads that as c=0.5, phi=10 radians; tests were not edited because they are outside
  the allowed surfaces. `updated_area` acceptance differs from Professional but has no DIVERGENCES row yet;
  the page reports this explicitly and the Log preserves it for the orchestrator. Hardsoil wall reduction uses
  constant 2/3 and ignores the factor record, also documented.
- coder progress 2026-12-25 19:11 commit a30c01f5: delegated pages 41-50 and reviewed the complete diff.
  Parent-rerun checks: strict pages 10/0 errors, examples 10/0 failed, Professional overlap 10/0. Fifth slice
  boundary recorded. `group_materi_plasti_element_group` and `_factor` are marked partial because no reader exists.
  Source defect for the orchestrator/developer wave: `_clay_advanced_parameters` fills contiguous slots 6..9,
  while `masin.c` reads alpha_f/ay/oc from slots 20/22/23; only alpha_G has its named effect and structure values
  overwrite the other slots. The page documents the current mapping rather than the intended one.
- coder 2026-12-25 19:45 commit f0e2bca5: completed all 61 pages in six content commits (3f979c33,
  96ceff15, e52baa7f, 7295eb6b, a30c01f5, f0e2bca5). Full-unit checks run by the coder: strict pages 61/0
  errors; examples 62/0 failed; Professional overlap 61/0; structural readback 61 pages, 62 complete examples,
  0 issues; `git diff --check` clean. Only the allowed pages and this Log changed. Final-slice native assessment:
  passive risk, structural readback only, reviewDue=false. Factory gates were not run and no gate report exists
  yet; the orchestrator runs them next. Tester focus: source-sensitive equations and defaults, the partial user
  stubs, pending element-group records, alias semantics, and the source discrepancies recorded above.
  STATUS: done
- 2026-12-25 19:58 (orchestrator): coder r1 reviewed (61 of 61 pages). Docs gate w11-team-c-q1: GATE PASS (strict 0 errors, 62 examples 0 failed, pro-overlap 0). Report ~/dev/tochnog-factory/reports/w11-team-c-q1.txt. Tester round 1 launched.
- tester 2026-12-25 20:10 commit a76ae601: reviewed the coder diff (bcc86f43..31d537e4, 61 pages, 6861
  insertions) against the unit, the style guide and the source; fixed 18 factual defects in 13 pages
  and committed them as a76ae601. Own checks, all rerun on the fixed tree: `check_pages.py --strict`
  61 checked / 0 errors; `run_examples.py` 62 run / 0 failed; `check_pro_overlap.py` 61 checked / 0
  with shared prose. Latest gate report in this Log: w11-team-c-q1.txt (orchestrator, commit 31d537e4)
  GATE PASS, strict 0 errors, 62 examples 0 failed, pro-overlap 0; that report predates the fixes
  above, so the orchestrator must run the docs gate again on top of a76ae601.
  Review method: (1) own structural readback of the 61 pages (heading order and canonical set,
  required sections, `**Status:**` line, title against file name, private paths and history markers
  outside `## History`, table cell counts, one complete `tochnog` example per page); (2) own
  cross-check of every record named in a `## Syntax` block against `db_records.cc`
  (`kRecordNames`, `type[]`, `data_length[]`, `fixed_length[]`, `data_class[]`, `data_required[]`),
  which found no wrong value count (the three remaining differences are continuation lines of
  multi-line syntax blocks); (3) own cross-check of every `file.cc` `function()` citation against
  the sources; (4) source verification of the 61 pages, 13 of them read in this session and the
  other 48 through two read-only verification units, with every reported discrepancy re-checked
  here against the source before any edit.
  Defects found and fixed (18 corrections, 13 pages): `group_materi_hyper_besseling.md` attributes
  `matrix_invariants()` to `miscel.cc` (it is `math.cc`); `direct_plastic_strain.md` puts the
  direct-law routines in `materi.cc` (they are in `stress.cc`); `group_interface_materi_expansion_normal.md`
  inverted the thermal sign (a temperature increase raises the compression of a restrained interface,
  the sign convention of `interface.cc` is that compression is a negative normal strain);
  `group_materi_elasti_stress_pressure_history_factor.md` says `top.cc` raises `sph` for the
  initial state (it repeats the update in the post-solve stress sync);
  `group_materi_failure_void_fraction.md` omitted the `h_lump` test-function weight of the void-rate
  term; `group_materi_maxwell_chain.md` did not apply the relaxation factor to the increment that
  the incremental formulation adds; `group_materi_memory_default.md` described the `-no` value of
  `control_materi_updated_apply` as switching the whole integration (only `stress.cc`
  `set_stress()` reads it); `group_materi_plasti_bounda.md` and
  `group_materi_plasti_mohr_coul_direct.md` said the wall factor multiplies `sigy` (the factor
  multiplies `phi`, `c` and `phi_flow` of `mohr_coul_direct` only, and `tension_direct` keeps its
  input `sigy` without its `_wall` record);
  `group_materi_plasti_mohr_coul_direct.md` named `materi_plasti_apply`, a record that does not
  exist (the records are `group_plasti_apply`, `plasti_apply` and `control_plasti_apply`);
  `group_materi_plasti_druckprag.md` named `group_materi_plasti_rho`, a record that does not exist
  (it is `group_materi_plasti_kinematic_hardening`, with the `materi_plasti_rho` state), said the
  joint corner return is not used with `group_materi_membrane -yes` (only the apex return is) and
  attributed the joint return to `corner_linear_solve()` (the Gauss solver inside
  `multi_surface_dir()`); `group_materi_plasti_hypo_intergranularstrain.md` named the test
  `hypo_step_doubling_masin_intergranular1`, which does not exist (the file is
  `hypo_step_doubling_masin_igs1.dat`); `group_materi_plasti_hypo_minimum_void_ratio.md` named
  `group_materi_plasti_hypo_sanisand`, which does not exist (it is `group_materi_plasti_sanisand`);
  `group_materi_plasti_hypo_strain_isa.md` placed the projection of `c` back onto the surface inside
  the substepping loop (it runs once after it, and only when the last sub-increment was plastic).
  Verdicts. WC1 PASS: own readback finds only the canonical headings, in the style-guide order, in
  English, with history only in `## History`; `check_pages.py --strict` reports 0 errors on the
  61 pages (gate report w11-team-c-q1.txt: same). WC2 PASS: every record, value count, type,
  default, formula and error message checked against `db_records.cc` and the reading routine the
  page names; the 18 defects above were the only mismatches found and are fixed. WC3 PASS:
  `run_examples.py` runs 62 examples with 0 failures (gate report: 62 run, 0 failed).
  WC4 PASS: `check_pro_overlap.py` reports 0 shared runs on the 61 pages (gate report: same).
  WC5 PASS: `git diff --name-only bcc86f43..HEAD` lists the 61 allowed pages and this Log only,
  `git diff --check` is clean, and no `.cc`, `.h`, makefile, test input or `scripts/build_safe.sh`
  changed. Slice boundary: the tester fix commit a76ae601 closes the tester round on top of the
  coder's six content slices; the branch carries 12445 authored changed lines over 18 commits, so
  the delivery strategy for the wave (chained or squash) remains the orchestrator's decision.
  Reports for the orchestrator, outside the allowed surfaces of this wave: (a) `group_materi_plasti_cap1`
  reads `c` from the first value and `phi` from the second (`plasti.cc` `plasti_rule()`), while the
  source comment and the Professional manual give `phi c`; the page now documents the code order and
  the validation inputs `validation-suite/test-2014/mcap1.dat` and
  `validation-suite/test-2026/cap1_c1his_analytic1.dat` still carry the old order `0.5 10`, which
  the code reads as `c = 0.5`, `phi = 10` radians; those inputs are test files and could not be
  touched in this documentation wave. (b) The `_clay_advanced_parameters` slot mapping of
  `hypoplas.cc` and `masin.c` is still wrong (the record fills `mprops[6..9]`, the kernel reads
  `alpha_f`, `ay` and `oc` from slots 20, 22 and 23); the page documents the current mapping.
  (c) `group_materi_memory -updated_area` has a measured difference from the Professional with no
  row in `DIVERGENCES-PROFESSIONAL.md`; the page states it in prose and links the file. (d) The
  coder's earlier out-of-scope reports stand: the user README still combines the linear and the
  volume expansion in the linear entry, and `materi_elasti_young_power_apply.md` keeps
  non-canonical Spanish headings.
  STATUS: done
- 2026-12-25 20:20 (orchestrator): tester r1 verdicts reviewed (corrections committed). WB5/WC5 settled by docs gate w11-team-c-f1: GATE PASS (/home/jtorreci/dev/tochnog-factory/reports/w11-team-c-f1.txt). Merged into port/integration.
