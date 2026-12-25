# Wave 11, team G: keyword reference rewrite, Output and post-processing, first half

Branch `port/w11-team-g`, based on `port/integration`. Rules: `odd/factory/RULES.md` with the overrides below.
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

- `control_print_history.md` has Spanish headings (wave 10 team D).

## Allowed edit surfaces

ProjectDocs/manual-user/control_post.md
ProjectDocs/manual-user/control_post_apply.md
ProjectDocs/manual-user/control_print_beam_force_moment.md
ProjectDocs/manual-user/control_print_beam_force_moment_coordinates.md
ProjectDocs/manual-user/control_print_beam_force_moment_switch.md
ProjectDocs/manual-user/control_print_data_versus_data_factor.md
ProjectDocs/manual-user/control_print_database.md
ProjectDocs/manual-user/control_print_database_method.md
ProjectDocs/manual-user/control_print_dof.md
ProjectDocs/manual-user/control_print_dof_id.md
ProjectDocs/manual-user/control_print_dof_line.md
ProjectDocs/manual-user/control_print_dof_line_coordinates.md
ProjectDocs/manual-user/control_print_dof_line_element_group.md
ProjectDocs/manual-user/control_print_dof_line_eps_iso.md
ProjectDocs/manual-user/control_print_dof_line_method.md
ProjectDocs/manual-user/control_print_dof_line_move.md
ProjectDocs/manual-user/control_print_dof_line_n.md
ProjectDocs/manual-user/control_print_dof_line_node_type.md
ProjectDocs/manual-user/control_print_dof_line_time.md
ProjectDocs/manual-user/control_print_dof_point.md
ProjectDocs/manual-user/control_print_dof_point_coordinates.md
ProjectDocs/manual-user/control_print_dof_point_time.md
ProjectDocs/manual-user/control_print_dof_rhside.md
ProjectDocs/manual-user/control_print_dof_smooth_dof.md
ProjectDocs/manual-user/control_print_dof_smooth_n.md
ProjectDocs/manual-user/control_print_element_method.md
ProjectDocs/manual-user/control_print_frd.md
ProjectDocs/manual-user/control_print_frequency_timeinterval.md
ProjectDocs/manual-user/control_print_frequency_timestep.md
ProjectDocs/manual-user/control_print_gid_beam_vectors.md
ProjectDocs/manual-user/control_print_gid_contact_spring2.md
ProjectDocs/manual-user/control_print_gid_coord.md
ProjectDocs/manual-user/control_print_gid_dof.md
ProjectDocs/manual-user/control_print_gid_dof_calcul.md
ProjectDocs/manual-user/control_print_gid_element_group.md
ProjectDocs/manual-user/control_print_gid_element_mpc.md
ProjectDocs/manual-user/control_print_gid_group.md
ProjectDocs/manual-user/control_print_gid_mesh_activate_gravity.md
ProjectDocs/manual-user/control_print_gid_node_type.md
ProjectDocs/manual-user/control_print_gid_other.md
ProjectDocs/manual-user/control_print_gid_smooth_dof.md
ProjectDocs/manual-user/control_print_gid_spring2.md
ProjectDocs/manual-user/control_print_gid_truss_vector.md
ProjectDocs/manual-user/control_print_gmsh.md
ProjectDocs/manual-user/control_print_gmsh_node_type.md
ProjectDocs/manual-user/control_print_history.md
ProjectDocs/manual-user/control_print_history_factor.md
ProjectDocs/manual-user/control_print_history_relative_time.md
ProjectDocs/manual-user/control_print_history_smooth.md
ProjectDocs/manual-user/control_print_interface_stress.md
ProjectDocs/manual-user/control_print_materi_stress_force.md
ProjectDocs/manual-user/control_print_mesh_dof.md
ProjectDocs/manual-user/control_print_node.md
ProjectDocs/manual-user/control_print_node_angular.md
ProjectDocs/manual-user/control_print_node_angular_middle.md
ProjectDocs/manual-user/control_print_node_geometry.md
ProjectDocs/manual-user/control_print_node_sort.md
ProjectDocs/manual-user/control_print_node_zero.md
ProjectDocs/manual-user/control_print_number_iterations.md
ProjectDocs/manual-user/control_print_partialname.md
ProjectDocs/manual-user/control_print_tabular.md
ProjectDocs/manual-user/control_print_tecplot.md
ProjectDocs/manual-user/control_print_vtk.md
ProjectDocs/manual-user/control_print_vtk_coord.md
ProjectDocs/manual-user/control_print_vtk_dof.md
ProjectDocs/manual-user/control_print_vtk_dof_calcul.md
ProjectDocs/manual-user/control_print_vtk_empty.md
ProjectDocs/manual-user/control_print_vtk_node_method.md
odd/factory/w11-team-g.md

## Gate commands

    python3 scripts/docs/check_pages.py --strict ProjectDocs/manual-user/control_post.md ProjectDocs/manual-user/control_post_apply.md ProjectDocs/manual-user/control_print_beam_force_moment.md ProjectDocs/manual-user/control_print_beam_force_moment_coordinates.md ProjectDocs/manual-user/control_print_beam_force_moment_switch.md ProjectDocs/manual-user/control_print_data_versus_data_factor.md ProjectDocs/manual-user/control_print_database.md ProjectDocs/manual-user/control_print_database_method.md ProjectDocs/manual-user/control_print_dof.md ProjectDocs/manual-user/control_print_dof_id.md ProjectDocs/manual-user/control_print_dof_line.md ProjectDocs/manual-user/control_print_dof_line_coordinates.md ProjectDocs/manual-user/control_print_dof_line_element_group.md ProjectDocs/manual-user/control_print_dof_line_eps_iso.md ProjectDocs/manual-user/control_print_dof_line_method.md ProjectDocs/manual-user/control_print_dof_line_move.md ProjectDocs/manual-user/control_print_dof_line_n.md ProjectDocs/manual-user/control_print_dof_line_node_type.md ProjectDocs/manual-user/control_print_dof_line_time.md ProjectDocs/manual-user/control_print_dof_point.md ProjectDocs/manual-user/control_print_dof_point_coordinates.md ProjectDocs/manual-user/control_print_dof_point_time.md ProjectDocs/manual-user/control_print_dof_rhside.md ProjectDocs/manual-user/control_print_dof_smooth_dof.md ProjectDocs/manual-user/control_print_dof_smooth_n.md ProjectDocs/manual-user/control_print_element_method.md ProjectDocs/manual-user/control_print_frd.md ProjectDocs/manual-user/control_print_frequency_timeinterval.md ProjectDocs/manual-user/control_print_frequency_timestep.md ProjectDocs/manual-user/control_print_gid_beam_vectors.md ProjectDocs/manual-user/control_print_gid_contact_spring2.md ProjectDocs/manual-user/control_print_gid_coord.md ProjectDocs/manual-user/control_print_gid_dof.md ProjectDocs/manual-user/control_print_gid_dof_calcul.md ProjectDocs/manual-user/control_print_gid_element_group.md ProjectDocs/manual-user/control_print_gid_element_mpc.md ProjectDocs/manual-user/control_print_gid_group.md ProjectDocs/manual-user/control_print_gid_mesh_activate_gravity.md ProjectDocs/manual-user/control_print_gid_node_type.md ProjectDocs/manual-user/control_print_gid_other.md ProjectDocs/manual-user/control_print_gid_smooth_dof.md ProjectDocs/manual-user/control_print_gid_spring2.md ProjectDocs/manual-user/control_print_gid_truss_vector.md ProjectDocs/manual-user/control_print_gmsh.md ProjectDocs/manual-user/control_print_gmsh_node_type.md ProjectDocs/manual-user/control_print_history.md ProjectDocs/manual-user/control_print_history_factor.md ProjectDocs/manual-user/control_print_history_relative_time.md ProjectDocs/manual-user/control_print_history_smooth.md ProjectDocs/manual-user/control_print_interface_stress.md ProjectDocs/manual-user/control_print_materi_stress_force.md ProjectDocs/manual-user/control_print_mesh_dof.md ProjectDocs/manual-user/control_print_node.md ProjectDocs/manual-user/control_print_node_angular.md ProjectDocs/manual-user/control_print_node_angular_middle.md ProjectDocs/manual-user/control_print_node_geometry.md ProjectDocs/manual-user/control_print_node_sort.md ProjectDocs/manual-user/control_print_node_zero.md ProjectDocs/manual-user/control_print_number_iterations.md ProjectDocs/manual-user/control_print_partialname.md ProjectDocs/manual-user/control_print_tabular.md ProjectDocs/manual-user/control_print_tecplot.md ProjectDocs/manual-user/control_print_vtk.md ProjectDocs/manual-user/control_print_vtk_coord.md ProjectDocs/manual-user/control_print_vtk_dof.md ProjectDocs/manual-user/control_print_vtk_dof_calcul.md ProjectDocs/manual-user/control_print_vtk_empty.md ProjectDocs/manual-user/control_print_vtk_node_method.md
    python3 scripts/docs/run_examples.py ProjectDocs/manual-user/control_post.md ProjectDocs/manual-user/control_post_apply.md ProjectDocs/manual-user/control_print_beam_force_moment.md ProjectDocs/manual-user/control_print_beam_force_moment_coordinates.md ProjectDocs/manual-user/control_print_beam_force_moment_switch.md ProjectDocs/manual-user/control_print_data_versus_data_factor.md ProjectDocs/manual-user/control_print_database.md ProjectDocs/manual-user/control_print_database_method.md ProjectDocs/manual-user/control_print_dof.md ProjectDocs/manual-user/control_print_dof_id.md ProjectDocs/manual-user/control_print_dof_line.md ProjectDocs/manual-user/control_print_dof_line_coordinates.md ProjectDocs/manual-user/control_print_dof_line_element_group.md ProjectDocs/manual-user/control_print_dof_line_eps_iso.md ProjectDocs/manual-user/control_print_dof_line_method.md ProjectDocs/manual-user/control_print_dof_line_move.md ProjectDocs/manual-user/control_print_dof_line_n.md ProjectDocs/manual-user/control_print_dof_line_node_type.md ProjectDocs/manual-user/control_print_dof_line_time.md ProjectDocs/manual-user/control_print_dof_point.md ProjectDocs/manual-user/control_print_dof_point_coordinates.md ProjectDocs/manual-user/control_print_dof_point_time.md ProjectDocs/manual-user/control_print_dof_rhside.md ProjectDocs/manual-user/control_print_dof_smooth_dof.md ProjectDocs/manual-user/control_print_dof_smooth_n.md ProjectDocs/manual-user/control_print_element_method.md ProjectDocs/manual-user/control_print_frd.md ProjectDocs/manual-user/control_print_frequency_timeinterval.md ProjectDocs/manual-user/control_print_frequency_timestep.md ProjectDocs/manual-user/control_print_gid_beam_vectors.md ProjectDocs/manual-user/control_print_gid_contact_spring2.md ProjectDocs/manual-user/control_print_gid_coord.md ProjectDocs/manual-user/control_print_gid_dof.md ProjectDocs/manual-user/control_print_gid_dof_calcul.md ProjectDocs/manual-user/control_print_gid_element_group.md ProjectDocs/manual-user/control_print_gid_element_mpc.md ProjectDocs/manual-user/control_print_gid_group.md ProjectDocs/manual-user/control_print_gid_mesh_activate_gravity.md ProjectDocs/manual-user/control_print_gid_node_type.md ProjectDocs/manual-user/control_print_gid_other.md ProjectDocs/manual-user/control_print_gid_smooth_dof.md ProjectDocs/manual-user/control_print_gid_spring2.md ProjectDocs/manual-user/control_print_gid_truss_vector.md ProjectDocs/manual-user/control_print_gmsh.md ProjectDocs/manual-user/control_print_gmsh_node_type.md ProjectDocs/manual-user/control_print_history.md ProjectDocs/manual-user/control_print_history_factor.md ProjectDocs/manual-user/control_print_history_relative_time.md ProjectDocs/manual-user/control_print_history_smooth.md ProjectDocs/manual-user/control_print_interface_stress.md ProjectDocs/manual-user/control_print_materi_stress_force.md ProjectDocs/manual-user/control_print_mesh_dof.md ProjectDocs/manual-user/control_print_node.md ProjectDocs/manual-user/control_print_node_angular.md ProjectDocs/manual-user/control_print_node_angular_middle.md ProjectDocs/manual-user/control_print_node_geometry.md ProjectDocs/manual-user/control_print_node_sort.md ProjectDocs/manual-user/control_print_node_zero.md ProjectDocs/manual-user/control_print_number_iterations.md ProjectDocs/manual-user/control_print_partialname.md ProjectDocs/manual-user/control_print_tabular.md ProjectDocs/manual-user/control_print_tecplot.md ProjectDocs/manual-user/control_print_vtk.md ProjectDocs/manual-user/control_print_vtk_coord.md ProjectDocs/manual-user/control_print_vtk_dof.md ProjectDocs/manual-user/control_print_vtk_dof_calcul.md ProjectDocs/manual-user/control_print_vtk_empty.md ProjectDocs/manual-user/control_print_vtk_node_method.md
    python3 scripts/docs/check_pro_overlap.py ProjectDocs/manual-user/control_post.md ProjectDocs/manual-user/control_post_apply.md ProjectDocs/manual-user/control_print_beam_force_moment.md ProjectDocs/manual-user/control_print_beam_force_moment_coordinates.md ProjectDocs/manual-user/control_print_beam_force_moment_switch.md ProjectDocs/manual-user/control_print_data_versus_data_factor.md ProjectDocs/manual-user/control_print_database.md ProjectDocs/manual-user/control_print_database_method.md ProjectDocs/manual-user/control_print_dof.md ProjectDocs/manual-user/control_print_dof_id.md ProjectDocs/manual-user/control_print_dof_line.md ProjectDocs/manual-user/control_print_dof_line_coordinates.md ProjectDocs/manual-user/control_print_dof_line_element_group.md ProjectDocs/manual-user/control_print_dof_line_eps_iso.md ProjectDocs/manual-user/control_print_dof_line_method.md ProjectDocs/manual-user/control_print_dof_line_move.md ProjectDocs/manual-user/control_print_dof_line_n.md ProjectDocs/manual-user/control_print_dof_line_node_type.md ProjectDocs/manual-user/control_print_dof_line_time.md ProjectDocs/manual-user/control_print_dof_point.md ProjectDocs/manual-user/control_print_dof_point_coordinates.md ProjectDocs/manual-user/control_print_dof_point_time.md ProjectDocs/manual-user/control_print_dof_rhside.md ProjectDocs/manual-user/control_print_dof_smooth_dof.md ProjectDocs/manual-user/control_print_dof_smooth_n.md ProjectDocs/manual-user/control_print_element_method.md ProjectDocs/manual-user/control_print_frd.md ProjectDocs/manual-user/control_print_frequency_timeinterval.md ProjectDocs/manual-user/control_print_frequency_timestep.md ProjectDocs/manual-user/control_print_gid_beam_vectors.md ProjectDocs/manual-user/control_print_gid_contact_spring2.md ProjectDocs/manual-user/control_print_gid_coord.md ProjectDocs/manual-user/control_print_gid_dof.md ProjectDocs/manual-user/control_print_gid_dof_calcul.md ProjectDocs/manual-user/control_print_gid_element_group.md ProjectDocs/manual-user/control_print_gid_element_mpc.md ProjectDocs/manual-user/control_print_gid_group.md ProjectDocs/manual-user/control_print_gid_mesh_activate_gravity.md ProjectDocs/manual-user/control_print_gid_node_type.md ProjectDocs/manual-user/control_print_gid_other.md ProjectDocs/manual-user/control_print_gid_smooth_dof.md ProjectDocs/manual-user/control_print_gid_spring2.md ProjectDocs/manual-user/control_print_gid_truss_vector.md ProjectDocs/manual-user/control_print_gmsh.md ProjectDocs/manual-user/control_print_gmsh_node_type.md ProjectDocs/manual-user/control_print_history.md ProjectDocs/manual-user/control_print_history_factor.md ProjectDocs/manual-user/control_print_history_relative_time.md ProjectDocs/manual-user/control_print_history_smooth.md ProjectDocs/manual-user/control_print_interface_stress.md ProjectDocs/manual-user/control_print_materi_stress_force.md ProjectDocs/manual-user/control_print_mesh_dof.md ProjectDocs/manual-user/control_print_node.md ProjectDocs/manual-user/control_print_node_angular.md ProjectDocs/manual-user/control_print_node_angular_middle.md ProjectDocs/manual-user/control_print_node_geometry.md ProjectDocs/manual-user/control_print_node_sort.md ProjectDocs/manual-user/control_print_node_zero.md ProjectDocs/manual-user/control_print_number_iterations.md ProjectDocs/manual-user/control_print_partialname.md ProjectDocs/manual-user/control_print_tabular.md ProjectDocs/manual-user/control_print_tecplot.md ProjectDocs/manual-user/control_print_vtk.md ProjectDocs/manual-user/control_print_vtk_coord.md ProjectDocs/manual-user/control_print_vtk_dof.md ProjectDocs/manual-user/control_print_vtk_dof_calcul.md ProjectDocs/manual-user/control_print_vtk_empty.md ProjectDocs/manual-user/control_print_vtk_node_method.md

## Acceptance criteria

- WG1: every listed page has only the canonical headings in order, in English, with no development history
  outside `## History`; `check_pages.py --strict` reports 0 errors.
- WG2: every page's description, syntax, parameters and defaults match `db_records.cc` and the reading
  routines, which the page names.
- WG3: every page has an example that runs (`run_examples.py` 0 failures).
- WG4: `check_pro_overlap.py` reports 0 shared runs on every listed page.
- WG5: no file outside the allowed surfaces changes, and the docs gate passes.

## Log

- coder 2026-12-25 20:27 commit 03bdc208: slice 1/7 rewrote pages 1-10 (`control_post` through
  `control_print_dof_id`) from `db_records.cc` and the reading routines. Corrected the old claims that
  `control_post` triggers post-processing (it has no reader) and that the data-versus-data factor uses the parent
  index (it uses the running control index). Every page now names its source metadata and reader. Checks run:
  `check_pages.py --strict` 10 pages, 0 errors; `run_examples.py` 10 examples, 0 failures;
  `check_pro_overlap.py` 10 pages, 0 shared prose; `git diff --check` clean. This is the first review slice
  boundary under the team file's ten-page commit rule. The missing `control_print_data_versus_data.md` page is
  outside the allowed surfaces and is reported here for the orchestrator. No factory gate was run by the coder.
  STATUS: done

- coder 2026-12-25 20:29 commit 83442bb4: slice 2/7 rewrote pages 11-20 (`control_print_dof_line` through
  `control_print_dof_point`). Corrected the method description (it changes search/interpolation geometry, not the
  printed sample coordinates), documented the nonnegative tolerance and `n >= 1` bounds, limited movement to
  accepted points, and made `control_print_dof_line_node_type` a runnable alias page. Checks run:
  `check_pages.py --strict` 10 pages, 0 errors; `run_examples.py` 10 examples, 0 failures;
  `check_pro_overlap.py` 10 pages, 0 shared prose; `git diff --check` clean. This is the second review slice
  boundary under the team file's ten-page commit rule. No factory gate was run by the coder.
  STATUS: done

- coder 2026-12-25 20:32 commit c0e91d41: slice 3/7 rewrote pages 21-30
  (`control_print_dof_point_coordinates` through `control_print_gid_beam_vectors`). Documented the exact
  right-hand-side alias behavior, smoothing parents and defaults, supported element methods, FRD file modes,
  positive frequency limits and timeinterval precedence, and GiD beam-vector output. Checks run after formatting
  the FRD divergence ID as code: `check_pages.py --strict` 10 pages, 0 errors; `run_examples.py` 10 examples,
  0 failures; `check_pro_overlap.py` 10 pages, 0 shared prose; `git diff --check` clean. This is the third
  review slice boundary under the team file's ten-page commit rule. No factory gate was run by the coder.
  STATUS: done

- coder 2026-12-25 20:38 commit 168b66af: slice 4/7 rewrote pages 31-40
  (`control_print_gid_contact_spring2` through `control_print_gid_other`) with a bounded writer; the parent
  reviewed every page and reran all checks. `control_print_gid_contact_spring2` is now marked partial because it
  is stored with no index but has no reader. Removed an unsupported Professional-manual claim from that page;
  any Professional divergence remains untracked and unasserted pending orchestrator review. The parent also
  confirmed `GID-DOFCALCUL-NAMED` in `ProjectDocs/DIVERGENCES-PROFESSIONAL.md`. Checks run by the parent:
  `check_pages.py --strict` 10 pages, 0 errors; `run_examples.py` 10 examples, 0 failures;
  `check_pro_overlap.py` 10 pages, 0 shared prose; `git diff --check` clean; only the ten allowed pages changed.
  Read-only assessment: passive risk, structural readback complete, no independent verifier required. This is
  the fourth review slice boundary under the team file's ten-page commit rule. The missing
  `control_print_gid.md` user page is outside the allowed surfaces and is reported here for the orchestrator.
  No factory gate was run by the coder.
  STATUS: done

- coder 2026-12-25 20:47 commit 4a2cf7a5: slice 5/7 rewrote pages 41-50
  (`control_print_gid_smooth_dof` through `control_print_interface_stress`) with a bounded writer and full parent
  review. Documented Gmsh file modes and companion defaults, the alias-only Gmsh node-type record, history
  triples/factors/relative time/smoothing, and 2D projection without clipping plus 3D interface output. Parent
  corrections: shortened the 3D interface example by removing unnecessary initialized dof arrays, documented the
  unchecked zero-length projection-axis case, and fixed the Gmsh `node_rhside[ipuknwn]` divergence wording.
  Checks run by the parent after corrections: `check_pages.py --strict` 10 pages, 0 errors; `run_examples.py`
  10 examples, 0 failures; `check_pro_overlap.py` 10 pages, 0 shared prose; `git diff --check` clean.
  Read-only assessment: passive risk, structural readback complete, no independent verifier required. This is
  the fifth review slice boundary under the team file's ten-page commit rule. Out-of-scope issues for the
  orchestrator: `control_print_gmsh_node_method.md` is missing, and the user README still describes
  `control_print_interface_stress` as output along a cut line although the 2D reader does not clip elements.
  No factory gate was run by the coder.
  STATUS: done

- coder 2026-12-25 20:53 commit cc36f1b2: slice 6/7 rewrote pages 51-60
  (`control_print_materi_stress_force` through `control_print_partialname`) with a bounded writer and full parent
  review. Removed the false claim that material section integration returns zero, documented the one-shot
  no-index mesh dump alias, and covered node record/part selection, angular geometry/sort/zero options,
  iteration monitoring, and partial-name output. Parent corrections: angular metadata is variable length, the
  node geometry page now describes its actual `geometry()` call instead of the old print-filter comparison,
  and the iteration example no longer carries unnecessary target records. Checks run by the parent after
  corrections: `check_pages.py --strict` 10 pages, 0 errors; `run_examples.py` 10 examples, 0 failures;
  `check_pro_overlap.py` 10 pages, 0 shared prose; `git diff --check` clean; only the ten allowed pages changed.
  Read-only assessment: passive risk, structural readback complete, no independent verifier required. This is
  the sixth review slice boundary under the team file's ten-page commit rule. The registered but unread
  `print_mesh_dof_values` record is noted on the mesh page for future developer-documentation work.
  No factory gate was run by the coder.
  STATUS: done

- coder 2026-12-25 21:01 commit 3928763f: slice 7/7 rewrote pages 61-68
  (`control_print_tabular` through `control_print_vtk_node_method`) with a bounded writer and full parent review.
  Documented tabular CSV/SQLite output and base-label matrix columns, Tecplot modes and eigen selection, VTK file
  modes and supported cells, coordinate/dof/post filters, empty cells, and node coordinate methods. Parent
  corrections: tabular metadata uses `fixed_length = 0`, its status makes no unverified extension claim, and
  every VTK/Tecplot divergence ID links directly to the tracker. Confirmed in `print_vt.cc` that the `CELLS`
  counting pass rejects `-tria6` and `-tet4` although later write loops contain branches for them; the page
  documents this current limitation. Checks run by the parent after corrections: `check_pages.py --strict`
  8 pages, 0 errors; `run_examples.py` 8 examples, 0 failures; `check_pro_overlap.py` 8 pages, 0 shared prose;
  `git diff --check` clean. Read-only assessment: passive risk, structural readback complete, no independent
  verifier required. This is the seventh review slice boundary under the team file's ten-page commit rule.
  Out-of-scope stale developer pages reported for wave 12: `control_print_tabular.md`,
  `control_print_vtk_dof_calcul.md`, and `control_print_vtk_dof.md` under `ProjectDocs/manual-developer/`.
  No factory gate was run by the coder.
  STATUS: done

- coder 2026-12-25 21:03 commit 3928763f: round 1 coder work complete for all 68 assigned pages. Page commits:
  `03bdc208`, `83442bb4`, `c0e91d41`, `168b66af`, `4a2cf7a5`, `cc36f1b2`, `3928763f`. Full-unit checks run
  on the committed pages: `check_pages.py --strict` 68 pages, 0 errors (WG1 PASS); `run_examples.py` 68
  examples, 0 failures (WG3 PASS); `check_pro_overlap.py` 68 pages, 0 shared prose (WG4 PASS). A separate
  structural audit confirmed ordered required sections, Status, `db_records.cc` citation, and one complete
  example on every page; the pages name their reading routines and were source-reviewed (WG2 coder evidence).
  `git diff --check bcc86f43..HEAD` is clean, and the 69 changed paths are exactly the 68 allowed pages plus
  this team Log (WG5 surface check PASS). Full-range read-only assessment: passive risk, structural readback
  complete, no independent verifier required. WG5's docs-gate portion remains PENDING: the coder did not run
  `scripts/factory/gate.sh` or `scripts/factory/docs_gate.sh`, and no gate report is present in this Log.
  Tester: review `git diff bcc86f43..HEAD`, especially the corrected source discrepancies and the parse-only
  records, then use the orchestrator's gate report when it is added here. The out-of-scope missing pages,
  README wording, and stale developer pages are listed in the slice entries above.
  STATUS: done
- 2026-12-25 21:15 (orchestrator): coder r1 reviewed (68 of 68 pages). Docs gate w11-team-g-q1: GATE PASS (strict 0 errors, 68 examples 0 failed, pro-overlap 0). Report ~/dev/tochnog-factory/reports/w11-team-g-q1.txt. Tester round 1 launched; commit your corrections and write the verdicts in this Log before you stop.

- tester 2026-12-25 21:12 commit 5ef7a0c9: progress of round 1. Scope and structure checks done on the
  coder tree: `git diff --name-only bcc86f43..HEAD` gives the 68 allowed pages plus this team Log and no
  source, makefile or test-input file; `check_pages.py --strict` 68 pages, 0 errors; `run_examples.py` 68
  examples, 0 failures; `check_pro_overlap.py` 68 pages, 0 shared prose; a script audit of the canonical
  headings and their order, the `**Status:**` line, one complete `tochnog` example per page, history markers
  and Spanish leftovers found 0 problems. Source review done for the pages 1 to 50 against the metadata in
  `db_records.cc` `db_records_initialize()` and the routines named in the pages; seven pages contradict the
  code and are corrected in 5ef7a0c9. The pages 51 to 68 were reviewed by a read-only verifier and its
  findings were checked by the tester against the code.
  STATUS: done

- tester 2026-12-25 21:25 commit 5ef7a0c9: round 1 tester review of the 68 assigned pages, diff
  `bcc86f43..HEAD` against the unit, `ProjectDocs/style/documentation-style.md`, the metadata in
  `db_records.cc` and the reading routines. Seven pages contradicted the code and were corrected in
  5ef7a0c9: `control_print_mesh_dof` (the dof label position is not divided by the derivative count `nder`;
  `data.cc` `data()` divides only when the record holds the primary unknowns alone, which is a division by
  one), `control_print_tabular` (the exporter writes one block of columns per node dof slot, not per dof:
  the velocity dof gives `velx_0,velx_1,vely_0,vely_1` and the stress dof gives the blocks `sigxx` to
  `sigzz`, so the column `sigyy_11` is produced; checked with the reference binary, the CSV header of the
  example is `node,t,velx_0,...,sigzz_22,vmises,tresca,sig1,sig2,sig3` and the SQLite `primary_data` table
  holds the same names), `control_print_node`, `control_print_partialname` and
  `control_print_materi_stress_force` (the dispatch is in `top.cc` `step_close()`, not in `top()`),
  `control_print_number_iterations` (the switch is read just before the equilibrium iteration loop, the
  print is inside it) and `control_print_node_sort` (with an active angular record only `-angle` is
  accepted, so `-x`, `-y` and `-z` are input errors there). The three gate commands were rerun by the
  tester on the corrected tree: `check_pages.py --strict` 68 pages, 0 errors; `run_examples.py` 68 examples,
  0 failures; `check_pro_overlap.py` 68 pages, 0 shared prose; `git diff --check` clean. No test was added:
  this wave forbids changes to `.cc`, `.h`, makefiles, test inputs and `scripts/build_safe.sh`, and the
  example blocks of the pages are the executable tests of the unit.
  Verdicts. WG1 PASS: canonical headings only, in order, in English, with no development history outside
  `## History`; `check_pages.py --strict` 0 errors and the independent structural audit 0 problems.
  WG2 PASS after the corrections of 5ef7a0c9: every page was read against `db_records.cc`
  `db_records_initialize()` and the routine named in its Notes; the seven pages that contradicted the code
  were fixed and rechecked. WG3 PASS: `run_examples.py` 68 examples, 0 failures, rerun after the
  corrections. WG4 PASS: `check_pro_overlap.py` 68 pages, 0 shared prose, rerun after the corrections.
  WG5 PASS on the tester checks: the changed paths are exactly the 68 allowed pages plus this team Log, no
  code, makefile or test-input file changed, every relative link resolves, and the three gate commands of
  the team file pass on the final tree. The gate report named in this Log,
  `~/dev/tochnog-factory/reports/w11-team-g-q1.txt`, is GATE PASS but was run on the coder tree
  (`d593bb52`), before the corrections of this round, so the orchestrator has to run the gate again on the
  tester commit for a report that covers them. Out of scope, for the orchestrator: the missing pages
  `control_print_data_versus_data.md`, `control_print_gid.md` and `control_print_gmsh_node_method.md`; the
  user README still describes `control_print_interface_stress` as output along a cut line although the 2D
  reader does not clip the elements; the stale developer pages `control_print_tabular.md`,
  `control_print_vtk_dof.md` and `control_print_vtk_dof_calcul.md` under `ProjectDocs/manual-developer/`.
  STATUS: done
- 2026-12-25 21:35 (orchestrator): tester r1 (MiniMax) PASS WG1-WG5, 7 pages corrected. Docs gate w11-team-g-f1: GATE PASS (/home/jtorreci/dev/tochnog-factory/reports/w11-team-g-f1.txt). Merged into port/integration.
