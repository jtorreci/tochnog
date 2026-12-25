# Wave 10, team B: Book part I: field equations (heat, groundwater flow, wave equation, contact)

Branch `port/w10-team-b`, based on `port/integration`. Rules: `odd/factory/RULES.md` with the overrides below.
Spec: `odd/tasks/docs-audit-gnu-style.md` S1 and D10 (the user manual as a book, Part I).

## Documentation overrides (wave 10)

This wave writes documentation only. These overrides replace the code rules of `odd/factory/RULES.md`; every
other rule there applies (surfaces, git, scratch, log protocol, STATUS line).

- Never change a `.cc`, `.h`, makefile, test input or `scripts/build_safe.sh`. The docs gate fails on any of them.
- Follow `ProjectDocs/style/documentation-style.md` for every page. Book chapters have a free structure: check
  them with `python3 scripts/docs/check_pages.py --strict --architecture <page.md>`.
- Every claim about the program must be checked against the source in this worktree (grep, or the codegraph
  index): each equation, option and default value names the function that implements it. Name files and
  functions, never line numbers. Where the code and a manual disagree, the code wins; record the difference.
- Sources for structure and content:
  - the GNU manual, `external-downloads/professional/Tochnog-Manual-3.0-2014.pdf` (Dennis Roddeman, GNU GPL, as
    the program). Its text may be adapted when it is still true for this program; cite it in a `## Sources`
    section at the end of the chapter.
  - the Professional manual, `external-downloads/professional/UserManual-professional-2024.pdf` (text version
    `UserManual-professional.txt`). It is proprietary: use it only for structure and topics. Never copy or
    closely paraphrase its sentences. Where it describes a feature this program lacks, say so and link
    `ProjectDocs/DIVERGENCES-PROFESSIONAL.md`.
  - extract text with `pdftotext -layout -f <first> -l <last> <pdf> -` into your scratch directory only.
- A reference Tochnog binary built from `port/integration` is at `~/dev/tochnog-factory/bin/tochnog`. Run every
  example with `python3 scripts/docs/run_examples.py <page.md>` (memory limit and 120 s timeout). Never build
  Tochnog. An input that cannot run within the limit is shown shortened (fewer timesteps or a coarser mesh) and
  marked as such, with the path of the full input.
- Link keywords to their reference page (`../<keyword>.md`); do not repeat the reference page, explain how the
  keywords work together.
- Figures go to `ProjectDocs/manual-user/book/fig/` with the prefix of your unit: `<name>.svg` plus `<name>.pdf`,
  with their source (`.py` with matplotlib, or TikZ `.tex`) committed next to them. A result plot is made from
  the output of a run of the example it illustrates.
- Write in English, in the plain technical register of the GNU manuals: short sentences, defined terms, no
  marketing language and no development history.

## Unit

Write one chapter per field, in `ProjectDocs/manual-user/book/`:
1. `theory_heat.md`: the convection-diffusion equation, convection and radiation to the environment, the dofs
   and records involved.
2. `theory_groundflow.md`: groundwater flow, saturated and unsaturated, the phreatic level, the coupling with
   deformation (pore pressure, effective stress) as this program implements it.
3. `theory_wave.md`: the wave equation.
4. `theory_contact.md`: contact analysis, the contact elements and spring models, friction and heat generation.
Each chapter: the governing equation in the notation of the code (Texinfo/LaTeX math: `$...$` inline and
`$$...$$` display, which the converter maps to `@math` and `@displaymath`), the meaning of each term, the
records that switch it on and set its parameters (linked to `../<keyword>.md`), the dofs it adds, the boundary
conditions, and one small example that runs. Model the topics on chapter 3 of the GNU manual and chapter 2 of
the Professional manual; verify every equation against the element routines that assemble it.

## Shared pattern (wave 10)

The user manual becomes a book: Part I is a narrative read in order, Part II is the keyword reference (the
existing pages). `ProjectDocs/manual-user/book/README.md` (team A) orders Part I. Team A writes the basic
information and input file chapters and builds the book in Texinfo; team B the field equations (heat,
groundwater flow, wave equation, contact); team C the material deformation chapter; team D the worked
examples. Each team only writes its own files. Do not touch keyword reference pages: report a wrong reference
page in your Log for the orchestrator.

## Allowed edit surfaces

ProjectDocs/manual-user/book/theory_heat.md
ProjectDocs/manual-user/book/theory_groundflow.md
ProjectDocs/manual-user/book/theory_wave.md
ProjectDocs/manual-user/book/theory_contact.md
ProjectDocs/manual-user/book/fig/theory_field_*
odd/factory/w10-team-b.md

## Gate commands

    python3 scripts/docs/check_pages.py --strict --architecture ProjectDocs/manual-user/book/theory_heat.md ProjectDocs/manual-user/book/theory_groundflow.md ProjectDocs/manual-user/book/theory_wave.md ProjectDocs/manual-user/book/theory_contact.md
    python3 scripts/docs/run_examples.py ProjectDocs/manual-user/book/theory_heat.md ProjectDocs/manual-user/book/theory_groundflow.md ProjectDocs/manual-user/book/theory_wave.md ProjectDocs/manual-user/book/theory_contact.md

## Acceptance criteria

- WB1: the four chapters exist and each has its equation, terms, records, dofs, boundary conditions and a
  running example.
- WB2: every equation names the routine that assembles it and matches it.
- WB3: no Professional manual sentence is copied; GNU manual sources are cited.
- WB4: no file outside the allowed surfaces changes, and the docs gate passes.

## Log

- coder 2026-12-24 00:26 commit a9614a4f: wrote `ProjectDocs/manual-user/book/theory_heat.md` and
  `ProjectDocs/manual-user/book/theory_groundflow.md` with their figures (`fig/theory_field_heat.*`,
  `fig/theory_field_groundflow.*`, `fig/theory_field_common.py`). The heat chapter gives the
  convection-diffusion equation as `general()` and `condif()` assemble it (the lumped capacity, the
  diffusion with the partial integration of Green, the convection relative to the mesh, the lumped
  absorption of `condif.cc`, the volume source of `condif_heat_volume`), the convection and the radiation
  to the environment as `area()` assembles them, and the dofs and the boundary conditions. The
  groundwater chapter gives the storage equation (the head `pres` as the unknown, the Darcy velocity
  `v_i = k_i dh/dx_i` of the Professional sign, the coupling `div u` that `groundfl.cc` adds when the
  consolidation is switched on), the total pressure `p = h - rho g z`, the phreatic level, the van
  Genuchten unsaturated law of `groundda.cc` and the pore pressure on the skeleton of `materi.cc`.
  Evidence: the examples were run with the reference binary of `~/dev/tochnog-factory/bin` (the heat
  example reproduces the analytic steady solution T = 1 - x/2 of the slab, the groundwater example the
  error-function solution of the head diffusion to within 1 %); the two gate commands of this team file
  were run locally on the four pages: `check_pages.py --strict --architecture` gives 0 errors and
  `run_examples.py` gives 4 runs and 0 failures. The quick and full gate reports are run by the
  orchestrator; no report path yet.
  STATUS: done
- coder 2026-12-24 00:26 commit 1f6a2ce3: wrote `ProjectDocs/manual-user/book/theory_wave.md` and
  `ProjectDocs/manual-user/book/theory_contact.md` with their figures (`fig/theory_field_wave.*`,
  `fig/theory_field_contact.*`). The wave chapter gives the wave equation as the first-order system that
  `wave()` (`wave.cc`) and the time integration of `dof.cc` implement, the speed of sound of the group
  and the dofs `scal` and `fscal`. The contact chapter gives the penalty normal force, the friction
  with its slip and stick test, the heat of the friction and the contact spring of `conspr.cc`, as
  `parallel_contact()` (`contact.cc`) assembles them. Evidence: the examples were run with the reference
  binary; the wave example shows the packet that leaves the edge with the speed of sound and the
  contact example the temperature that the friction generates at the contact surface (the run without
  `contact_heatgeneration` or without `contact_friction` gives a temperature of 0, so the heat comes
  from the friction). The gate commands were run locally as reported above: 0 errors, 4 examples run,
  0 failures. No gate report path yet (the orchestrator runs the gates).
  STATUS: done
- coder 2026-12-24 00:26 commit 1f6a2ce3: keyword reference pages that the four chapters name but that
  do not exist in `ProjectDocs/manual-user/`; the chapters write these record names in code font instead
  of linking them, so no broken link is left. For the orchestrator: `condif_temperature`,
  `group_condif_capacity`, `group_condif_density`, `group_condif_flow`, `group_condif_absorption`,
  `condif_convection`, `condif_radiation`, `force_element_volume`, `options_inertia`,
  `options_stabilization`, `groundflow_pressure`, `groundflow_velocity`, `groundflow_saturation`,
  `groundflow_density`, `groundflow_phreaticlevel_bounda`, `groundflow_phreatic_project`,
  `group_groundflow_capacity`, `group_groundflow_porosity`, `group_materi_density_groundflow`,
  `wave_scalar`, `wave_fscalar`, `group_wave_speed_of_sound`, `contact_geometry`,
  `contact_geometry_switch`, `contact_penalty_velocity`, `contact_penalty_pressure`,
  `contact_penalty_temperature`, `contact_relaxation`, `contact_friction`, `contact_plasti_friction`,
  `contact_stick`, `contact_heatgeneration`, `group_contactspring_stiffness`,
  `group_contactspring_cohesion`, `group_contactspring_friction`, `group_contactspring_direction`,
  `group_contactspring_friction_automatic`, `group_contactspring_direction_automatic`,
  `group_contactspring_memory`, `group_spring_stiffness`, `group_spring_plasti`, `bounda_unknown`,
  `bounda_time`, `group_type`, `element`, `node`, `options_mesh`, `options_convection`,
  `options_processors`, `print_filter`, `target_item`, `target_value`. The pages that exist and are
  linked from the chapters are `group_condif_conductivity`, `condif_heat_volume`,
  `condif_heat_edge_normal`, `condif_convection_edge_normal`, `condif_radiation_edge_normal`,
  `group_groundflow_permeability`, `group_groundflow_nonsaturated_vangenuchten`,
  `groundflow_phreatic_level`, `groundflow_phreatic_level_multiple`,
  `groundflow_phreatic_level_static`, `groundflow_total_pressure_limit`,
  `groundflow_consolidation_apply`, `groundflow_flux_edge_normal`, `groundflow_velocity_sign`,
  `contact_apply`, `control_contact_apply`, `contact_heat_generation`, `contact_target_geometry`,
  `contact_target_element_group`, `group_contact_spring_direction_automatic_planes`,
  `group_spring_direction`, `group_spring_memory`, `group_spring_stiffness_nonlinear`.
  STATUS: done
- coder 2026-12-24 00:30 commit 5e616b4a: final review of the four chapters against the source of this
  worktree; two clarifications (the absolute value of the normal component in the penalty stiffness of the
  contact, the contacters that the program tests) and the citation of the wave example of the GNU manual.
  The gate commands were run again on the four pages: `check_pages.py --strict --architecture` gives 0
  errors, `run_examples.py` gives 4 examples run and 0 failures.
  STATUS: done
- 2026-12-24 08:20 (orchestrator): coder r1 reviewed (5 commits, 18 files). Docs gate w10-team-b-q1: GATE PASS. Report /home/jtorreci/dev/tochnog-factory/reports/w10-team-b-q1.txt. Tester round 1 launched.
- tester 2026-12-24 08:24 progress (commit pending): independently reviewed the unit diff from gate base `e94f5fd4` and the four chapters against `general.cc`, `condif.cc`, `area.cc`, `groundfl.cc`, `groundda.cc`, `materi.cc`, `wave.cc`, `dof.cc`, `contact.cc`, `conspr.cc`, `force.cc` and `elem.cc`. Corrected source/documentation mismatches in heat convection and density, groundwater convection, pressure and unsaturated flow, the wave matrix and example location, and contact penalty, friction, heat and springs. Own checks after the corrections: `check_pages.py --strict --architecture` returned 0 with 4 pages and 0 errors; `run_examples.py` returned 0 with 4 runs and 0 failures. Numerical output checks and final verdicts are next; no factory gate was run by the tester.
- tester 2026-12-24 08:29 commit 52ccbe2b: reviewed the coder diff from `e94f5fd4`, corrected the four chapters against the source, and kept the corrections in that commit. The heat chapter now gives the actual density precedence and convection switches; groundwater now distinguishes material convection from Darcy recovery and gives the implemented pressure and van Genuchten rules; wave now gives the continuous system, discrete update and implicit `fscal` matrix; contact now gives the implemented penalty, `phi c` friction layout, slip heat signs and contact-spring limitations. In particular, `parallel_contact()` currently subtracts the weighted target-face half of frictional heat, and `contactspring()` always reads a second coordinate slot; the chapter documents this current code rather than changing source outside the unit.
  WB1: PASS. All four chapters have equations, term definitions, records, dofs, boundary conditions and one complete example. My `run_examples.py` run returned 0: 4 runs, 0 failures. Independent numerical checks returned heat max error 0 against $T=1-x/2$, groundwater max absolute error 0.00129918893812 (0.129919 % of the imposed head) against the error-function solution, wave peak at $x=1.5$ with amplitude 0.119525096756, and contact maximum temperature 0.407393069845 at the wall with lower values inside the block. Scratch evidence: `/home/jtorreci/dev/tochnog-factory/scratch/w10-team-b/tester-r1/`.
  WB2: PASS. I checked the equations and assembly wording against `general()`, `condif()`, `area()`, `groundflow()`, `groundflow_data()`, `groundflow_phreatic_coord()`, `materi()`, `wave()`, the scalar update in `dof.cc`, `parallel_contact()`, `contactspring()`, `force_element_volume_set()` and `elem()`; the corrections name those routines and match their signs, factors, defaults and dof rows.
  WB3: FAIL, verification unavailable. All four chapters cite the GNU manual, and I verified the cited chapter 3 sections and wave example 11 against the coder's GNU text extracts. The required `external-downloads/professional/UserManual-professional.txt` and its PDF directory are absent from this worktree; `git log --all` finds no tracked copy. Therefore I could not run the Professional sentence comparison and do not claim that check as passing. This is missing proof, not an observed copied sentence.
  WB4: PASS for the reviewed unit. The unit diff has 18 changed paths and none outside the allowed surfaces. The latest orchestrator report `/home/jtorreci/dev/tochnog-factory/reports/w10-team-b-q1.txt` says GATE PASS at `ec9f846d`. After my corrections, my own strict page check returned 0 (4 pages, 0 errors), all four examples returned 0, all links resolved, 13 figure source/SVG/PDF assets were present and non-empty, Python figure sources parsed, and the authored-text whitespace check returned 0. The tester did not run either factory gate; the next full gate remains with the orchestrator.
  STATUS: fail: WB3 (the Professional source text needed for the sentence comparison is unavailable)
- 2026-12-25 17:40 (orchestrator): WB3 settled with orchestrator evidence: an 8-word shingle comparison of the four chapters' prose (code removed) against external-downloads/professional/UserManual-professional.txt in the main checkout found 0 shared prose runs; the tester's other criteria PASS. Docs gate w10-team-b-f1: GATE PASS (/home/jtorreci/dev/tochnog-factory/reports/w10-team-b-f1.txt). Merged into port/integration.
