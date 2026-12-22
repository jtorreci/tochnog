# C221: sfnet examp14, Eulerian die flow differs from the Professional

Objective: find why GNU and the Professional 02-08-2026 give different stress histories on sfnet `examp14` (fixed
mesh, `slide_geometry`, von Mises with hardening, `-updated` memory) and fix the GNU when it is the GNU that is wrong.
Branch `fix/c221-eulerian-die`. Delivery: ask-on-risk, work-unit commits, owner approves push and merge. Runner:
`scripts/build_safe.sh` (suite), corpus baseline, Professional probes on omen (`scripts/remote_run.sh`).

## Specs

- S1 (L1) "abrilo como C221 e investigalo". Open BACKLOG C221 and find the cause of the difference; report who is
  right with evidence (manual, analytic value or the Professional) before any change of behaviour.

- S2 (L4) "si, corregí slide_stiffness y mantené la pared rígida." The `slide_stiffness` springs act on a mesh fixed
  in space without displacement dofs as in the Professional.
- S3 (L4) Same message: `slide_geometry` without `slide_stiffness` keeps the GNU rigid wall (documented divergence).

## Tasks

| ID | S# | Task | Route | Status | Evidence |
|---|---|---|---|---|---|
| T1 | S1 | Record C221 in the BACKLOG with the probe values (B2 points to it) | inline | done | L3 |
| T2 | S1 | Reduce the model: smallest input that still separates GNU and the Professional | inline | done | L3 |
| T3 | S1 | Diagnose the cause in the GNU source; owner decision on the fix or the divergence class | inline | done | L3, L4 |
| T4 | S2, S3 | Fix `slide_stiffness` without displacement dofs; keep the rigid wall; tests and docs | inline | done | L5 |

## Log

- L1 2026-12-22 owner: "abrilo como C221 e investigalo".
- L2 2026-12-22 probe (B2): Professional dialect needs `bounda_dof`, `mesh`, `-size_dev`/`-size_tot` and a base
  `group_materi_plasti_vonmises 0 24.3` before the `dependency_item`. Post point (2, 0.5): Professional sizedev 53.19
  at step 1, then 16.778 constant from t ~ 0.5 to 5 (sigxx +320 -> +11.46, kap 0.039 -> 0.0716); GNU 0.62 -> 34.67
  (sigxx -0.84 -> -57, kap 0 -> 0.081); `convection_apply -yes` changes neither; GNU + `convection_intpnt_apply -yes`
  22.92. Velocity at the point equal (velx 1, vely 0).

- L3 2026-12-22 reduced probes (`.ai/c221` v1-v7, no refinement, 5 steps, GNU master build and Professional on omen):
  elastic with / without slide / start velocity: Professional rigid translation (zero stress, slide has no effect); GNU
  with the slide follows the oblique edge (vely -0.052 at (0.5, 0.5)), stresses grow; without the slide zero. Von Mises
  without the slide: GNU zero; Professional deforms in step 1 (sigxx 21.2 at (2, 0.5)) then rigid, residual sigyy
  1.93 (Professional-suspect). Cause: `slide.cc` legacy penalty law (normal velocity constraint, `slide_penalty` 1e15,
  GNU-only record) for a `slide_geometry` without `slide_stiffness`; Professional manual 6.1042 / 6.1047: slide
  friction forces with the `slide_stiffness` normal stiffness, inert without it. BACKLOG C221 recorded.
- L4 2026-12-22 owner: "pero lo correcto es más lo de GNU que lo de pro, me parece, ¿no? supón una pared de hielo o
  de teflón, sin rozamiento; Pro no permite modelarla. Eso en cuanto a slide_geometry. Introducir una fricción es
  interesante, pero como mecanismo secundario a la extrusión". Checked: the Professional models it with
  `slide_stiffness 1 kn 0.` (v8 / v9: vely -0.0499 at (0.5, 0.5)); the GNU springs were inert there (no `dis` / `veli`
  dofs). Sweep kn 1e2-1e5, dt 0.02 / 0.2: Professional velocities dt-independent, stresses linear in the steps (spring
  on the accumulated displacement). Owner: "si, corregí slide_stiffness y mantené la pared rígida."
- L5 2026-12-22 `slide.cc` `slide_spring()`: without `dis` / `veli` dofs and with `slide_stiffness` applied, u =
  `NODE_SLIDE_DISPLACEMENT`(normal) + v_new*dt, written to the new version (record appended before `LAST_DUMMY`).
  Tests `slide_stiffness_fixed_mesh1` (RED rc 1, GREEN = Professional), `slide_geometry_rigid_wall1`. Suite 1992 OK,
  226/226 runs, unit 39 + 8 + 15, audit 0, baseline: only `print_data_name1` lists the new record. GNU vs Professional
  final values: kn 1e2 / 1e3 equal to the printed digits, 1e4 0.1 %, 1e5 1.5 % (step-1 iteration lag for stiff springs).
  Docs: `slide_geometry.md` (user, developer), DIVERGENCES class C SLIDE-GEOMETRY-RIGID-WALL and class D
  C221-RIGID-TRANSLATION-YIELD, SEGUIMIENTO row and Descarte row, BACKLOG C221 resolved.
  Risk: item 3 (`slide_spring()` is shared by every slide model; only the path without displacement dofs changes, and
  it was inert before; corpus baseline identical apart from the record list).
- L6 2026-12-22 independent verifier (Risk item 3): S1-S3 PASS, no blockers; existing slide models (slide_damping1/2,
  slide_friction_cohesion1, slide_user_error1, sfnet slide1, examp14, node_slide, slide_axi, stiffness 0 0, stiffness
  apply -no) identical base vs new. Advisory: the new path also fires for Lagrangian models with `materi_velocity` only.
  Checked against the Professional on omen (slide_friction_cohesion1 without `veli`): node_slide_force and
  post_node_result equal (-2.065482e-3, -9.770607e-3). Pinned by test `slide_stiffness_no_displacement_dofs1` (RED rc 1
  on the base, GREEN); docs updated.
