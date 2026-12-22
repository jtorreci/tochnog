# C221: sfnet examp14, Eulerian die flow differs from the Professional

Objective: find why GNU and the Professional 02-08-2026 give different stress histories on sfnet `examp14` (fixed
mesh, `slide_geometry`, von Mises with hardening, `-updated` memory) and fix the GNU when it is the GNU that is wrong.
Branch `fix/c221-eulerian-die`. Delivery: ask-on-risk, work-unit commits, owner approves push and merge. Runner:
`scripts/build_safe.sh` (suite), corpus baseline, Professional probes on omen (`scripts/remote_run.sh`).

## Specs

- S1 (L1) "abrilo como C221 e investigalo". Open BACKLOG C221 and find the cause of the difference; report who is
  right with evidence (manual, analytic value or the Professional) before any change of behaviour.

## Tasks

| ID | S# | Task | Route | Status | Evidence |
|---|---|---|---|---|---|
| T1 | S1 | Record C221 in the BACKLOG with the probe values (B2 points to it) | inline | done | L3 |
| T2 | S1 | Reduce the model: smallest input that still separates GNU and the Professional | inline | done | L3 |
| T3 | S1 | Diagnose the cause in the GNU source; owner decision on the fix or the divergence class | inline | diagnosed, owner decision pending | L3 |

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
