# group_materi_plasti_mohr_coul — developer

## Implementation

- `plasti.cc`, `plasti_rule()`, block `GROUP_MATERI_PLASTI_MOHR_COUL`
  (~lines 1159-1203, Sprint 10 `b315ade`, 2026-08-25; the law did not
  exist in the GNU fork, which only had `_direct`): `matrix_eigenvalues()` on `sig`,
  sig_max / sig_min of the three principal stresses, then
  `f_yield = 0.5(sig_max-sig_min) + 0.5(sig_max+sig_min) sin(phi) - c cos(phi)`
  and `f_flow` with `phi_flow` (manual Professional 6.725).
- Flow direction on a face: the generic central-difference gradient of
  `f_flow` (`plasti_rule()` task `GET_FLOW_RULE_GRAD`, ~lines 1754-1773;
  step `EPS_SIG * |sig|`).
- Flow direction at an edge (MC-EDGE-RETURN, 2026-12-14): `stress.cc`
  `mohr_coul_edge_dir()` (~line 87), called in `set_stress()` right after
  the `GET_FLOW_RULE_GRAD` call of the first plastic iteration (~line
  2500), rate-independent returns only. It sorts the principal stresses of
  the trial (`matrix_jacobi`, s1 >= s2 >= s3) and marks a trial ON an edge
  (s1 - s2 or s2 - s3 within `EPS_MC_EDGE_BAND * |sig|`, the step of the
  generic central difference). It builds the principal
  elastic stiffness `D_ij = C_klmn v_k^i v_l^i v_m^j v_n^j` from the
  stiffness `C` of the return, and returns the trial on the plane of its
  own order (s1, s3). If that keeps the order, the generic direction is
  kept (face; MC-RETURN-PRO bit for bit). If s2 ends above s1 (triaxial
  compression edge) or s3 above s2 (triaxial extension edge), Koiter's
  rule with the two planes that meet there gives the multipliers from the
  2x2 system `a_i . D (g_a n_a + g_b n_b) = f_i(trial)`, and the direction
  `g_a n_a + g_b n_b` is written back in the global axes. With linear
  elasticity the fixed-direction return of the driver then lands exactly
  on the edge (f_a = f_b = 0 at the same lambda).
- Near-edge trials (C185 residual (1), 2026-12-14): a trial OFF the edge
  band takes the two-plane direction only when the one-plane return
  overshoots the edge by more than the trial's own distance to it
  (`overshoot > gap`: compression edge `s_new2 - s_new1 > s1 - s2`,
  extension edge `s_new3 - s_new2 > s2 - s3`), the inner half of Koiter's
  edge region. Koiter's region itself is `overshoot > 0`; its outer half
  keeps the generic return. Reason: `mmc_tension_vertex1/2` (MC-VERTEX-ZZ,
  class A). There the global equilibrium is lagged (two iterations per
  step, elastic global stiffness `ddsdde`, nu 0): in the first plastic
  step the trials of the free sigyy are 0, -1.63 and -2.57 against the
  converged -3.81, below the out-of-plane sigzz = 0. Any exact local
  return (Koiter is unique: the two directions span the plane, so the
  multipliers are unique) sends those trials to the extension edge with
  g_b > 0, i.e. a plastic eppzz that the later steps never undo (sigzz
  6.81 / 6.54 against 0, eppzz -6.8e-3). With 3 / 5 / 10 / 20 iterations
  per step the full Koiter rule gives sigzz 3.81 / 1.22 / 0.074 / 2.7e-4,
  i.e. it converges to the continuum answer; the artefact is the lag,
  not the return. The last pass of that step (trial 2.57 below the edge,
  overshoot 0.93) falls in the outer half, so the generic return keeps
  eppzz 0; the guards equal master to 6e-8 absolute (sigzz 8e-10 /
  -2e-9, eppzz -8e-13 / 2e-12) and `mc_return_exact1/2` have
  identical `node_dof` records. Every triaxial
  near-edge probe of the 3D hex8 test with lateral rates 0.4 to 0.4999
  (compression edge: 1, 2, 4, 10, 40 steps, and 400 for 0.4999 / 0.49;
  extension edge, lateral -0.4 to -0.4999 with axial +1: 1, 4, 40 steps,
  psi = phi and psi 0) equals the analytic closest-point answer.
- Apex return (C188, 2026-12-16): `mohr_coul_edge_return()` gives the
  two-plane direction and also the stress it ends at. If that stress violates the
  principal order again (compression edge: s3 above s1 = s2; extension edge:
  s2 = s3 above s1), the trial belongs to the apex s1 = s2 = s3 = c cot(phi).
  When the one-plane return flips both orders, the compression edge is tried
  first, then the extension edge, then the apex. `mohr_coul_apex_dir()` gives
  `D^-1 (s - s_apex)`: the stress moves in a straight line to the apex, f is
  linear along it and zero at the apex, so the driver of `set_stress()` ends
  there. The overshoot rule of near-edge trials does not apply to the apex. With
  phi_flow 0 no plane gives a plastic volume and the apex is the only admissible
  point; the same direction is used. For phi 0 there is no apex (`sa` at most
  `EPS_MC_EDGE_ORDER`) and the edge rule stays.
- The stiffness of the return includes `1/compressibility` and is condensed
  with `group_materi_membrane` (C206, see
  [group_materi_membrane](group_materi_membrane.md)).
- Why the generic gradient fails at an edge: `f = max` over the planes is
  not differentiable there. Inside the step `EPS_SIG * |sig|` the central
  difference blends the two planes by the round-off difference of the two
  equal stresses (the double root of `matrix_eigenvalues` alone is only
  accurate to ~sqrt(machine eps) * |sig|); outside it, it is one plane.
  The driver keeps that direction while the principal order flips, so
  the flow goes on along the wrong plane until the other plane reaches
  f = 0. Triaxial probe (4 steps): a 1.9e-5 difference after the first
  plastic step became 0.44 after the second and sigzz -337.08 (exact
  -138.85) after the third.
- The return mapping is the generic cutting-plane driver in `stress.cc`
  (`set_stress()`); `plasti_on_boundary` scales `phi` and `phi_flow`.

## Hardcoded parameters

- `EPS_SIG` (finite-difference step of the flow gradient, relative to the
  stress norm).
- `EPS_MC_EDGE_ORDER` 1e-10 (`stress.cc`): relative tolerance of the
  principal-order test after the one-plane return (relative to
  |s1| + |s2| + |s3| + c), and of the singular 2x2 test.
- `EPS_MC_EDGE_BAND` 1e-5 (`stress.cc`): a trial is on an edge when two
  principal stresses differ by less than this times |sig| (the generic
  gradient step `EPS_SIG`).
- The near-edge split `overshoot > gap` (factor 1, no constant): the
  inner half of the edge region in the one-plane return metric.

## Verification

- `validation-suite/test-2014/mmc_tension.dat`: sigxx 46.19 =
  2c cos(phi)/(1+sin(phi)) (analytic).
- `validation-suite/test-2026/mmc_tension_vertex1/2.dat` (F4 T6f,
  2026-10-12): the same model at dt 0.05 / 0.047 with targets sigxx 46.19
  +- 0.2, sigzz 0 +- 0.05, eppzz 0 +- 1e-4. GNU on HEAD: sigzz -3.3e-10 /
  1.1e-9, eppzz 3.3e-13 / -1.1e-12 (rc 0). Guard tests: GNU already
  matched the continuum answer, so no RED phase applies. The Professional
  02-08-2026 values (sigzz 0.974, eppzz -9.7e-4 at dt 0.05; sigzz 0.367 at
  dt 0.047) fail them.

- `validation-suite/test-2026/mohr_coul_edge_triaxial1/2.dat`
  (MC-EDGE-RETURN, 2026-12-14): axisymmetric triaxial compression from
  -100, E 100000, nu 0.25, 4 steps; psi = phi: sigxx = sigzz =
  -138.8452994612, sigyy -420 (analytic, = Professional); psi 0: -59.30717967683
  / -181.3856406463 (Professional). RED before the fix (sigzz -337.08 /
  -114.82). The GNU now gives the same values for 1 to 4000 steps (to 2e-6).
  `group_materi_elasti_lade_mohr_coul1` (Lade, 400 steps) retargeted to
  -131.047913817 for sigxx and sigzz (was -133.160972643 / -131.274048836;
  Professional -131.0479128446).
- `validation-suite/test-2026/mohr_coul_near_edge1/2.dat` (C185 residual
  (1), 2026-12-14): 3D hex8 triaxial from -100, E 100000, nu 0.25,
  phi = psi = 30 deg, c 1, eptyy -0.004, eptzz 0.002 and a lateral rate
  0.4999 (4 steps) / 0.49 (40 steps) for x. Targets = analytic
  closest-point return (a Python multi-surface Koiter return in
  principal space, the same for 1 to 400 steps): sigxx = sigzz
  -138.850632795, sigyy -420.016 / -139.378632795, -421.6. RED on master
  (sigzz -220.679 / -153.659). Professional 02-08-2026: sigxx and sigyy
  equal at 4 steps, sigzz -138.8843175 (class D MC-NEAR-EDGE-PRO); at 40
  steps of the second test sigxx -139.7258378.
- `validation-suite/test-2026/mohr_coul_apex1/2/3.dat` (C188, 2026-12-16):
  isotropic tension, three different strains, and biaxial tension with
  phi_flow 0 in 100 steps; target c cot(phi) = 0.5491463165 in sigxx, sigyy and
  sigzz. RED before (-5.21 / 0.31 / -0.09 for sigxx).
- Before / after (3D hex8, sigxx | sigzz, analytic in brackets):

  | lateral rate, steps | master | now | Professional |
  |---|---|---|---|
  | 0.5, 1-400 [-138.8453] | -138.845 both | -138.845 both | -138.8453 both |
  | 0.4999, 1 [-138.8506] | -145.657 \| -435.741 | -138.851 both | -138.8506 \| -138.9969 |
  | 0.4999, 4 | -139.363 \| -220.679 | -138.851 both | -138.8506 \| -138.8843 |
  | 0.4999, 40 | -139.922 \| -138.851 | -138.851 both | -138.8541 \| -138.8506 |
  | 0.49, 4 [-139.3786] | -139.709 \| -220.947 | -139.379 both | -139.3786 \| -142.5655 |
  | 0.49, 40 | -139.379 \| -153.659 | -139.379 both | -139.7258 \| -139.3786 |
  | 0.49, 400 | -139.605 \| -139.379 | -139.379 both | -139.7940 \| -139.3786 |
  | 0.3, 1 [-149.5120] | -149.512 \| -426.048 | -149.512 both | -149.5120 \| -426.0479 |
  | 0.3, 4 | -173.368 \| -149.512 | -173.368 \| -149.512 | -149.5120 \| -157.3950 |
  | 0.3, 40 | -155.355 \| -149.512 | -149.512 both | -158.8527 \| -149.5120 |

  Still off (outer half at the last plastic step, = master): 0.35 at 2
  steps, 0.3 at 4 steps, 0.25 at 1 step.

## Pending refactorings

- The edge direction is used only by rate-independent returns; the
  viscoplastic return keeps the generic gradient.
- The apex direction uses the stiffness of the trial. With
  `group_materi_elasti_lade` (1028 0.25 0.28, phi 0.5, c 1, from -5, apex
  1.8305) it needs about 40 steps: 10 steps give 1.790 / 1.782 / 1.814, 2 steps
  0.46 / -1.05 / -2.05, and 1 step of isotropic tension ends at the iteration cap.
  The code before C188 was worse in each case that finished.
- A coarse path that crosses the outer half of the edge region (generic return)
  can miss the apex: phi 0.718, psi 0.9, 3 steps give 0.006 / 0.122 / 0.144
  for an apex of 0.179; 100 steps are exact.
- `_hardening_softening` (and its `_direct` variant) uses the same edge and
  apex directions since C199.
- A trial OFF an edge in the outer half of the edge region (one-plane
  overshoot of the edge at most the trial's distance to it) keeps the
  generic return (MC-EDGE-RETURN class B residual): lateral rates 0.35 /
  0.3 / 0.25 at 2 / 4 / 1 steps keep the master values. The full Koiter
  rule (any crossing goes to the edge) breaks `mmc_tension_vertex1/2`
  (sigzz 6.81 / 6.54 against 0) through the lagged equilibrium, see
  above; `group_materi_plasti_bounda_index1` / `_factor_index1` moved
  too (sigxy -0.00744 against -0.01171). Removing the residual needs
  either converged equilibrium iterations (a global change) or an owner
  decision on the MC-VERTEX-ZZ guards.
- `D` takes only the `C_iijj` terms in the principal axes (exact for
  isotropic elasticity; an anisotropic stiffness couples shear terms that
  are ignored here).
- The edge direction is fixed at the trial stress. With a stress-dependent
  stiffness (Lade) the two planes do not reach f = 0 at exactly the same
  lambda; the driver stops on the max of both.

## Differences with the Professional version

- **MC-VERTEX-ZZ (deliberate, project decision 2026-10-12, F4 T6f, K15).**
  `mmc_tension`: GNU sigzz ~1e-9 / eppzz ~1e-12 for every dt (continuum
  solution at the vertex sigyy = sigzz = 0). The Professional 02-08-2026
  gives sigzz 0 / 0.974 / 0.367 / 1.44 for dt 0.1 / 0.05 / 0.047 / 0.0047
  (eppzz -9.7e-4 at dt 0.05): an algorithmic vertex artefact, not a
  property of the law. Not followed. Guard tests `mmc_tension_vertex1/2`.
  See `DIVERGENCES-PROFESSIONAL.md`.
- **MC-RETURN-PRO (deliberate, owner 2026-11-23).** Away from corners the
  GNU return equals the closed-form face return in principal space, and it
  does not depend on the step count under proportional loading. Example:
  one quad4 in plane strain, E 1000, nu 0.25, phi 30 deg, c 1, phiflow 0,
  final strain exx -0.04 eyy 0.01 exy 0.01. The result is sigxx -35.9458,
  sigxy 4.77832, sigzz -12 and eppzz 0, for 1 to 64 steps.
  - One step of the Professional 02-08-2026 gives the same principal
    stresses with rotated principal axes (sigxy 4.83215).
  - More steps drift away from the exact answer: 64 steps give sigzz
    -13.3526 and eppzz 0.00159 on a face, with sigzz intermediate. The
    Mohr-Coulomb flow rule excludes that.
  - Associated flow shows the same pattern.

  Not followed. Guard tests `mc_return_exact1/2`; the Professional fails
  both. See `DIVERGENCES-PROFESSIONAL.md`.
- **MC-EDGE-RETURN (class B, residual, 2026-12-14).** The edge return
  itself (two active planes) equals the analytic answer and the
  Professional for every step count with linear elasticity. With
  `group_materi_elasti_lade` the triaxial edge state differs at coarse
  steps (1 step sigxx = sigzz -194.890 against -185.546, 4 steps -148.496
  against -147.902), equal from 40 steps (-132.5171 / -132.5170) and at
  400 (-131.04791 both). The C119 end-of-step Lade passes are di Prisco
  only; enabled for Mohr-Coulomb in a probe (2026-12-14) they broke the
  return (eppxx 0, sigxx +760.9), so they stay off. See
  `DIVERGENCES-PROFESSIONAL.md`.
- **MC-APEX-RETURN (class D, C188, 2026-12-16).** Beyond the tensile apex the
  GNU returns to c cot(phi) in the three principal stresses. The Professional
  02-08-2026 does so for isotropic tension with c 0.3 (not with c 0); other paths end off the apex and
  depend on the step count (strains 1e-3 / 4e-4 / 0: 0.471 to 0.589 in 1 step,
  0.557 to 0.571 in 10, apex 0.5491).
- **MC-NEAR-EDGE-PRO (class D, 2026-12-14).** For a trial near an edge
  the Professional 02-08-2026 is not the closest-point answer and moves
  with the step count (table above: lateral rate 0.4999 sigzz -138.9969 /
  -138.8843 at 1 / 4 steps, rate 0.49 sigxx -139.7258 / -139.7940 at 40 /
  400 steps, rate 0.3 sigzz -426.05 at 1 step, all against the analytic
  edge state with equal lateral stresses). The GNU follows the analytic
  answer. See `DIVERGENCES-PROFESSIONAL.md`.
