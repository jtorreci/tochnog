# group_materi_plasti_hardsoil

## Implementación

- **Ley**: new block in `plasti_rule()` in `plasti.cc`, right after the
  `GROUP_MATERI_PLASTI_CAP1` block. It reads the group record
  `GROUP_MATERI_PLASTI_HARDSOIL` (DOUBLE, fixed length 4) and
  implements both `GET_YIELD_RULE` and `GET_FLOW_RULE` for
  `plasti_type == -NONE` and for the explicit type. `f_flow = q`; the
  flow direction is replaced in the `GET_FLOW_RULE_GRAD` branch by the
  analytic `hardsoil_flow_dir()` (C207, see below).
- **Helpers (C207, 2026-12-19)**, static in `plasti.cc` before
  `plasti_rule()`: `hardsoil_q()` (`sig_max - sig_min` from
  `yield_principal_stresses()`, plus `sig_max + sig_min`),
  `hardsoil_failure()` (qf with the wall reduction of
  `group_materi_plasti_bounda`), `hardsoil_sin_psi_mobilized()` (Rowe),
  `hardsoil_flow_dir()` (eigenvector gradient, `matrix_jacobi`).
- **Keywords** registered in `database.cc`:
  - `group_materi_plasti_hardsoil` (DOUBLE, length 4, required
    GROUP_TYPE): `phi c psi Rf`.
- **check.cc**: `GROUP_MATERI_PLASTI_HARDSOIL` requires
  `materi_stress`, `materi_velocity`, `materi_strain_plasti_hardsoil`
  (gamma_p source) and `materi_plasti_hardsoil_history` (the manual
  prescribes both initializations). `materi_plasti_kappa` is no longer
  required (C157, 2026-12-08).
- The block requires `GROUP_MATERI_ELASTI_HARDSOIL` (error + exit if
  missing: the yield function needs E50/Eur).

## Física

```
f = q/(E50*(1 - q/qa)) - 2*q/Eur - gamma_p
f_cap = (q - qf)/E50                                   (C207, f = max of both)
q = sig_max - sig_min                                  (C207; von Mises before)
qa = qf/Rf
qf = 2*sin(phi)*(sig3 + c*cot(phi))/(1 - sin(phi))     (derived from Mohr-Coulomb at failure)
g = q + sin(psi_m)*(sig_max + sig_min)                 (plastic potential, C207)
```

- **sig3**: same mapping as the elastic block (largest algebraic
  eigenvalue = the manual's least-compressive sig3; the base is
  `-(largest eigenvalue) + c*cot(phi)`).
- **E50/Eur**: power laws at the CURRENT trial stress `sig[]` (the
  coupled elasticity-plasticity; one step lag documented on the elastic
  page). Same clamps: base `<= 0` -> E = Eref; `m == 0` -> E = Eref;
  non-positive reference base -> db_error.
- **Evaluated form (C157)**: `f = q/E50 - (1 - q/qa)*(2q/Eur + gamma_p)`,
  the yield function above multiplied by `1 - q/qa`: the same zero set
  for `q < qa`, continuous and positive beyond the asymptote, so a trial
  with `q >= qa` is returned (before: `f = DBL_MAX/1.e6`, the point
  stayed elastic). `qa <= 0` -> db_error; base `<= 0` -> `NO_YIELD_F`.
  Base `<= 0` (sig3 at or beyond the tensile apex `c*cot(phi)`, every
  state of a cohesionless soil with a tensile principal stress) is
  outside the law: the point stays elastic and may carry tension (use a
  tension cut-off). The Professional 02-08-2026 is erratic there (class D
  HARDSOIL-TENSION): it yields some tensile states of a cohesionless soil
  and not others, and one probe diverges to sigzz +2690.
- **gamma_p (C157, = Professional 02-08-2026)**: `|eps1 - eps2 - eps3|`
  of the principal values of the hardsoil plastic strain dof
  (`hsepp_indx`, components `hsepp_indx + k*nder`, k = xx xy xz yy yz
  zz), negated to the geotechnical sign, eps1 the most compressive
  (`matrix_eigenvalues`); Schanz et al. 1999 `gamma_p = 2 eps1 - eps_v`.
  Plus the extra initial contribution of
  `control_materi_plasti_hardsoil_gammap_initial`
  (`ELEMENT_INTPNT_MATERI_PLASTI_HARDSOIL_GAMMAP_INITIAL`, unchanged).
  `stress.cc` resets the hsepp components of `hist_unknowns` to
  `old_unknowns` after the history update, so the rule reads the
  step-start value: the surface is frozen during the return and the
  result does not depend on the global iteration count. Measured on the
  Professional with 8 initial-epph probes (implied gamma_p exact; an
  initial kap or epp has no effect). Before C157: the
  `materi_plasti_kappa` dof (`int sqrt(0.5 deps_p:deps_p)`) plus the
  return's own increment.
- **Failure cap (C207, 2026-12-19)**: `f = max(f_hyperbola, (q - qf)/E50)`
  (scaled to the strain units of the hyperbola). Professional 02-08-2026:
  `sigyy = -100 - qf` exactly in an axisymmetric triaxial test; in plane
  strain also, with `sigzz` intermediate, so the cap is Mohr-Coulomb on
  the principal stresses and `q = sig_max - sig_min` everywhere in the law.
- **Flow (C207)**: gradient of `g = q + sin(psi_m)(sig_max + sig_min)`,
  analytic: `d sig_k / d sig = v_k v_k` (Jacobi eigenvectors). Two
  principal stresses closer than `EPS_HS_EDGE` (1e-2) of `q` to the
  largest (or the smallest) one are an edge and share its flow equally;
  the weights are symmetric in the three values. History of the choice
  (C207 verifier probes, all axisymmetric triaxial): the central difference
  gave sigyy -366.5 instead of -369.0; a tie band of 1e-5 of the stress
  size gave a lopsided field with Eur = 3 E50 (sigxx -94.7, sigzz -116.1);
  a band of the stress size shared the shear between all three directions
  near an isotropic state, and a linear blend amplified small lateral
  differences; both diverged with psi > phi (sigxx -229 against the cell
  pressure -100). Tests `hardsoil_failure_eur1`,
  `hardsoil_failure_psi_large1`.
  Vertex q = 0 (C210, class A, 2026-12-20): at an isotropic or nearly
  tied stress the flow is undefined; the Professional puts some flow on
  the intermediate direction while the gaps are a few kPa (3D isotropic
  start: sigzz 1.1 % off), the GNU keeps the symmetric `EPS_HS_EDGE` tie.
  Not matched: the Professional rule could not be identified and a wider
  band failed the C207 probes.
  `sin(psi_m)` (Rowe, `hardsoil_sin_psi_mobilized()`): `sin(phi_m) = q s /
  (q s + qf (1 - s))` with `s = sin(phi)` (the triaxial definition written
  with qf, capped at s), `sin(phi_cv) = (s - sin psi)/(1 - s sin psi)`,
  clipped at 0. It reads the STEP-START stress: `set_stress()` copies
  `old_unknowns` into the stress components of `hist_unknowns` when a
  hardsoil law is present (no other law reads them there). Measured on
  the Professional (scratch probes, 2026-12-19): the trial stress gave
  `psi_m = psi` long before failure (lateral strain +1.7 %), the current
  iterate +0.1 %, the step start equal to all printed digits.
  Before C207: `f_flow = q` (von Mises, deviatoric) and `psi` ignored; the
  earlier note "Professional: psi 0 and 0.2 identical" holds only below
  `phi_cv`, where `psi_m` is 0.
- **E50/Eur switch (stress.cc)**: unloading when `|p| <
  hshis*(1 - 1e-10)`; the strict comparison took Eur on round-off at
  constant |p| (isochoric loading, `hardsoil_isochoric_switch1`). The
  Professional keeps the strict comparison (class D
  HARDSOIL-SWITCH-ROUNDOFF). C208 (2026-12-19): band `EPS_HS_INSIDE`
  1e-3 against the scatter of plastic loading steps, history from the
  returned stress (see
  [group_materi_elasti_hardsoil](group_materi_elasti_hardsoil.md));
  class D HARDSOIL-EUR-SWITCH-NOISE.
- **History dof name**: `hshis` (database.cc `dof_label` basename for
  `-MATERI_PLASTI_HARDSOIL_HISTORY`, Professional name; the Professional
  example `hardsoil1` resets `-hshis`). Still the shared `sph_indx`;
  `materi_stress_pressure_history` keeps `sph`.
- **Hardcoded**: switch tolerance 1e-10, band `EPS_HS_INSIDE` 1e-3;
  the six hsepp components.

## Gotchas (numeric, IMPORTANT)

- The HS yield function is O(q/E) ~ 1e-4 (vs O(10-100) for cap1/DP): the
  cutting plane converges at the INTEGRATION POINT level (f -> ~1e-7),
  but the STRESS DOF of the coupled system does NOT robustly propagate
  the returned value (the accumulated dof update converges to the
  elastic trial state). Consequence: a test with continuous loading from
  the virgin state shows the ELASTIC response in the dofs, while the
  relaxation tests (initial deviatoric stress, no loading) DO show the
  return in the dofs (partial relaxation + kappa growth) with the end
  state ON the surface (f ~ 0). The tests validate the surface and the
  hardening through the relaxation A/B family; the loading-path
  validation is PENDING (would need the incremental driver or a
  reformulated stress update).
- `mhardsoil_plast` (initial sigxx = -4): kappa 0.00104991, sigxx
  -3.11898 (after the F4 T5 kappa fix below; the old 0.0006 / -2.44 was
  the even-iteration branch of an oscillation).

## Kappa read inside the return mapping (F4 T5 follow-up, 2026-10-10)

- **Defect**: `plasti.cc` `plasti_rule()` reads `gamma_p` from
  `new_unknowns[kap_indx]` (hardsoil, line ~389). `new_unknowns` is the
  interpolated NODAL kappa that the previous material evaluation of the
  SAME step wrote through `parallel_new_dof_diagonal`. Each evaluation
  therefore saw the plastic strain of the previous one as history: with
  zero total strain `mhardsoil_plast` alternated kap 0.0030 (1 or 3
  equilibrium iterations) / 0.0006 (2, 4, 8, 20, 50). The post-solve
  material state pass (F4 T5) adds one evaluation and flipped the branch.
- **Fix** (`stress.cc` `set_stress()`, plastic iterations): the yield
  rules get `pl_unknowns`, a copy of `new_unknowns` whose `kap_indx` and
  `kapsh_indx` slots hold the step-start value (`old_kappa`,
  `old_kapsh`) and, after every local iteration, `old + increment` of
  this return (the `new_kappa` / `new_kapsh` the driver already
  computes). The four `plasti_rule()` calls of the loop use it (the
  central-difference flow gradient passes it on).
  Since C68c (2026-11-28) the flow-direction call reads `dir_unknowns`
  instead (end-of-step kappa/kapsh through a local fixed point, see
  [group_materi_plasti_mohr_coul_hardening_softening](group_materi_plasti_mohr_coul_hardening_softening.md));
  the hardsoil suite inputs are bit-identical.
- **Scope**: every yield rule that reads kappa or kappa_shear through
  that array: hardsoil `gamma_p`, the kappa-hardened Mohr-Coulomb
  variants (`plasti.cc` ~774/776 and ~1118) and the von Mises Nadai
  hardening (~1316).
- **Same pattern, NOT changed** (listed in BACKLOG C51): the cap
  `epp_vol` (`new_unknowns[epp_indx]`, ~221), the cap1 `pc`
  (`new_unknowns[cap1_indx]`, ~282), the void fraction (~957/987) and
  the nonlocal `f` (`fn_indx`, nonlocal by design).
- **Verification** (no Professional oracle: it returns a zero field on
  the converted `mhardsoil_*` inputs): results identical for 1, 2, 3, 4
  and 8 equilibrium iterations, with and without the post-solve pass;
  hand check of the end state of `mhardsoil_plast` / `_gp0_off`:
  `sigma = sigma0 - C(E50, nu50) eps_p` exactly (zero total strain;
  HEAD violated it: sigxx -2.4885 vs -3.4962 implied by its eps_p),
  `kap = sqrt(0.5 eps_p:eps_p)`, `f = 5e-9` / `2e-7`. Tests
  `test-2026/hardsoil_kappa_iterations1/2` (RED on the old code).
  `mhardsoil_plast` (kap 0.00104991, sigxx -3.11898) and
  `mhardsoil_gp0_off` (kap 0.000494563, sigxx -1.56781) were retargeted
  as GNU-calibrated (project owner 2026-10-10).


## Hardening variable in the return and C157 (2026-12-06)

- C151 made the plasticity rules read kappa / kappa_shear of the previous
  global iteration (Professional rule). The hardening-soil `gamma_p`
  (= `kappa`) is excepted in `stress.cc` (`hist_consistent_kappa`,
  `hs_plasti_present`): step-start value plus the return's own increment,
  because the Professional relaxation of `hardsoil_kappa_iterations1`
  does not depend on the iteration count (a lagged `gamma_p` gave a
  period-2 oscillation).
- Closed 2026-12-08 (C157): gamma_p from the step-start hardsoil plastic
  strain, deviatoric flow, the multiplied yield form and the switch
  tolerance; `hist_consistent_kappa` no longer matters for the hardsoil
  law (it reads no kappa). Relaxation = Professional (kap 0.0030022 vs
  0.0030020, sigxx -1.33334 vs -1.33351); `pro_other/hardsoil1` node 1
  sigyy -368.81 vs -369.01 (before -1812.4).
