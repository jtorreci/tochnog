# group_materi_plasti_hardsoil

## Description

`group_materi_plasti_hardsoil` (manual Professional 6.703) is the
plastic part of the **Hardening-Soil (HS) model**. The yield function
reads

```
f = q/(E50*(1 - q/qa)) - 2*q/Eur - gamma_p
```

(computed as `q/E50 - (1 - q/qa)*(2*q/Eur + gamma_p)`, the same surface,
so that a stress beyond the asymptote `q >= qa` is also returned),
together with the Mohr-Coulomb failure surface `q = qf` (see below),

with

- `q = sig1 - sig3` the difference of the largest and the smallest
  principal stress (before 2026-12-19 the von Mises invariant, which is
  the same in a triaxial state);
- `E50`, `Eur` the power-law moduli of
  [`group_materi_elasti_hardsoil`](group_materi_elasti_hardsoil.md)
  evaluated at the CURRENT minor principal stress (coupled
  elasticity-plasticity, one step lag);
- `qa = qf/Rf` the asymptotic shear stress;
- `gamma_p` the plastic shear strain (hardening variable, see below).

The manual gives `qa = qf/Rf` but not the explicit `qf`. The standard
Schanz derivation is used: in triaxial `q = sig1 - sig3` and at
Mohr-Coulomb failure
`sig1 = sig3*(1+sin(phi))/(1-sin(phi)) + 2c*cos(phi)/(1-sin(phi))`,
hence

```
qf = sig1 - sig3 = 2*sin(phi)*(sig3 + c*cot(phi))/(1 - sin(phi))
```

with `sig3` the minor principal stress in the manual (compression
positive) convention (`sig3_manual = -(largest algebraic eigenvalue) +
c*cot(phi)` in this tension-positive code, see the elastic page).

**Failure.** `q` never exceeds `qf`: once the hyperbola reaches `qf`
the stress stays on the Mohr-Coulomb surface (in a drained triaxial test
`sig1 - sig3` stops at `qf`).

**Flow and dilatancy.** The plastic strain follows the Mohr-Coulomb
potential `g = q + sin(psi_m)*(sig1 + sig3)` with the mobilized
dilatancy angle of Rowe (Schanz et al. 1999):

```
sin(psi_m)  = (sin(phi_m) - sin(phi_cv)) / (1 - sin(phi_m)*sin(phi_cv))
sin(phi_cv) = (sin(phi) - sin(psi)) / (1 - sin(phi)*sin(psi))
sin(phi_m)  = (sig1 - sig3) / (sig1 + sig3 + 2*c*cot(phi))   (compression positive)
```

`psi_m` is 0 below `phi_cv` (no plastic contraction) and reaches `psi` at
failure. The plastic strain lies in the plane of the largest and the
smallest principal stress: nothing along the intermediate one. With
`psi = 0` the flow is isochoric. `psi_m` uses the stress at the start of
the step.

The hardening variable is `gamma_p = |eps1 - eps2 - eps3|`, from the
principal values of the hardsoil plastic strain
[`materi_strain_plasti_hardsoil`](materi_strain_plasti_hardsoil.md)
(compression positive, `eps1` the most compressive; Schanz et al. 1999:
`gamma_p = 2*eps1_p - eps_v_p`). The optional extra initial contribution
of
[`control_materi_plasti_hardsoil_gammap_initial`](control_materi_plasti_hardsoil_gammap_initial.md)
is added. During a time step the yield function uses the value at the
start of the step, so the surface does not move during the return, and
the result does not depend on the number of equilibrium iterations.

With `Eur > 2*E50` and `gamma_p = 0`, `f > 0` for every `q > 0`: a
deviatoric stress without hardening relaxes fully in one step.

The manual warns that the model "requires sufficient small timesteps";
it is suited for monotonic loading.

## Uso

```
group_materi_elasti_hardsoil 0
                        1000.    ( Eref_50 )
                        100.     ( sigmaref_50 )
                        0.3      ( nu50 )
                        0.       ( m )
                        3000.    ( Eref_ur )
                        100.     ( sigmaref_ur )
                        0.2      ( nuur )
group_materi_plasti_hardsoil 0
                        0.523599 ( phi, radians = 30 deg )
                        10.      ( c )
                        0.       ( psi, radians )
                        0.9      ( Rf )
```

The data check requires `materi_stress`, `materi_velocity`,
`materi_strain_plasti_hardsoil` and `materi_plasti_hardsoil_history` to
be initialized. `materi_plasti_kappa` is not needed (before 2026-12-08 it
was the hardening variable and was required). The history dof is named
`hshis`, as in the Professional (before: `sph`).

## Parámetros

| # | Parameter | Meaning |
|---|-----------|---------|
| 1 | `phi` | Maximum friction angle (radians, `0 < phi < pi/2`) |
| 2 | `c` | Cohesion |
| 3 | `psi` | Dilatancy angle at failure (radians); gives `phi_cv` of the mobilized dilatancy |
| 4 | `Rf` | Failure ratio, `0 < Rf` (typically 0.9) |

## Validation

All values below equal the Professional 02-08-2026 on the same model
(converted inputs, 2026-12-08), within its return tolerance (about 1e-4
relative).

- `mhardsoil_gp0` (initial `sigxx = -2` with the `gammap_initial`
  control): the extra gamma_p is the yield function value at the initial
  state, so the state does not relax (`sigxx = -2.0`, `kappa = 0`).
- `mhardsoil_gp0_off` (same, without the control) and `mhardsoil_plast`
  (initial `sigxx = -4`): `Eur/E50 = 3`, so the deviatoric stress relaxes
  fully in the first step with the mean stress kept: `sigxx -0.66677`
  and `-1.33334` (Professional `-0.66677`, `-1.33351`).
- `test-2026/hardsoil_kappa_iterations1/2`: the same for 1 and 2
  equilibrium iterations.
- `test-2026/hardsoil_gammap_epph1`: gamma_p from an initial hardsoil
  plastic strain, without `materi_plasti_kappa`.
- `test-2026/hardsoil_asymptote1`: a trial beyond the asymptote is
  returned to `q = qa*(1 - Eur/(2*E50))`.
- `test-2026/hardsoil_isochoric_switch1`: isochoric loading keeps `E50`
  in every step (the loading/unloading switch has a 1e-10 relative
  tolerance).
- `test-2026/hardsoil_failure_dilatancy1`: axisymmetric drained
  triaxial test, `psi` 0.3: `sigyy` stops at `-100 - qf = -369.0125` and
  the lateral plastic strain is `0.0358123` (Professional the same to
  all printed digits; before 2026-12-19 the GNU passed `qf` and gave the
  isochoric `0.0205165`).
- `test-2026/hardsoil_failure_plane_strain1`: the same in plane strain:
  `sigzz -189.581`, `eppxx 0.0734510`, `eppzz 0` (Professional `-189.581`,
  `0.0734509`, `0`).
- `test-2026/hardsoil_failure_eur1` (Eur = 3 E50) and
  `hardsoil_failure_psi_large1` (psi 0.8 > phi): the lateral stresses stay
  at the cell pressure; `sigyy -368.464` / `-369.0125` (Professional
  `-368.464` / `-369.0125`).
- `test-2026/hardsoil_true_triaxial1`: one hex8 with three distinct
  principal stresses (strain rates xx +0.4, yy -0.2, zz -1 from an
  isotropic -100, `psi` 0.3): `sigxx -335.794`, `sigyy -559.331`,
  `sigzz -883.217`, `epphayy 0` (Professional `-335.793`, `-559.331`,
  `-883.218`, `0`).

## Differences with the Professional version

- Failure surface, `q = sig1 - sig3` and dilatancy aligned with the
  Professional on 2026-12-19 (C207); before, the GNU passed `qf`, used
  the von Mises `q` and ignored `psi`. The Professional manual describes
  only the hyperbola; the binary behaves as the standard HS model.
- The stiffness follows the minor principal stress as in the manual; the
  Professional follows the major one (class D HARDSOIL-STIFF-BASE).
- The Professional switches E50 / Eur on round-off when `|p|` stays at
  its maximum (isochoric loading with small steps); the GNU uses a
  tolerance (DIVERGENCES class D HARDSOIL-SWITCH-ROUNDOFF).
- With a principal stress at or beyond the tensile apex `c*cot(phi)`
  (any tensile principal stress if `c` is 0) the hardsoil law does not
  yield: the GNU stays elastic, the Professional is erratic (class D
  HARDSOIL-TENSION). Add a tension cut-off for such states.
- The Professional refuses `group_materi_elasti_hardsoil` without
  `group_materi_plasti_hardsoil`; the GNU accepts the elastic law alone
  (class C HARDSOIL-ELASTIC-ALONE).
- Starting from an isotropic (or nearly tied) stress in 3D with the
  intermediate principal stress free, the first plastic steps flow in a
  slightly different direction in the two programs: the flow of the
  hardening surface is undefined at q = 0 and each program regularises it
  differently. The intermediate stress then differs by about 1 % (sigzz
  -189.7 GNU, -191.8 Professional; hshis 0.3 %); the other stresses agree
  within 1e-4. Axisymmetric tests and the failure state agree (class A
  C210-HARDSOIL-INTERMEDIATE, 2026-12-20).
- Index: [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
