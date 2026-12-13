# group_materi_plasti_hardsoil

## Description

`group_materi_plasti_hardsoil` (manual Professional 6.703) is the
plastic part of the **Hardening-Soil (HS) model**. The yield function
reads

```
f = q/(E50*(1 - q/qa)) - 2*q/Eur - gamma_p
```

(computed as `q/E50 - (1 - q/qa)*(2*q/Eur + gamma_p)`, the same surface,
so that a stress beyond the asymptote `q >= qa` is also returned)

with

- `q` the equivalent shear stress
  `q = sqrt(0.5*[(s11-s22)^2 + (s22-s33)^2 + (s33-s11)^2] +
  3*(s12^2 + s23^2 + s31^2))`;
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

The flow is **purely deviatoric**: the plastic strain increment follows
the gradient of `q`, so plastic flow does not change the volume. The
parameter `psi` (dilatancy angle) is accepted but has no effect, as in
the Professional 02-08-2026.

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
| 3 | `psi` | Maximum dilatancy angle (radians, accepted, no effect: the flow is deviatoric) |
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
- Professional example `hardsoil1` (axisymmetric, medium hardsoil): node
  1 `sigyy -368.81` (Professional `-369.01`).

## Differences with the Professional version

- None known for the plastic law since 2026-12-08 (C157: gamma_p, flow,
  asymptote and history name aligned with the Professional).
- The Professional switches E50 / Eur on round-off when `|p|` stays at
  its maximum (isochoric loading with small steps); the GNU uses a
  tolerance (DIVERGENCES class D HARDSOIL-SWITCH-ROUNDOFF).
- The Professional refuses `group_materi_elasti_hardsoil` without
  `group_materi_plasti_hardsoil`; the GNU accepts the elastic law alone
  (class C HARDSOIL-ELASTIC-ALONE).
- Index: [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
