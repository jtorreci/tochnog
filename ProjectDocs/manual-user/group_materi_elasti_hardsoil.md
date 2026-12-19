# group_materi_elasti_hardsoil

## Description

`group_materi_elasti_hardsoil` (manual Professional 6.649) is the
elastic part of the **Hardening-Soil (HS) model** (theory section
"Hardening-Soil model"). It replaces the constant Young modulus with a
power law in the **minor principal stress** (the confining pressure):

```
first loading:      E50 = Eref_50 * ((sig3 + c*cot(phi))/(sigmaref_50 + c*cot(phi)))^m
                    nu  = nu50
unload/reload:      Eur = Eref_ur * ((sig3 + c*cot(phi))/(sigmaref_ur + c*cot(phi)))^m
                    nu  = nuur
```

The manual orders the principal stresses `sig3 > sig2 > sig1` with `sig1`
the **largest compressive** stress. In this code the sign convention is
tension positive, so the largest compression is the **smallest algebraic
eigenvalue** and the manual's `sig3` (the least compressive, the
confining stress in a triaxial test) is the **largest algebraic
eigenvalue** of the stress tensor:

```
sig3_manual = -(largest algebraic eigenvalue) + c*cot(phi)
```

Taking the smallest eigenvalue would give the AXIAL stress (the manual's
`sig1`) and the stiffness would depend on the axial load instead of the
confinement — that is not the HS model (the tests verify the correct
mapping analytically).

The cohesion terms `c*cot(phi)` are read from
[`group_materi_plasti_hardsoil`](group_materi_plasti_hardsoil.md); if
the plastic record is absent, `c = 0` is assumed (the cohesion term
vanishes identically, `cot(phi)` is never evaluated).

The loading/unloading switch uses the maximum |p| history dof
([`materi_plasti_hardsoil_history`](materi_plasti_hardsoil_history.md)):
if the current pressure of the step (estimated as `p_old + dp`, with
`dp` the elastic pressure increment of the step evaluated with the
first-loading tangent) is SMALLER than the maximum at the start of the
step by more than 0.1 % (and so does the pressure of the last
iteration, so that the plastic dilatancy of a loading step is not taken
for an unloading), the material is unloading/reloading and
`Eur`/`nuur` apply; a material already more than 0.1 % below its maximum
at the start of the step stays on `Eur`/`nuur` while the estimate stays
below the maximum; otherwise it is first loading and `E50`/`nu50` apply.
The `dp` estimate catches the first unloading step. The 0.1 % band
(since 2026-12-19, BACKLOG C208) keeps the small scatter of the
pressure in a plastic loading step from switching to `Eur`: with
`Eur` > `E50` the result no longer depends on the step size. The
Professional 02-08-2026 takes `Eur` in such loading steps and its result
varies irregularly with the step size (divergence
HARDSOIL-EUR-SWITCH-NOISE). With very small steps an unloading keeps
`E50` until the pressure has dropped 0.1 % below its maximum.

With `group_materi_elasti_k0` and `control_materi_elasti_k0 -yes` for the
current control index, both `nu50` and `nuur` are replaced by the K0
Poisson ratio `K0/(1+K0)` (manual 6.650, measured on the Professional;
see [group_materi_elasti_k0](group_materi_elasti_k0.md)).

## Differences with the Professional version

- The stiffness follows the confining stress `sig3`, as the manual says.
  The Professional 02-08-2026 behaves as if it followed the axial stress
  `sig1` (triaxial compression with `m = 0.5`: q 32.49 against 30.00 for
  `sig3` and 32.25 for `sig1`). With `m = 0` both agree. Class D row
  HARDSOIL-STIFF-BASE.
- With `Eur` different from `E50` the Professional is stiffer at small
  strain (8 % at an axial strain of 0.001, 0.5 % at 0.04); cause not
  found (BACKLOG C208).

## Uso

```
group_materi_elasti_hardsoil 0
                        1000.    ( Eref_50 )
                        100.     ( sigmaref_50 )
                        0.3      ( nu50 )
                        0.5      ( m )
                        3000.    ( Eref_ur, typically 3*Eref_50 )
                        100.     ( sigmaref_ur )
                        0.2      ( nuur )
```

The data check requires the initia `materi_plasti_hardsoil_history`
(the maximum |p| history used by the loading/unloading switch).

## Parámetros

| # | Parameter | Meaning |
|---|-----------|---------|
| 1 | `Eref_50` | Reference secant stiffness at `sigmaref_50` (from the 50% strength triaxial test) |
| 2 | `sigmaref_50` | Reference confining stress for `Eref_50` |
| 3 | `nu50` | Poisson ratio for first loading (e.g. 0.3 drained) |
| 4 | `m` | Stress exponent (e.g. 0.5) |
| 5 | `Eref_ur` | Reference unloading/reloading stiffness (typically `3*Eref_50`) |
| 6 | `sigmaref_ur` | Reference confining stress for `Eref_ur` |
| 7 | `nuur` | Poisson ratio for unloading/reloading (e.g. 0.2 drained) |

The reference bases `sigmaref_50 + c*cot(phi)` and
`sigmaref_ur + c*cot(phi)` must be positive (data error otherwise).

## Validation

- `mhardsoil_elast` (plane-strain uniaxial, `c=10`, `phi=30 deg`,
  `m=0.5`): `E50 = 1000*sqrt(17.32/117.32) = 384.23` and
  `sigyy = -1.098901*384.23*0.0004 = -0.1689` EXACT (A/B
  `mhardsoil_elast2` with `sigmaref=200` gives `-0.1241`).
- `mhardsoil_unload` (confined oedometer, 4 load + 2 unload steps,
  `m=0`, `Eur = 3*E50`): `sigyy = -0.5385 + 1.346154*3000*0.0002 =
  +0.2692` EXACT (A/B `mhardsoil_unload_flat` with `Eur = E50` ends at
  `-0.2692`), the same numbers as `msph` with the stress factor.
- `test-2026/hardsoil_eur_switch_loading1` (axisymmetric triaxial,
  `m=0`, `E50 = 30000`, `Eur = 90000`, axial strain 0.001 in 1000
  steps): first loading throughout, `q = 24.756` from
  `eps = q/E50 + q/(2 E50 (1 - q/qa)) - q/Eur` (GNU 24.749; before
  2026-12-19 24.97, Eur taken in loading steps).
- `test-2026/hardsoil_eur_switch_dilatancy1` (same with `psi = 0.3`,
  axial strain 0.02 in 200 steps): first loading throughout, q 231.49
  (converged about 231.86 with 2000 steps).

**Clamp**: if the base `sig3 + c*cot(phi)` is not positive (a very
tensile `sig3` beyond the cohesion) the power law is not evaluated and
`E = Eref` is used (the manual does not specify the clamp; this avoids
zero or negative stiffness). With `m = 0` the modulus is `Eref` at all
stresses.
