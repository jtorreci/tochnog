# group_materi_plasti_mohr_coul

## Description

Classic Mohr-Coulomb plasticity (manual Professional 6.725). The yield
function is

    f = 0.5 (sig1 - sig3) + 0.5 (sig1 + sig3) sin(phi) - c cos(phi)

with sig1 the largest and sig3 the smallest principal stress (tension
positive). The flow rule uses the same expression with `phi_flow` instead
of `phi` (non-associative flow when `phi_flow` differs from `phi`). It is
useful for soils and rocks where the strength grows with the confining
pressure.

## Usage

```
group_materi_plasti_mohr_coul index phi c phi_flow
```

| parameter | meaning |
|---|---|
| `index` | element group |
| `phi` | friction angle, radians |
| `c` | cohesion |
| `phi_flow` | dilatancy angle of the flow rule, radians |

At an edge of the surface, where two principal stresses are equal (a
triaxial compression test with sigxx = sigzz, or a triaxial extension
test), both planes that meet at the edge flow together (Koiter's rule),
so the two equal stresses stay equal. Example: an axisymmetric triaxial
test from the isotropic stress -100, E 100000, nu 0.25, phi = phi_flow =
30 deg, c 1, strain eptyy -0.004, eptxx = eptzz 0.002 ends at sigyy -420
and sigxx = sigzz = -138.8453 (sigma1 = 3 sigma3 + 2c tan 60) for any
number of time steps (`validation-suite/test-2026/mohr_coul_edge_triaxial1.dat`;
`mohr_coul_edge_triaxial2.dat` with phi_flow 0). Before 2026-12-14 the
GNU version lost that symmetry (sigzz -337.08 in 4 steps).

The same holds when the loading brings the stress only close to an edge
(two principal stresses not exactly equal), as long as the one-plane
return would cross the edge by more than the stress's own distance to
it. Example: a 3D hex8 version of the triaxial test with lateral rates 0.4999
and 0.5 ends at sigxx = sigzz = -138.8506, sigyy -420.016 (the analytic
closest-point answer) for 1 to 400 steps; lateral rates 0.49 / 0.5 give
-139.3786 / -421.6 (`validation-suite/test-2026/mohr_coul_near_edge1.dat`,
`mohr_coul_near_edge2.dat`). Before this change the GNU gave sigzz
-220.68 in 4 steps for the first case.

The surface ends in tension at the apex, where the three principal stresses
equal `c / tan(phi)`. A loading that goes beyond it (for example isotropic
tension) ends at the apex. With linear elasticity one return is exact, in any
units. Two cases still need small steps: `group_materi_elasti_lade` (about 40
steps; with 10 steps 1.79 / 1.78 / 1.81 for an apex of 1.83, and one very large
step can end at the iteration cap), and a path whose first steps pass near an edge
(see MC-EDGE-RETURN below).
This also holds for `phi_flow` 0, although the flow rule itself then gives no
plastic volume change. Example: phi 0.5, c 0.3 gives 0.5491 in the three normal
stresses (`validation-suite/test-2026/mohr_coul_apex1.dat` to
`mohr_coul_apex3.dat`). Before 2026-12-16 the GNU result there was erratic, with
even compressive stresses. Add `group_materi_plasti_tension` when the real
tensile strength is lower than the apex.

In plane stress and in bars (`group_materi_membrane -yes`) the apex cannot be
reached and the return goes to the corner of the plane stress surface. Since
C206 (2026-12-17) this is exact for linear elasticity; see
[group_materi_membrane](group_materi_membrane.md).

The uniaxial tensile strength (no tension cut-off) is
`2 c cos(phi) / (1 + sin(phi))`. Hardening/softening of `c` and `phi` with
kappa: see `group_materi_plasti_mohr_coul_hardening_softening` (same edge and
apex return).

## Example

Uniaxial tension of one quad4, plane strain, `poisson` 0
(`validation-suite/test-2014/mmc_tension.dat`): sigxx reaches
`2 * 40 * cos(30 deg) / (1 + sin(30 deg)) = 46.188`.

```
group_materi_elasti_young  0  1000
group_materi_elasti_poisson  0  0
group_materi_plasti_mohr_coul  0  0.5236 40 0
```

## Differences with the Professional version

- **Vertex stress state in uniaxial tension (MC-VERTEX-ZZ, deliberate,
  project decision 2026-10-12).** In `mmc_tension` (plane strain, `poisson`
  0, no tension cut-off) the stress reaches the Mohr-Coulomb vertex with
  sigyy = sigzz = 0. Any plastic eppzz > 0 would move the stress off that
  vertex, so the continuum solution has sigzz = 0 and eppzz = 0. The GNU
  gives exactly that for every time step (sigzz ~1e-9) once the
  equilibrium iterations converge: since 2026-12-19 (MC-EDGE-RETURN) the
  edge return of a lagged trial leaves a plastic eppzz, so the guard tests
  use 20 iterations per step (`control_timestep_iterations`; the default 2
  give sigzz 6.81, 20 give 2.7e-4). The Professional
  02-08-2026 leaves a time-step dependent artefact: sigzz 0.974 and eppzz
  -9.7e-4 at dt 0.05, 0.367 at dt 0.047, 1.44 at dt 0.0047, and 0 at dt 0.1.
  Both programs give the same sigxx 46.19. Guard tests:
  `test-2026/mmc_tension_vertex1` (dt 0.05) and `mmc_tension_vertex2`
  (dt 0.047). The Professional fails both. See
  `ProjectDocs/DIVERGENCES-PROFESSIONAL.md` (MC-VERTEX-ZZ).

Away from corners, the GNU version returns the stress exactly to the
Mohr-Coulomb face, and under proportional loading the answer does not
depend on the time step. The Professional 02-08-2026 does not do that. For
one plane-strain element (phi 30 deg, c 1, phiflow 0) it rotates the
principal axes in one step. With more steps it drifts away from the exact
answer: at 64 steps it shows sigzz -13.35 against the exact -12, and a
plastic eppzz 0.0016 where the flow rule gives 0. The GNU version keeps
the exact answer. Guard tests: `test-2026/mc_return_exact1` (phiflow 0)
and `mc_return_exact2` (phiflow = phi). See
`ProjectDocs/DIVERGENCES-PROFESSIONAL.md` (MC-RETURN-PRO).

- **Triaxial edge with Lade elasticity at coarse steps (MC-EDGE-RETURN,
  class A, deliberate, 2026-12-20).** With linear elasticity the edge state equals the
  Professional 02-08-2026 for every step count. With
  `group_materi_elasti_lade` the two programs agree from about 40 steps
  (400 steps: -131.0479 both) but differ at coarse steps (1 step: GNU
  -194.89, Professional -185.55; converged -131.05). Both are
  time-discretisation errors of the Lade stiffness over the step; the GNU
  does not copy the Professional's coarse-step value. Use small steps
  (about 40 or more for this load) with Lade elasticity. See
  `ProjectDocs/DIVERGENCES-PROFESSIONAL.md` (MC-EDGE-RETURN).

- **Tensile apex (MC-APEX-RETURN, class D, 2026-12-16).** The Professional
  02-08-2026 ended at the apex for isotropic tension with c 0.3, not with c 0 (0.038
  / 0.038 / 0.109 against 0, 10 steps). For other paths its
  result is off the apex and depends on the number of steps (strains 1e-3 / 4e-4 /
  0, apex 0.5491: 0.471 / 0.589 / 0.473 in 1 step, 0.557 / 0.571 / 0.571 in 10).

- **Stress state near, but not on, an edge (resolved 2026-12-19).** A
  trial stress takes the edge return whenever its one-plane return would
  cross the edge; the GNU then gives the exact closest-point answer for
  any step count (lateral rates 0 to 0.45, 1 to 16 steps, checked against
  an independent multi-surface integrator; before, lateral rates 0.35 /
  0.5 in 2 steps gave sigxx -240.70 against -146.85). Tests
  `mohr_coul_near_edge_outer1/2`. The edge return assumes the converged
  equilibrium of the step: with too few equilibrium iterations (for
  example a free normal stress that lags) a plastic strain can remain;
  raise `control_timestep_iterations` (see MC-VERTEX-ZZ above). The
  Professional 02-08-2026 is not exact near an edge
  either: lateral rate 0.4999, sigzz -138.9969 (1 step) / -138.8843 (4)
  against -138.8506; lateral rate 0.49, sigxx -139.7258 (40 steps) /
  -139.7940 (400) against -139.3786 (MC-NEAR-EDGE-PRO, class D).
  See `ProjectDocs/DIVERGENCES-PROFESSIONAL.md`.
