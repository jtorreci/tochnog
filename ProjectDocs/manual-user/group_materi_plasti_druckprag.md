# group_materi_plasti_druckprag

## Description

Drucker-Prager plasticity: a smooth cone around the hydrostatic axis, for
soils, rock and concrete. `group_materi_plasti_druck_prag` (the Professional
name) is the same record. The yield function is (stresses positive in tension)

    f = 3 alpha sigm + sig_eq - K
    alpha = 2 sin(phi) / ( (3 - sin(phi)) sqrt(3) )
    K     = 6 c cos(phi) / ( (3 - sin(phi)) sqrt(3) )

with `sigm` the mean stress and `sig_eq = sqrt(s_ij s_ij / 2)`. The flow rule
uses the same expression with `phi_flow` instead of `phi`. In triaxial
compression the strength is that of Mohr-Coulomb with the same `phi` and `c`.

## Usage

```
group_materi_plasti_druckprag index phi c phi_flow
```

| parameter | meaning |
|---|---|
| `index` | element group |
| `phi` | friction angle, radians |
| `c` | cohesion |
| `phi_flow` | dilatancy angle of the flow rule, radians |

## Tension: the apex

The cone ends in tension at the apex, where the three normal stresses are
equal to `c / tan(phi)`. Since C204 (2026-12-17) a stress beyond it returns
to the apex exactly. Without dilatancy every elastic stress with a mean above
`c / tan(phi)` ends there.

Before that date the result at the apex was wrong, in most cases with the
warning "the plastic iterations reached the maximum", in some without it.
Repeat old calculations with this law in which an extension was prescribed
beyond the tensile strength.

The apex stress is often higher than the real tensile strength of a soil. Add
`group_materi_plasti_tension` to limit it.

Example (one hex8, E 1000, nu 0.2, phi 0.5, c 0.6; apex 1.0983):

| Prescribed strains | phi_flow | Steps | Result | Before C204 |
|---|---|---|---|---|
| 2e-3 in the three directions | 0.25 | 10 | 1.0983, three times | -3.08 / -3.08 / -10.79 |
| 2e-3 / 1.2e-3 / 0.4e-3 | 0 | 1 | 1.0983, three times | 2, three times |

Tests: `validation-suite/test-2026/druckprag_apex1.dat`,
`druckprag_apex2.dat`, `druckprag_apex_mohr_coul1.dat`,
`druckprag_apex_compress1.dat`, `druckprag_membrane1.dat`.

## With other laws, and in plane stress

Since C205 and C206 (2026-12-17) the stress is also exact for linear
elasticity at a corner with one of these laws in the same group, also in plane
stress and in bars (`group_materi_membrane -yes`), where the apex cannot be
reached:

- `group_materi_plasti_mohr_coul`;
- `group_materi_plasti_mohr_coul_hardening_softening`;
- `group_materi_plasti_tension`.

Before, the stress at such a corner depended on the number of steps. Tests:
`druckprag_corner_*.dat`, `membrane_druckprag_tension1.dat`,
`membrane_druckprag_mohr_coul1.dat`.

In plane stress, when Drucker-Prager is the only law of the group, the result
converges with the time step, as in the Professional and as for von Mises. Use small steps
(test `membrane_druckprag1.dat`: one step 0.906 / 0.275, 100 steps
0.913 / 0.078, limit 0.913 / 0.073).

## Options

Both are GNU records without a Professional counterpart. They are read at
index 0 and hold for every group.

- `group_materi_plasti_druckprag_tensionlimit 0 -yes`: at a tensile mean
  stress the yield function is `sig_eq - K`. The tensile mean stress is then
  not limited.
- `group_materi_plasti_druckprag_tensioncutoff 0 -yes`: an older cut-off for
  stresses with a mean above the apex. It is exact only for equal strains in
  the three directions. Leave it out: the default is exact.

## Limits

- With `group_materi_elasti_lade` the return to the apex is not used, and the
  result at the apex can be wrong.
- With hyperelasticity (`group_materi_hyper_*`) the apex is approximate: use
  small steps. Strains 1e-2 / 6e-3 / 2e-3 in one step gave -0.45 / 0.21 / 0.76
  instead of 1.0983, in 10 steps 1.088 / 1.092 / 1.096.
- With kinematic hardening (`materi_plasti_rho`) the apex can be missed by a
  few percent of `c`, without a warning.
- A free face and one very large step can need more global iterations than
  before (12 instead of 8 in one test). Use several steps.

## Differences with the Professional version

Equal on the cone. At the apex the Professional 02-08-2026 is right for most
equal extensions, but can be off when the strains differ (1.28 / 1.35 / 1.42
for strains 2e-3 / 1.2e-3 / 0.4e-3 in one step), without a warning. See
DIVERGENCES-PROFESSIONAL, row DRUCKPRAG-APEX.
