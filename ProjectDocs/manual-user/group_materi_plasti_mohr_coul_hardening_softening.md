# group_materi_plasti_mohr_coul_hardening_softening

## Description

`group_materi_plasti_mohr_coul_hardening_softening` is the hardening /
softening version of the classic Mohr-Coulomb law
(`group_materi_plasti_mohr_coul`). The yield surface is the SAME classic
Mohr-Coulomb surface

```
f = 0.5*(sig_max - sig_min) + 0.5*(sig_max + sig_min)*sin(phi) - c*cos(phi)
```

(where `sig_max`/`sig_min` are the largest/smallest principal stresses,
tension positive), but the cohesion and the friction angles vary LINEARLY
with the accumulated equivalent plastic shear strain `kappa`:

- at `kappa = 0` the law uses `phi_0 c_0 phi_flow_0`;
- at `kappa = kappa_shear_crit` the law uses `phi_1 c_1 phi_flow_1`;
- for `kappa > kappa_shear_crit` the final values are kept constant.

`kappa` is accumulated by the standard plasticity driver as
`kappa = integral sqrt(0.5 * depsp:depsp)` over the plastic strain increment
(the `materi_plasti_kappa` dof). Softening is obtained with
`c_1 < c_0` (or `phi_1 < phi_0`); hardening with `c_1 > c_0`.
When `materi_plasti_kappa_shear` is declared, the law reads `kapsh` (the
shear part of the plastic strain) instead of `kappa`.

The yield surface and the flow direction (the dilatancy angle
`phi_flow`) use the `kappa` of the previous global iteration at the
integration point, as the Professional 02-08-2026 (C151, 2026-12-06). At
convergence of the global iterations this is the end-of-step value; with
few iterations the result depends on their number, as in the
Professional.

## Uso

Place it in the data part, in the element group definition, together with
`materi_plasti_kappa` in the initialization part:

```
materi_plasti_kappa
end_initia
...
group_type 0  -materi
group_materi_elasti_young 0  1000.0
group_materi_elasti_poisson 0  0.0
group_materi_plasti_mohr_coul_hardening_softening 0
                        0.    ( phi_0 = 0 deg )
                        80.   ( c_0 )
                        0.    ( phi_flow_0 = 0, no dilatancy )
                        0.    ( phi_1 = 0 deg )
                        20.   ( c_1: softening )
                        0.    ( phi_flow_1 = 0, no dilatancy )
                        0.5   ( kappa_shear_crit )
```

## Parámetros

| Record | Parameters | Meaning |
|--------|------------|---------|
| `group_materi_plasti_mohr_coul_hardening_softening` | `phi_0 c_0 phi_flow_0 phi_1 c_1 phi_flow_1 kappa_shear_crit` | Initial (index `_0`) and final (index `_1`) yield/flow friction angles (rad), cohesions, and `kappa` at which the final values are reached. |

- `phi` and `c` enter the YIELD surface; `phi_flow` enters the FLOW
  direction (associated flow when `phi_flow = phi`, non-associated
  otherwise).
- The interpolation is linear in `kappa/kappa_shear_crit`, clamped to
  `[0, 1]`.
- The accumulated `kappa` is the `materi_plasti_kappa` node dof; the
  standard plastic driver (cutting plane, `plasti_kappa`, boundary
  reduction) performs the integration.
- For softening runs, set `control_timestep_iterations` (e.g. 8) so the
  plastic return can chase the downward-moving surface; with the default
  single global iteration the stress stays above the current surface
  (weak kappa coupling). Use several small time steps so `kappa` grows
  gradually instead of jumping past `kappa_shear_crit` in one step.

## Validation

Uniaxial tension rig with `phi = 0` (Tresca-like, smooth path): the tensile
strength is `sig_t = 2*c(kappa)`. With `c_0 = 80`, `c_1 = 20`,
`kappa_shear_crit = 0.5` and a 20-step rig (`dt = 0.02`, total strain 0.4),
the measured `kappa` is 0.318 -> ratio 0.636 -> `c = 41.8` -> analytic
`sig_t = 83.6`; the measured `sigxx = 81.9` (98%). Test `mmchs_soft` in
`scripts/build_safe.sh`.

Test `validation-suite/test-2026/mohr_coul_hs_flow_kapsh1.dat`: one quad4
in vertical compression, 10 steps of -0.01, with `kapsh` and
`0.5 10 0.1 0.3 2 0.05 0.01`. With 40 iterations per step it gives
`sigyy = -5.53280` and `kapsh = 9.95255e-3`; the Professional 02-08-2026
gives -5.53282 and 9.95254e-3.

## Stress states at an edge or at the tensile apex

Since 2026-12-16 (C199) the law uses the edge and apex return of
`group_materi_plasti_mohr_coul`, with `c`, `phi` and `phi_flow` at the
current `kappa_shear`. Two equal principal stresses stay equal, and tension
beyond the surface ends at the apex `c cot(phi)`. Before, the result at the
apex was arbitrary (up to -85 for a correct value of 0.32). Use enough global
iterations (`control_timestep_iterations`) for the hardening variable; the
limits listed in `group_materi_plasti_mohr_coul` (trials in the outer half of
the zone near an edge, Lade elasticity with coarse steps) apply here too.

Combined with `group_materi_plasti_tension`, a stress near the compression
edge can end off the surface without a warning (2 of 36 random paths, BACKLOG
C200; the classic law has the same limit).

Tests `mohr_coul_hs_apex1/2`, `mohr_coul_hs_edge1` and
`mohr_coul_hs_near_edge_direct1` in `validation-suite/test-2026`.

## Differences with the Professional version

- Near an edge and at the tensile apex the Professional 02-08-2026 is off the
  analytic answer and depends on the number of steps: isotropic tension with
  constant parameters (apex 0.549) gives -0.77 / -0.13 / -1.37 with 100 steps
  (divergence MC-HS-EDGE-APEX). Exactly on an edge both are analytic.

- The Professional stops with `materi_plasti_kappa_shear should be
  initialised` when `materi_plasti_kappa_shear` is not declared. The GNU
  then uses `kappa` (GNU extension).
- With few global iterations per step both programs give the same
  non-converged answer since 2026-12-06 (C151 closed; 2 iterations:
  sigyy -5.832, before -3.62 in the GNU). Use enough iterations
  (`control_timestep_iterations`) to reach the converged answer.
