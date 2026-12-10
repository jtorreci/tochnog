# group_materi_plasti_bounda

## Description

Reduces the strength of a granular material next to a wall (manual
Professional 6.231 / 6.232). An element is on a wall when a velocity (or
displacement) of one of its nodes is prescribed by one of the listed
`bounda_dof` records. On the wall the friction angle, the dilatancy angle
and the cohesion of the Mohr-Coulomb-type laws (mohr_coul and its
hardening / softening variant, druck_prag, matsuoka_nakai, the direct
Mohr-Coulomb laws) are multiplied by a factor, default 2/3.

## Input

```
group_materi_plasti_bounda <group> <bounda_index_1> <bounda_index_2> ...
group_materi_plasti_bounda_factor <group> <factor_1> <factor_2> ...
```

- `<bounda_index_k>`: index of a `bounda_dof` (or `bounda_unknown`)
  record. Only the nodes that this record bounds put an element on the
  wall; nodes bounded only by other records do not count. A value is
  never read as an element group.
- `<factor_k>`: the reduction factor of the walls of `<bounda_index_k>`.
  When fewer factors than indices are given, the last factor applies to
  the remaining indices. Without the record the factor is 2/3; 0 gives a
  smooth wall.

The GNU names `group_materi_plasti_boundary` /
`group_materi_plasti_boundary_factor` are the same records.

## Example

```
bounda_dof 0 -ra 1 2 3 -ra -velx -vely
bounda_dof 3 6 -velx
group_materi_plasti_bounda 0 3
group_materi_plasti_bounda_factor 0 0.5
```

Only the elements that contain node 6 are on the wall (factor 0.5); the
elements on the bottom nodes 1-3 are not. Full input:
`validation-suite/test-2026/group_materi_plasti_bounda_index1.dat`.

## Differences with the Professional version

- Detection and per-index factors are equal to the Professional
  02-08-2026 (C115, 2026-12-09).
- Since C115 (2026-12-09) the wall also reduces, as in the Professional:
  camclay (M times the factor, equal to the Professional); hardsoil (phi
  and c times the factor in the failure stress only, psi and the moduli
  unchanged, same pattern as the Professional); hypoplasticity (the
  deviatoric part of the stress increment times the factor; converges to
  the Professional as the time step is refined, a time-integration gap
  remains: hypo1 sigyy -825.13 against -820.89 at dt 0.001).
- The tension law (`group_materi_plasti_tension`) on a wall has its
  tensile strength multiplied by the factor, as the Professional 02-08-2026
  (C115, 2026-12-10), although the manual does not list it: 1D bar with
  strength 1 gives sigxx 0.666667 (0.5 with factor 0.5). Tests
  `group_materi_plasti_bounda_tension1`, `_tension_factor1`.
- Hypoplasticity: the path equals the Professional up to about half of the
  biaxial test (other/hypo1 with a wall, sigyy -468.61 / -468.81 at
  t 0.01); the gap grows near the critical state (-656.04 / -657.57 at
  t 0.02, -820.89 / -825.13 at the end). Open (class B WALL-DETECTION).
