# materi_plasti_phimob

Initialization record that adds the mobilized friction angle, in degrees, to the nodal dof records.

**Status:** complete

## Description

`materi_plasti_phimob` is an initialization record. It adds one scalar
dof, named `phimob`, to the `node_dof` records. The dof holds the
mobilized friction angle of the current stress state, in degrees: the
angle for which the Mohr-Coulomb yield function

```
f = 0.5 (s2 - s0) + 0.5 (s2 + s0) sin(phi_mob) - c cos(phi_mob)
```

is zero. `s0` and `s2` are the smallest and largest principal stresses
(tension positive) and `c` is the cohesion of the group.

The value is a measure of how close the stress state is to yielding:
at yield with small cohesion `phi_mob` equals the friction angle of the
law; with substantial cohesion it can exceed it. Negative values mean
the stress state is far from yield. The angle is available for the
groups with an explicit cohesion, `group_materi_plasti_mohr_coul` and
`group_materi_plasti_mohr_coul_direct`; other groups get 0.

The record needs `materi_stress`. The dof can be reported as `phimob` in
`target_item`, `post_point_dof`, plot filters and control resets.

## Syntax

```
materi_velocity
materi_displacement
materi_stress
materi_strain_plasti
materi_plasti_phimob
end_initia
```

The record takes no index and no value; it adds one scalar dof.

## Parameters

| Parameter | Meaning |
|---|---|
| `phimob` | Mobilized friction angle of the material point, in degrees (dof name). |

## Example

The Mohr-Coulomb square of the plasticity pages at yield: the friction
angle is 0.5 rad, so `phimob` reaches 28.6479 degrees.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_plasti
materi_plasti_phimob
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
group_materi_plasti_mohr_coul 0 0.5 1. 0.
geometry_line 1 0 0 1 0 0.01
geometry_line 2 0 0 0 1 0.01
geometry_line 3 0 1 1 1 0.01
bounda_dof 0 -geometry_line 1 -vely
bounda_dof 1 -geometry_line 2 -velx
bounda_dof 2 -geometry_line 3 -vely
bounda_time 2 0 -0.02 100 -0.02
control_timestep 0 0.1 1.
target_item 0 -node_dof 4 -phimob
target_value 0 28.6479 1.e-3
end_data
```

At node 4 the mobilized friction angle reaches 28.6479 degrees, the
friction angle 0.5 rad of the law, while the axial stress is the converged
plastic -3.39353.

## Notes

- The angle is computed in degrees. The equations of the law use
  radians.
- The root is searched in [-90, 90] degrees. When the equation has two
  roots there, the one with the smaller absolute value is taken; when it
  has none, the value is 90.
- The cohesion is read from the group record of
  `group_materi_plasti_mohr_coul` or
  `group_materi_plasti_mohr_coul_direct`; with `r = sqrt(b*b + c*c) = 0`
  the value is 0.
- The dof label reuses the word `phimob` of the post-calculation
  operator, so `-phimob` names this dof in target and print records.
- The value is a function of the stress of the step only; it is not a
  history state.

## Differences with the Professional version

No known differences.

## See also

- [group_materi_plasti_mohr_coul](group_materi_plasti_mohr_coul.md)
- [group_materi_plasti_mohr_coul_direct](group_materi_plasti_mohr_coul_direct.md)
- [materi_plasti_kappa](materi_plasti_kappa.md)
- [control_reset_dof](control_reset_dof.md)

## History

- Tests: `test-2026/materi_plasti_phimob1` (at yield: 28.6479),
  `materi_plasti_phimob2` (elastic, c 1: 5.39561),
  `materi_plasti_phimob3` (`mohr_coul_direct`),
  `materi_plasti_phimob4` (Drucker-Prager: 0).
