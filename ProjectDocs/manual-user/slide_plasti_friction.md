# slide_plasti_friction

Mohr-Coulomb friction cap of the elastic slide connection.

**Status:** complete

## Description

A slide geometry holds the nodes of its surface with an elastic connection to the plane: a normal spring of
stiffness `kn` and a tangential spring of stiffness `kt`. `slide_plasti_friction` adds a plastic cap to the
tangential spring. The tangential force grows with the tangential displacement until it reaches the Mohr-Coulomb
limit `c + |Fn| * tan(phi)`, where `Fn` is the compressive force in the normal spring; from then on the node slips
and the tangential force stays at the limit.

Without the record the tangential spring never yields. The cap is switched off by `control_slide_plasti_apply -no`
for a timestep; when no such control record exists the general [plasti_apply](plasti_apply.md) switch is used.

The node belongs to a slide when its starting coordinates lie on the slide geometry, or when a `node_slide` record
names it for that slide. The check is made on the starting coordinates, so a node that has slid far along the plane
stays a member.

## Syntax

```
slide_geometry         index -<geometry> <geometry_index>
slide_stiffness        index <kn> <kt>
slide_plasti_friction  index <phi> <c>
```

The index is the slide geometry index: the three records that belong to the
same slide carry the same index. `slide_geometry` takes the geometry item name
and its index after it. `slide_stiffness` is optional: without
`slide_stiffness` and without `slide_damping` the legacy penalty law of
[slide_geometry](slide_geometry.md) is used and the friction cap does not
apply.

## Parameters

| Parameter | Meaning |
|---|---|
| `phi` | Friction angle in radians. The coefficient in the cap is `tan(phi)`. |
| `c` | Cohesion, a force. |
| `kn` | Normal spring stiffness of the connection, per node. |
| `kt` | Tangential spring stiffness, per node. |

## Example

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_velocity_integrated
materi_stress
end_initia
node 1  0 0
node 2  1 0
node 3  0 1
node 4  1 1
element 1  -quad4 1 2 3 4
geometry_line 1  0. 0. 1. 0. 1.e-4
geometry_line 2  0. 1. 1. 1. 1.e-4
bounda_dof 0  -geometry_line 2 -vely
bounda_time 0  0. -1.e-2 1. -1.e-2 1.00001 0. 1.e10 0.
bounda_dof 1  -geometry_line 2 -velx
bounda_time 1  1.00001 1. 1.e10 1.
group_type 0  -materi
group_materi_elasti_young 0  1.0
slide_geometry 10  -geometry_line 1
slide_plasti_friction 10  0.523598 0.002
slide_stiffness 10  1.e3 1.e3
control_timestep 0  1.e-2 10.
target_item 0  -node_slide_force 1 1
target_value 0  -2.065482e-3 1.e-8
end_data
```

A block is pressed down on the bottom plane and then dragged along it. The friction angle is 30 degrees
(0.523598 rad) and the cohesion 0.002. The target checks the tangential force of node 1: the node slips at the cap
`0.002 + tan(30 deg) * Fn`, with `Fn = 1.134e-4`, giving 2.065482e-3 in magnitude.

## Output

Per slide node the program writes:

- `node_slide_force` — the force the material applies on the slide geometry, in the local frame: slot 0 is the
  normal component (`kn*un`, compression negative), slot 1 is minus the tangential force magnitude.
- `node_slide_f` — the yield value of the cap, `|Ft| - (c + |Fn| tan(phi))`; 0 means the node is at the limit.
- `node_slide_direction` — the local frame: the plane normal and the friction direction, which opposes the
  tangential displacement.

## Notes

- The normal spring is two-sided. `slide_plasti_tension` caps the largest tensile force the connection can take; when
  that record is absent there is no tension limit, so the connection does not open. The friction cap always uses
  the magnitude of the normal force, also when the connection is in tension.
- While a node slips the matrix keeps only a residual fraction of the tangential stiffness, 1e-2 by default or the
  second value of `slide_plasti_residual_stiffness`.
- In an axisymmetric model every force and stiffness acts on the whole ring of circumference `2*pi*r`, with `r` the
  radius of the node. The switch is [slide_axisymmetric](slide_axisymmetric.md).
- A record without a `slide_geometry` of the same index is an input error.
- The cap is a perfect plastic limit: there is no hardening and no softening.

## Differences with the Professional version

No known differences in the friction law. The cap uses the magnitude of the normal force, and an absent
`slide_plasti_tension` means no tension limit, as the Professional does. The slide damping law differs; see
[slide_damping](slide_damping.md).

- Without `slide_stiffness` and without `slide_damping` the GNU slides on the
  legacy penalty law of [slide_geometry](slide_geometry.md), a rigid
  frictionless wall, while the Professional applies no constraint at all from
  `slide_geometry` alone. See the `SLIDE-GEOMETRY-RIGID-WALL` row of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [slide_geometry](slide_geometry.md)
- [slide_axisymmetric](slide_axisymmetric.md)
- [slide_damping](slide_damping.md)
- [plasti_apply](plasti_apply.md)
- `slide_stiffness`, `slide_plasti_tension`, `control_slide_plasti_apply`, `node_slide`
