# group_beam_inertia

Gives the section inertias and the torsional constant of the beams of an element group.

**Status:** complete

## Description

A beam element bends about an axis perpendicular to its length, and a 3D beam also twists.
The stiffness of those deformations is proportional to the section quantities of this
record: the second moments of area about the two local axes and the torsional constant.
The local axes are described in [group_beam_direction_z](group_beam_direction_z.md).

The record takes up to three values in the order `Iyy Izz J`:

- `Iyy` is used by the bending in the local x-z plane.
- `Izz` is used by the bending in the local x-y plane. The classic 2D beam, whose local
  axes are the global x and y axes, also bends with `Izz`.
- `J` is used by the torsion about the local x axis.

The bending stiffness is `E * I` and the torsional stiffness `G * J`, with `E` from
`group_beam_young` and `G` from `group_beam_shear`. A beam without the record, or a group
index for which it was not given, has all three values 0 and carries no bending
stiffness.

For compatibility with older input files the record also accepts one or two values: one
value is used for both `Iyy` and `Izz` with `J = 0`; two values are `Iyy` and `Izz` with
`J = 0`.

The rotation dof of a 2D beam is `rotz`. The names `-rotx` and `-roty` are accepted in
`bounda_dof` but fix no dof in 2D, so `rotz` stays free unless it is named itself.

## Syntax

    group_beam_inertia <group> <Iyy> <Izz> <J>
    group_beam_inertia <group> <I>
    group_beam_inertia <group> <Iyy> <Izz>

`<group>` is the element group. One, two or three values may be given.

## Parameters

| Parameter | Meaning |
|---|---|
| `group` | Element group, integer index of the record. No default. |
| `Iyy` | Second moment of area about the local y axis, double, unit length^4. Any real value; no range check. Default 0. |
| `Izz` | Second moment of area about the local z axis, double, unit length^4. Any real value; no range check. Default 0. |
| `J` | Torsional constant, double, unit length^4. Any real value; no range check. Default 0. |

With a single value `I`, both `Iyy` and `Izz` take that value and `J` stays 0.

## Example

A 2D cantilever of length 1 with `E = 100`, tip force 0.01 in y, and `Iyy = 1`,
`Izz = 2`, `J = 3`:

```tochnog
(
2D cantilever beam: Iyy 1, Izz 2, J 3; the 2D beam bends about local z with Izz.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
beam_rotation
end_initia
node 1 0 0
node 2 1 0
element 1 -beam 1 2
group_type 0 -beam
group_beam_young 0 100
group_beam_shear 0 50
group_beam_inertia 0 1 2 3
group_beam_memory 0 -total_linear
bounda_dof 0 1 -velx -vely -rotz
bounda_force 1 2 -vely
bounda_time 1 0.01
control_timestep 0 1. 1.
end_data
```

The tip displacement in y is `P L^3 / (3 E Izz) = 1.6667e-5`: the 2D beam bends with the
second value, `Izz`.

## Notes

- The record is read in `beam.cc`: `beam_2d()` takes the first value of a one-value record
  or the second value of a longer record as `Izz` for the classic 2D beam; `beam_local()`
  fills `Iyy`, `Izz` and `J` from one, two or three values. The record metadata is in
  `db_records.cc`.
- A beam with a local z record, a beam in 3D and a beam with
  `group_beam_force_moment_plasti` use `beam_local()`, which uses all three values. A
  `-truss_beam` element combines the same beam stiffness with the truss stiffness.
- The beam has no axial stiffness; its stiffness matrix has no term in the local x
  translation.

## Differences with the Professional version

No known differences. The one-value and two-value forms are GNU extensions that accept
older input files; the Professional version only defines the three-value form.

## See also

- [group_beam_direction_z](group_beam_direction_z.md)
- [group_beam_memory](group_beam_memory.md)
