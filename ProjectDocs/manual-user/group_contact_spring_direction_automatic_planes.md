# group_contact_spring_direction_automatic_planes

Selects which coordinate components the automatic normal of contact springs may have.

**Status:** complete

## Description

A contact spring group can compute its normal direction automatically from the mesh, or
take it from `group_contact_spring_direction`. In the automatic case the direction is
built from the centroids of the elements that the two spring nodes belong to: it points
from the side of the first node towards the side of the second node.

This record is a mask on that direction. Each of the three space components has a switch:
`-no` sets the component to zero, so the normal lies in the plane spanned by the other
axes. The remaining vector is normalized again. A tunnel or a layered model can use it to
force a normal along one global axis.

The record applies only when the direction is automatic, that is with
`group_contact_spring_direction_automatic -yes` or without a `group_contact_spring_direction`
record, and it is read for 2D and 3D models only. Without the record all components are
kept (all `-yes`).

When the switches remove every component, the calculation stops with
`Error: please specify a valid contact spring direction for element` followed by the
element number and the line `(group_contact_spring_direction_automatic_planes removes every component)`.

## Syntax

    group_contact_spring_direction_automatic_planes <group> <switch_x> <switch_y> <switch_z>

`<group>` is the element group of the contact springs. The record always takes three
switches, also in 2D; in 2D only the first two act on the direction.

## Parameters

| Parameter | Meaning |
|---|---|
| `group` | Element group, integer index of the record. No default. |
| `switch_x` | `-yes` (keep the x component, default) or `-no` (zero it). Integer value, no unit. |
| `switch_y` | `-yes` (keep the y component, default) or `-no` (zero it). |
| `switch_z` | `-yes` (keep the z component, default) or `-no` (zero it). Not used in a 2D model. |

## Example

Two quad4 blocks joined by two contact springs with the normal computed automatically;
the x component is removed, so the normal becomes the y direction:

```tochnog
(
Two quad4 blocks joined by contact springs; the automatic normal direction
keeps only the y component.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_strain_total
materi_stress
end_initia
node 1  0.0 0
node 2  1.0 0
node 3  0.0 1
node 4  1.0 1
node 5  0.0 1
node 6  1.0 1
node 7  1 2
node 8  2 2
element 1  -quad4 1 2 3 4
element 2  -quad4 5 6 7 8
element 3  -contact_spring2 5 3
element_group 3 1
element 4  -contact_spring2 6 4
element_group 4 1
group_type 0  -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young  0  1.
group_type 1  -contact_spring
group_contact_spring_stiffness 1 1.e6 1.
group_contact_spring_direction_automatic 1 -yes
group_contact_spring_direction_automatic_planes 1 -no -yes -yes
bounda_dof     10  -ra 1 2 -ra -velx -vely
bounda_force   20  -ra 7 8 -ra -vely
bounda_time    20  1.
control_timestep 0  1. 1.
end_data
```

The run ends normally; `element_contact_spring_direction` holds the y normal and
`element_contact_spring_force` holds the normal force and the tangential force of each
spring.

## Output

None. The record modifies `element_contact_spring_direction` and
`element_contact_spring_force`, which the contact spring routine writes.

## Notes

- The record is read in `contactspring()` in `conspr.cc`. Its metadata is in
  `db_records.cc`, under the internal name `group_contactspring_direction_automatic_planes`;
  the spelling with underscores is mapped to it by `db_number()` in `database.cc`.
- The record is not read when the direction is given explicitly by
  `group_contact_spring_direction`, or when the model has no contact spring group.
- The automatic direction is built by `contactspring_side_direction()` in `conspr.cc` from
  the element centroids of the two spring nodes.

## Differences with the Professional version

No known differences.
