# group_spring_direction

Sets the axis along which the springs of an element group carry force.

**Status:** complete

## Description

A spring element works along one straight direction. This record gives that direction for
the springs of a group. It is required for a `-spring1` element, which has one node; a
`-spring2` element takes the axis from its first to its second node when the record is
absent, using the initial coordinates.

The spring deforms along the direction only: the elongation of a `-spring2` is the
relative displacement of its two nodes projected on the direction, and the elongation of a
`-spring1` is the displacement of its node projected on the direction. The spring force is
the stiffness of the group times that elongation, or the value of the nonlinear stiffness
diagram, limited by `group_spring_plasti`. The force acts along the direction: `+F dir` at
the first node and `-F dir` at the second node of a `-spring2`, and `-F dir` at the node
of a `-spring1`. A positive force is tension.

Motion perpendicular to the direction gives no force, and the direction does not rotate
with the nodes. The response is therefore linear and independent of the number of steps:
one step or several give the same force. The spring carries force only when
`group_spring_stiffness` or `group_spring_stiffness_nonlinear` is given for the group.

## Syntax

    group_spring_direction <group> <dir_x> <dir_y>
    group_spring_direction <group> <dir_x> <dir_y> <dir_z>

The record takes one value per space dimension: two in a 2D model and three in a 3D model.
`<group>` is the element group of the springs. The vector is normalized, so any non-zero
length is accepted.

## Parameters

| Parameter | Meaning |
|---|---|
| `group` | Element group, integer index of the record. No default. |
| `dir_x`, `dir_y`, `dir_z` | Spring direction in global axes, one double per space dimension, no unit. Range: not the zero vector. Default for a `-spring2`: the direction from the first to the second node in the initial geometry. No default for a `-spring1`: the record is required. |

A zero vector stops with `Error: please specify a direction in GROUP_SPRING_DIRECTION.` A
`-spring1` without the record is an input error on the record.

## Example

A `-spring2` from (0, 0) to (1, 0) with stiffness 10 and direction (1, 1); node 2 is moved
by (0.3, 0.1):

```tochnog
(
Oblique spring2 from (0,0) to (1,0) with the direction (1,1).
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
end_initia
node 1 0. 0.
node 2 1. 0.
element 1 -spring2 1 2
group_type 0 -spring
group_spring_stiffness 0 10.
group_spring_direction 0 1.0 1.0
bounda_dof 1 1 -velx -vely
bounda_time 1 0.
bounda_dof 2 2 -velx
bounda_time 2 0.3
bounda_dof 3 2 -vely
bounda_time 3 0.1
control_timestep 10 1.0 1.
end_data
```

The elongation is `(0.3 + 0.1) / sqrt(2) = 0.2828`, so `element_spring_force` is
`10 * 0.2828 = 2.8284` in tension.

## Output

- `element_spring_direction`: the normalized direction, one value per space dimension, for
  each spring.
- `element_spring_force`: the spring force, for each spring.

## Notes

- The record is read in `spring()` in `spring.cc`. The metadata is in `db_records.cc`.
- The elongation is the projection of the node displacement on the fixed direction, so
  the element stiffness is `k * dir * dir^T` and the force acts along the same direction.
- The stiffness is `group_spring_stiffness`, or the tangent of
  [group_spring_stiffness_nonlinear](group_spring_stiffness_nonlinear.md); the force limit
  is `group_spring_plasti`. The spring memory options are described in
  [group_spring_memory](group_spring_memory.md).
- The record requires `materi_displacement` or `materi_velocity_integrated`.

## Differences with the Professional version

No known differences.

## See also

- [group_spring_memory](group_spring_memory.md)
- [group_spring_stiffness_nonlinear](group_spring_stiffness_nonlinear.md)
