# bounda_dof_radial

Prescribes the velocity of the selected nodes radially with respect to a fixed point.

**Status:** complete

## Description

With `bounda_dof_radial` the value prescribed by a `bounda_dof` record is turned into a velocity directed radially with respect to a point `(x, y, z)` given by the record.

For each velocity dof listed in the `bounda_dof` record of the same index, the prescribed value is multiplied by the cosine of the angle between the coordinate axis of that dof and the direction from the point to the node: the `-velx` value by `(x_node - x)/r`, the `-vely` value by `(y_node - y)/r`, with `r` the distance from the node to the point. A record that lists all velocity components therefore prescribes a vector directed away from the point (or towards it with a negative load) whose size is the load of the `bounda_time` table: a node at unit distance from the point moves with the load. A record that lists one component only scales that component.

Use it for a radial flow or for the expansion or contraction of a mesh around a point. In 2D only the in-plane coordinates are used, in 1D only the x coordinate.

## Syntax

```
bounda_dof <index> <node selection> -velx -vely -velz
bounda_dof_radial <index> <x> <y> <z>
bounda_time <index> <time> <load> ...
```

All three coordinates must be written in every dimension; the components beyond the number of space dimensions are ignored.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Boundary index; it must be the index of the `bounda_dof` record whose load is scaled. |
| `x`, `y`, `z` | Coordinates of the point from which the radial direction is measured. |

## Example

A 2 x 2 mesh of `-quad4` elements with the bottom edge held. Node 6, at `(2, 1)`, has `-velx` and `-vely` prescribed with a load of 1. The point is `(1, 2)`. The direction from the point to node 6 is `(1, -1)` with length `sqrt(2)`, so the node gets the velocity `(0.707107, -0.707107)`.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 2 0
node 4 0 1
node 5 1 1
node 6 2 1
node 7 0 2
node 8 1 2
node 9 2 2
element 1 -quad4 1 2 4 5
element 2 -quad4 2 3 5 6
element 3 -quad4 4 5 7 8
element 4 -quad4 5 6 8 9
group_type 0 -materi
group_materi_elasti_young 0 100.
group_materi_elasti_poisson 0 0.
group_materi_memory 0 -total_linear
bounda_dof 0 -ra -from 1 -to 3 -ra -velx -vely
bounda_time 0 0. 0. 10. 0.
bounda_dof 1 -ra 6 -ra -velx -vely
bounda_time 1 0. 1. 10. 1.
bounda_dof_radial 1 1. 2. 0.
control_timestep 0 1. 1.
target_item 0 -node_dof 6 -velx
target_value 0 0.7071067811865476 1.e-8
target_item 1 -node_dof 6 -vely
target_value 1 -0.7071067811865476 1.e-8
end_data
```

Look at `node_dof  6  0.707106781187 -0.707106781187 ...` in the `.dbs` file: the velocity points from the point `(1, 2)` to node 6.

## Notes

- The record is switched off when the point is the origin `(0, 0, 0)`: the test that activates the scaling is a non-zero component of the three coordinates. In 2D, where `z` is not used, a nonzero `z` switches the record on for a point at the in-plane origin (for example `0. 0. 1.`). A node that coincides with the point has `r = 0` and is left unscaled, without an error.
- The scaling applies to the velocity dofs of the record only; other dofs of the same `bounda_dof` record are unaffected.
- The record requires a `bounda_dof` record at the same index (`data_required` in `db_records.cc`); with a `bounda_unknown` record the run stops with `can only be used in combination with : bounda_dof`, unless `check_combination -no` is set.
- It applies after the load has been computed, including [bounda_factor](bounda_factor.md) and [bounda_factor_parabolic_x](bounda_factor_parabolic_x.md).

## Differences with the Professional version

- In 2D the Professional manual asks for the two in-plane coordinates only; here the record needs all three values in every dimension, and the unused ones are ignored. No row in the divergence table.

## See also

- [bounda_dof](bounda_dof.md)
- [bounda_dof_cylindrical](bounda_dof_cylindrical.md)
- [bounda_factor](bounda_factor.md)
