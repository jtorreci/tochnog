# bounda_dof_cylindrical

Prescribes the velocity of the selected nodes radially with respect to a line through two points.

**Status:** complete

## Description

With `bounda_dof_cylindrical` the value prescribed by a `bounda_dof` record is turned into a velocity directed radially with respect to an axis. The axis is the line through the two points `first` and `second` given by the record.

For each velocity dof listed in the `bounda_dof` record of the same index, the prescribed value is multiplied by the cosine of the angle between the coordinate axis of that dof and the direction from the nearest point of the axis to the node: the `-velx` value by `(x - x_proj)/r`, the `-vely` value by `(y - y_proj)/r`, with `r` the distance from the node to the line and `(x_proj, y_proj)` the orthogonal projection of the node on the line. A record that lists all velocity components therefore prescribes a vector directed away from the axis (or towards it with a negative load) whose size is the load of the `bounda_time` table: a node at unit distance from the line moves with the load. A record that lists one component only scales that component, which is rarely what you want.

Use it for a flow or an expansion around an axis, for example a borehole or a tunnel. In 2D only the in-plane components take part: the axis is the in-plane line through the two given points. If the points differ only in their ignored out-of-plane coordinates, the projected axis has zero length and the record scales nothing. In 1D only the x component is used.

## Syntax

```
bounda_dof <index> <node selection> -velx -vely -velz
bounda_dof_cylindrical <index> <x_first> <y_first> <z_first> <x_second> <y_second> <z_second>
bounda_time <index> <time> <load> ...
```

All six coordinates must be written in every dimension; the components beyond the number of space dimensions are ignored.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Boundary index; it must be the index of the `bounda_dof` record whose load is scaled. |
| `x_first`, `y_first`, `z_first` | First point of the axis. |
| `x_second`, `y_second`, `z_second` | Second point of the axis. |

## Example

A 2 x 2 mesh of `-quad4` elements with the bottom edge held. Node 6, at `(2, 1)`, has `-velx` and `-vely` prescribed with a load of 1. The axis is the vertical line through `(1, 0)` and `(1, 2)`. The projection of node 6 on that line is `(1, 1)`, the direction to the node is `(1, 0)`, so the node gets a velocity of 1 in x and 0 in y.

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
bounda_dof_cylindrical 1 1. 0. 0. 1. 2. 0.
control_timestep 0 1. 1.
target_item 0 -node_dof 6 -velx
target_value 0 1. 1.e-8
target_item 1 -node_dof 6 -vely
target_value 1 0. 1.e-8
end_data
```

Look at `node_dof  6  1 0 1 0 ...` in the `.dbs` file: the velocity of node 6 is `(1, 0)`, radial to the axis.

## Notes

- The two points must differ; if they coincide the projection has no direction and the values are left unscaled without an error.
- A node that lies on the axis has `r = 0`; its velocity is left unscaled, again without an error.
- The record is switched off when the first point is the origin `(0, 0, 0)`: the test that activates the scaling looks at the first three values only. In 2D and 3D give the axis a nonzero point, and in 2D, where `z` is not used, a nonzero `z` of the two points switches the record on for a line through the in-plane origin (for example `0. 0. 1.` and `0. 2. 1.` for the vertical line through the origin).
- The scaling applies to the velocity dofs of the record only; other dofs of the same `bounda_dof` record are unaffected.
- The record requires a `bounda_dof` record at the same index (`data_required` in `db_records.cc`); with a `bounda_unknown` record the run stops with `can only be used in combination with : bounda_dof`, unless `check_combination -no` is set.
- It applies after the load has been computed, including [bounda_factor](bounda_factor.md) and [bounda_factor_parabolic_x](bounda_factor_parabolic_x.md).

## Differences with the Professional version

- In 2D the Professional manual asks for the four in-plane coordinates only; here the record needs all six values in every dimension, and the unused ones are ignored. No row in the divergence table.

## See also

- [bounda_dof](bounda_dof.md)
- [bounda_dof_radial](bounda_dof_radial.md)
- [bounda_factor](bounda_factor.md)
