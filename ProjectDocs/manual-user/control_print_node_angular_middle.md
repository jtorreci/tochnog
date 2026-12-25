# control_print_node_angular_middle

`control_print_node_angular_middle` sets the middle point around which `control_print_node_angular` measures its angle.

**Status:** complete

## Description
The record defines the reference point `(xm, ym, zm)` used by [control_print_node_angular](control_print_node_angular.md) at the same control index. The angle is computed from the coordinate differences relative to this point. When the record is absent the middle point is `(0, 0, 0)`.

Exactly `ndim` real values must be given: two in 2D and three in 3D. Any other count is an input error. The record has no effect on its own; it only changes the angle written by the companion angular record, and it requires an active `control_print_node_angular` at the same index.

## Syntax
```
control_print_node_angular_middle <index> <x_middle> <y_middle> [<z_middle>]
```
Two values in 2D, three in 3D.

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Integer control index of the parent `control_print_node_angular`. |
| `x_middle y_middle z_middle` | Real middle-point coordinates in model length units. Exactly `ndim` values; default `0 0 0` when the record is absent. |

## Example
A unit square with the middle point at its centre `(0.5, 0.5)`. Node 4 at `(1, 1)` receives the angle `45` degrees in `vely.0084`.
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia

bounda_time  0  0 0 100 0
bounda_time  1  0 0 100 0
bounda_time  2  0 -0.01 100 -0.01
bounda_unknown  0  -ra 1 4 -ra -velx
bounda_unknown  1  -ra 1 2 -ra -vely
bounda_unknown  2  -ra 3 4 -ra -vely
control_print_node  84  -node_dof -vely
control_print_node_angular  84  -yes -yes
control_print_node_angular_middle  84  0.5 0.5
control_timestep  84  1 1
element  1  -quad4 1 2 3 4
element_group  1  0
group_materi_density  0  1
group_materi_elasti_poisson  0  0
group_materi_elasti_young  0  1000
group_materi_memory  0  -total
group_type  0  -materi
node  1  0 0
node  2  1 0
node  3  0 1
node  4  1 1
options_convection   -no
options_inertia   -no
options_mesh   -fixed_in_space -fixed_in_space
options_processors   1
options_stabilization   -static
end_data
```

## Output
No file is written by this record itself. It changes the angle column of the files written by [control_print_node](control_print_node.md) through [control_print_node_angular](control_print_node_angular.md).

## Notes
Record metadata is defined in `db_records.cc` `db_records_initialize()`: `control_print_node_angular_middle` is a `DOUBLE_PRECISION` record of three values of class `CONTROL` whose required parent is `control_print_node_angular` at the same index. The input check enforces that parent relation.

`print_node.cc` `print_node()` initializes the middle point to zero and then reads this record when it is active at the control index. It checks that the number of values is 2 in 2D or 3 in 3D before copying them into the middle point.

## Differences with the Professional version
None known.

## See also
[control_print_node](control_print_node.md), [control_print_node_angular](control_print_node_angular.md)
