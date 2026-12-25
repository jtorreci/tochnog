# control_print_node_angular

`control_print_node_angular` makes `control_print_node` with the same index write one angle in degrees instead of the nodal coordinates.

**Status:** complete

## Description
The record switches the coordinate columns of [control_print_node](control_print_node.md) at the same control index to a single angle in degrees. The angle is measured from one positive global axis toward another around a middle point, which defaults to the origin and can be set by [control_print_node_angular_middle](control_print_node_angular_middle.md).

The axis pair is selected by the switch values:

| Switches | Angle from | Formula in degrees |
|---|---|---|
| `-yes -yes -no` | +x toward +y | `atan2(y - ym, x - xm)` |
| `-no -yes -yes` | +y toward +z | `atan2(z - zm, y - ym)` |
| `-yes -no -yes` | +x toward +z | `atan2(z - zm, x - xm)` |

In 2D exactly two values are accepted and they must be `-yes -yes`, which selects the `+x` toward `+y` angle. In 3D exactly three values are required and exactly one of the three rows above is accepted. In 1D the record is an input error. Any other switch combination is an input error.

## Syntax
```
control_print_node_angular <index> <-yes|-no> <-yes|-no> [-yes|-no]
```
Two switches in 2D, three in 3D.

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Integer control index of the parent `control_print_node`. |
| switches | `-yes` or `-no`. In 2D only `-yes -yes`. In 3D one of `-yes -yes -no`, `-no -yes -yes`, `-yes -no -yes`. |

## Example
A unit square with the middle point at `(0.5, 0.5)`. The four lines of `vely.0020` carry the angles of nodes 1 to 4 in degrees: `-135`, `-45`, `135` and `45`, followed by their `vely` values.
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
control_print_node  20  -node_dof -vely
control_print_node_angular  20  -yes -yes
control_print_node_angular_middle  20  0.5 0.5
control_timestep  20  1 1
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
The files of [control_print_node](control_print_node.md) are written as before, but each line begins with the angle in degrees in `%.12e` format instead of the coordinate columns, followed by the printed value.

## Notes
Record metadata is defined in `db_records.cc` `db_records_initialize()`: `control_print_node_angular` is a variable-length `INTEGER` record with capacity for three values and class `CONTROL` whose required parent is `control_print_node` at the same index. The required-parent check is enforced by the input check (`data_required`), so a `control_print_node_angular` without a matching `control_print_node` is an input error.

`print_node.cc` `print_node()` reads the record when it prints a `control_print_node` index and validates the dimension rules described above. The angle is computed by the internal helper `node_angle_degrees()`, which uses `atan2` on the differences from the middle point and converts radians to degrees.

## Differences with the Professional version
None known.

## See also
[control_print_node](control_print_node.md), [control_print_node_angular_middle](control_print_node_angular_middle.md), [control_print_node_sort](control_print_node_sort.md)
