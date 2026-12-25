# control_print_interface_stress

`control_print_interface_stress` appends the stresses of interface elements to `interface_stress` files.

**Status:** complete

## Description
The record prints the interface normal and tangential stresses of the elements whose `element_group` points to a group with a `group_interface` record. It is evaluated at the allowed prints of its control index and appends one or more lines per print.

For every interface element the normal stress is the first value of `element_interface_force_norm` when that record exists, and otherwise `kn` times the first value of `element_interface_strain_normal`, where `kn` is the first value of `group_interface_materi_elasti_stiffness` of the element group. The first tangential stress is the first value of `element_interface_force_tang` (0 when the record is absent); in 3D the second tangential stress is the first value of `element_interface_force_tang2` (0 when absent). The values are those stored for the last converged step.

In 2D the record defines a straight projection axis from `(xstart, ystart)` to `(xend, yend)` with `control_print_interface_stress_2d_coordinates`, default `(0,0)` to `(1,0)`. Every interface element is projected onto this axis; there is no geometric clipping to a segment, so an element outside the line segment is still written. One line is written for every node of every interface element: the distance of the node from the axis start projected along the axis direction, the normal stress and the tangential stress.

In 3D one line is written for each selected interface element: the centroid coordinates `x y z` of the element, the normal stress, the first tangential stress and the second tangential stress. An optional geometry record keeps only interface elements with at least one node in the geometry. An optional order record sorts the lines by the centroid coordinate (`-x`, `-y` or `-z`); any other order value keeps element-number order. At most 4096 lines are written per print.

The file switch controls the name: `-separate_index` writes `interface_stress.<index>`, `-separate_sequential` writes `interface_stress.<counter>` with one counter starting at 0 for all prints and indices, and `-no` suppresses the output. Any other accepted token falls back to the indexed file. Files are opened in append mode.

## Syntax
```
control_print_interface_stress                 <index>  <-separate_index|-separate_sequential|-no>
control_print_interface_stress_2d_coordinates  <index>  <xstart> <ystart> <xend> <yend>
control_print_interface_stress_3d_geometry     <index>  <geometry_item> <geometry_index>
control_print_interface_stress_3d_order        <index>  <-x|-y|-z>
```
`<index>` is the control index of the print.

## Parameters
| Parameter | Meaning |
| --- | --- |
| `index` | Integer control index of the print. |
| switch | `-separate_index` or any other token writes `interface_stress.<index>`; `-separate_sequential` writes `interface_stress.<n>` per print; `-no` writes nothing. |
| `xstart ystart xend yend` | Real endpoints of the 2D projection axis, in model length units. Default `0 0 1 0` when the record is absent. The projection divides by the axis length; the reader performs no separate zero-length check. |
| `geometry_item geometry_index` | Geometry entity name (negative keyword such as `-geometry_line`) and integer index for the 3D filter. Only interface elements with at least one node inside the geometry are printed; the check uses the `node_start_refined` coordinates and exact projection. |
| `-x` / `-y` / `-z` | Sort the 3D lines in ascending order of the named centroid coordinate. Any other value leaves element-number order. |

## Example
The model has a three-element hex8 mesh with the middle element in an interface group (`group_interface 10 -yes`). Only element 2 is an interface element, with centroid `(1.5, 0.5, 0.5)`; `interface_stress.0` holds its one 3D line.
```tochnog
echo -no
number_of_space_dimensions 3
derivatives
materi_velocity
materi_velocity_integrated
materi_strain_total
materi_stress
number_of_integration_points 8
end_initia
inertia_apply -yes

bounda_time  0  0 0 100 0
bounda_time  1  0 0 100 0
bounda_time  2  0 0 100 0
bounda_time  3  0 -0.1 100 -0.1
bounda_unknown  0  -ra 1 5 3 7 -ra -velx
bounda_unknown  1  -ra 1 2 3 4 -ra -vely
bounda_unknown  2  -ra 5 6 7 8 -ra -vely
bounda_unknown  3  -ra 9 10 11 12 13 14 15 16 -ra -velx
control_print_interface_stress  0  -separate_index
control_print_interface_stress_3d_order  0  -z
control_timestep  0  0.1 1
element  1  -hex8 1 2 3 4 5 6 7 8
element  2  -hex8 2 4 6 8 9 11 13 15
element  3  -hex8 9 10 11 12 13 14 15 16
element_group  1  0
element_group  2  10
element_group  3  0
force_element_volume  0  0 5 0
force_element_volume_geometry  0  3
group_interface  10  -yes
group_interface_materi_elasti_stiffness  10  1000 1000 1000
group_interface_materi_plasti_mohr_coul_direct  10  0.785398 0 0
group_materi_density  0  1
group_materi_elasti_poisson  0  0
group_materi_elasti_young  0  1000
group_materi_memory  0  -updated_without_rotation
group_materi_memory  10  -updated_without_rotation
group_type  0  -materi
group_type  10  -materi
node  1  0 0 0
node  2  1 0 0
node  3  0 1 0
node  4  1 1 0
node  5  0 0 1
node  6  1 0 1
node  7  0 1 1
node  8  1 1 1
node  9  2 0 0
node  10  3 0 0
node  11  2 1 0
node  12  3 1 0
node  13  2 0 1
node  14  3 0 1
node  15  2 1 1
node  16  3 1 1
options_mesh   -fixed_in_space -fixed_in_space -fixed_in_space
options_processors   1
options_stabilization   -static
end_data
```

## Output
The file name is `interface_stress.<index>` or `interface_stress.<counter>` (no zero padding); `-no` writes no file. Every call is opened with append mode.

- In 2D each line of an interface element node is `<projected distance> <normal stress> <tangential stress>`.
- In 3D each line is `<centroid x> <centroid y> <centroid z> <normal stress> <tangential stress 1> <tangential stress 2>`, formatted with `%g`. The lines are filtered and sorted as described above, and at most 4096 lines are written per print.

## Notes
Record metadata is defined in `db_records.cc` `db_records_initialize()`: `control_print_interface_stress` is an `INTEGER` single value of class `CONTROL`; `control_print_interface_stress_2d_coordinates` is a `DOUBLE_PRECISION` record of four values; `control_print_interface_stress_3d_geometry` is an `INTEGER` record of two values; `control_print_interface_stress_3d_order` is an `INTEGER` single value; the three option records have class `CONTROL` and required parent `CONTROL_PRINT_INTERFACE_STRESS`.

`top.cc` calls `print_interface_stress.cc` `print_interface_stress( icontrol, ival[0] )` when the record is active at the index and its switch is not `-no`, inside the print-frequency gate. `print_interface_stress()` loops over active elements whose group has an active `GROUP_INTERFACE` record, reads `GROUP_INTERFACE_MATERI_ELASTI_STIFFNESS`, `ELEMENT_INTERFACE_FORCE_NORM`, `ELEMENT_INTERFACE_STRAIN_NORMAL`, `ELEMENT_INTERFACE_FORCE_TANG` and `ELEMENT_INTERFACE_FORCE_TANG2` at the normal version, and uses `geometry()` from `geometry.cc` for the 3D filter. The 3D lines are collected in a vector with a 4096-entry key array before sorting.

## Differences with the Professional version
None known.

## See also
[group_interface](group_interface.md), [element_interface_intpnt_stress_average](element_interface_intpnt_stress_average.md)

## History
2D printing was implemented on 2026-08-14; 3D printing, the geometry filter and the order sort were added on 2026-08-16. Since 2026-10-11 (C52) the tangential value follows the clamped tangential force record.
