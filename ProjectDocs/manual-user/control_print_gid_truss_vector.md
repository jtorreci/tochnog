# control_print_gid_truss_vector

`control_print_gid_truss_vector` writes the axial force of `-truss` and `-truss_beam` elements as a GiD element vector result.

**Status:** complete

## Description
With `-yes` the writer adds the vector result `truss_vector` to the GiD results of the control index. Each truss or truss-beam element writes the axial force `N` multiplied by the cross product `t x n` of the unit element axis `t` (from the first to the second node) and the unit plotting-plane normal `n` of `control_print_gid_truss_vector_normal` (default `0 0 1`). The value is written at the two Gauss points of the element and is the same at both.

A plotting normal parallel to the element axis gives zero vectors. The default is `-no`. The scalar truss force is not written by the GiD writer.

## Syntax
```
control_print_gid_truss_vector         <index>  <-yes|-no>
control_print_gid_truss_vector_normal  <index>  <normal_x> <normal_y> <normal_z>
```
`<index>` is the control index of a `control_print_gid` record.

## Parameters
| Parameter | Meaning |
| --- | --- |
| `index` | Integer control index of the parent `control_print_gid` record. |
| `-yes` / `-no` | Write or omit the `truss_vector` result. The default is `-no`; any other switch value is an error at print time. |
| `normal_x normal_y normal_z` | Real plotting-plane normal, default `0 0 1`. The normal is normalized before the cross product. |

## Example
The model has two `-truss_beam` elements, element 2 at 45 degrees. In `example1.flavia.res` element 2 writes `truss_vector` with components `(1, -1)` at both Gauss points.
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
beam_rotation
end_initia
node 1 0 0
node 2 1 0
node 3 2 1
element 1 -truss_beam 1 2
element 2 -truss_beam 2 3
group_type 0 -truss_beam
group_beam_young 0 1.0e3
group_beam_shear 0 1.0e3
group_beam_inertia 0 1. 1. 1.
group_beam_memory 0 -total_linear
group_truss_area 0 1.
group_truss_elasti_young 0 1.e3
group_truss_memory 0 -total_linear
bounda_dof 0 1 -velx -vely -rotz
bounda_time 0 0.
bounda_force 1 3 -vely
bounda_time 1 0. 0. 1. 2.
control_timestep 10 1. 1.
control_print_gid 10 -yes
control_print_gid_truss_vector 10 -yes
end_data
```

## Output
`<base>.flavia.res` receives one `truss_vector` vector result block per truss element type present (`element_truss`, `element_truss_beam`) on its two Gauss points, with 2 components in 2D and 3 components in 3D. The mesh in `<base>.flavia.msh` is written once, at the first GiD print.

## Notes
Record metadata is defined in `db_records.cc` `db_records_initialize()`: `control_print_gid_truss_vector` is an `INTEGER` single value and `control_print_gid_truss_vector_normal` is a `DOUBLE_PRECISION` record of three values; both have class `CONTROL` and required parent `CONTROL_PRINT_GID`. These records have no global `print_gid_*` form.

`print_gi.cc` `print_gid_options_get()` reads the switch with `print_gid_control_value()` and checks it with `print_gid_switch_check()`, and reads the normal with `print_gid_normal_get()` (default `0 0 1`). `print_gi.cc` `print_gid_element_result()` sees the two Gauss points per linear element, reads `element_truss_force` at the print version, and calls `print_gid_axis_cross_normal()`; `print_gid_element_results()` invokes it for `-truss` and `-truss_beam` elements.

## Differences with the Professional version
None known.

## See also
[control_print_gid_beam_vectors](control_print_gid_beam_vectors.md), [print_gid_options](../manual-developer/print_gid_options.md)
