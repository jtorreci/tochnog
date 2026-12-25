# control_print_gid_group

`control_print_gid_group` switches the element result `element_group` in the GiD results file.

**Status:** complete

## Description
With `-yes`, the default, every written element gets the scalar element result `element_group` in `<base>.flavia.res`, holding the value of its `element_group` record, or `0` when the element has none. The values sit on Gauss points of the element type, in the point set `element_<type>`: one internal point for the isoparametric element types, and two points with the nodes included for the linear types `truss`, `beam`, `truss_beam` and `spring2`.

With `-no` the result is not written. [control_print_gid_other](control_print_gid_other.md) `-no` removes the result as well, also when this record is `-yes`. The global `print_gid_group` sets the same switch for all control indexes; a `control_print_gid_group` record overrules it for its own index.

## Syntax
```
control_print_gid_group  index  switch
print_gid_group  switch
```
`index` is the control index of a `control_print_gid` record. `print_gid_group` has no index.

## Parameters
| Parameter | Meaning |
| --- | --- |
| `index` | Control index of the parent `control_print_gid`. |
| `switch` | `-yes` (default): write `element_group`. `-no`: do not write it. |

## Example
The mixed model has three elements in groups 0, 1 and 2; the result gives their group numbers on the Gauss points.
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
beam_rotation
condif_temperature
end_initia
node 1  0 0
node 2  1 0
node 3  1 1
node 4  0 1
node 5  2 0
node 6  3 0
element 1  -quad4 1 2 4 3
element 2  -truss_beam 2 5
element 3  -spring2 5 6
element_group 1 0
element_group 2 1
element_group 3 2
group_type 0  -materi -condif
group_materi_elasti_young 0 1.e3
group_materi_elasti_poisson 0 0.2
group_materi_memory 0 -total_linear
group_condif_conductivity 0 1.
group_type 1  -truss_beam
group_beam_young 1  1.0e3
group_beam_shear 1  1.0e3
group_beam_inertia 1  1. 1. 1.
group_beam_memory 1  -total_linear
group_truss_area 1  1.0
group_truss_elasti_young 1  1.0e3
group_truss_memory 1  -total_linear
group_type 2  -spring
group_spring_memory 2  -total_linear
group_spring_stiffness 2 100.
bounda_dof 0  1 -velx -vely
bounda_time 0 0.
bounda_dof 1  4 -velx
bounda_time 1 0.
bounda_dof 2  6 -velx -vely -rotz
bounda_time 2 0.
bounda_dof 4  1 -temp
bounda_time 4 1.
bounda_dof 5  6 -temp
bounda_time 5 0.
bounda_force 3  3 -vely
bounda_time 3  0. 1. 1. 1.
control_timestep 10  0.5 1.
control_print_gid 10 -yes
control_print_gid_group 10 -yes
end_data
```

## Output
In `<base>.flavia.res`, the block `Result "element_group" "Load Analysis" <time> Scalar OnGaussPoints "element_<type>"` for each element type in the mesh, and one `GaussPoints` declaration per written element type in the first print.

## Notes
The record metadata is defined in `db_records.cc` `db_records_initialize()`: type `INTEGER`, one value, class `CONTROL`, required parent `CONTROL_PRINT_GID`; `print_gid_group` is the same record without index. `print_gi.cc` `print_gid_options_get()` reads both with `print_option()` from `miscel.cc`; `print_g6.cc` `print_gid_6()` calls `print_gi.cc` `print_gid_gauss_points()` once at the first print and `print_gi.cc` `print_gid_element_results()` at every print, which writes the result through `print_gid_element_result()`. A value other than `-yes` or `-no` stops the run with an input error at print time; the value `0` passes the check and writes no result.

`-spring2` elements are written as one-node points by default and then have no Gauss points. They get the result only when [control_print_gid_spring2](control_print_gid_spring2.md) or `print_gid_spring2` is `2`.

## Differences with the Professional version
No known differences.

## See also
[control_print_gid_other](control_print_gid_other.md), [control_print_gid_element_group](control_print_gid_element_group.md), [control_print_gid_spring2](control_print_gid_spring2.md), [print_gid_options](../manual-developer/print_gid_options.md)
