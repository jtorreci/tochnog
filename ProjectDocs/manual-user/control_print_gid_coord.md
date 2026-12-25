# control_print_gid_coord

`control_print_gid_coord` selects whether the node coordinates are written to the GiD results file as the nodal result `coord`.

**Status:** complete

## Description
With `-yes`, the default, every GiD print adds the nodal vector result `coord` to `<base>.flavia.res`, with the stored coordinates of each node in the mesh. With `-no` the result is left out. The global `print_gid_coord` sets the same switch for all control indexes; a `control_print_gid_coord` record overrules it for its own index.

## Syntax
```
control_print_gid_coord  index  switch
print_gid_coord  switch
```
`index` is the control index of a `control_print_gid` record. `print_gid_coord` has no index.

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Control index of the parent `control_print_gid`. |
| `switch` | `-yes` (default): write the `coord` result. `-no`: do not write it. |

## Example
Two time steps on a mixed model. Look for the nodal result `coord` at both print times in `example1.flavia.res`.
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
control_print_gid_coord 10 -yes
end_data
```

## Output
At every GiD print, a block `Result "coord" "Load Analysis" <time> Vector OnNodes` in `<base>.flavia.res` with one line per node of the mesh and its stored coordinates.

## Notes
The record metadata is defined in `db_records.cc` `db_records_initialize()`: type `INTEGER`, one value, class `CONTROL`, required parent `CONTROL_PRINT_GID`; `print_gid_coord` is the same record without index. `print_gi.cc` `print_gid_options_get()` reads both with `print_option()` from `miscel.cc`, and `print_g6.cc` `print_gid_6()` calls `print_gi.cc` `print_gid_coord_result()` to write the block. A value other than `-yes` or `-no` stops the run with an input error at print time; the value `0` passes the check and writes no result.

The result holds the stored `node` coordinates, so [control_print_gid_node_type](control_print_gid_node_type.md) and [control_print_gid_smooth_dof](control_print_gid_smooth_dof.md) do not change it. Every node of the mesh is written, also when element selection removes elements.

## Differences with the Professional version
No known differences.

## See also
[control_print_gid_node_type](control_print_gid_node_type.md), [control_print_gid_group](control_print_gid_group.md), [print_gid_options](../manual-developer/print_gid_options.md)
