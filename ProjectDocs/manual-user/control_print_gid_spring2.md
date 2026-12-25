# control_print_gid_spring2

`control_print_gid_spring2` chooses whether `-spring2` elements are written to the GiD mesh as a point or as a two-node line.

**Status:** complete

## Description
The record sets the mesh shape of `-spring2` elements in the GiD files of `control_print_gid`. With `1` (the default) each spring is a Point element on its first node. With `2` each spring is a Linear line element with both nodes.

With `2` the springs also receive the `element_group` GiD result (when [control_print_gid_group](control_print_gid_group.md) is `-yes`, which is its default); with `1` the spring has no Gauss points and no element result. The mesh is written once, at the first GiD print; the results are written at every print.

## Syntax
```
control_print_gid_spring2  <index>  <number_of_nodes>
print_gid_spring2  <number_of_nodes>
```
`<index>` is the control index of a `control_print_gid` record. `print_gid_spring2` is the global default without index; a `control_print_gid_spring2` record overrules it for its own index.

## Parameters
| Parameter | Meaning |
| --- | --- |
| `index` | Integer control index of the parent `control_print_gid` record. |
| `number_of_nodes` | Integer `1` (Point, default) or `2` (Linear line with two nodes). Any other value is an error at print time. |

## Example
The model has a `-quad4` element, a `-truss_beam` and a `-spring2`. With value `2` the spring (element 3, nodes 5 and 6, group 2) is written in `example1.flavia.msh` as a `Linear` mesh with `Nnode 2` and the element line `3 5 6 2`.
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
control_print_gid_spring2 10 2
end_data
```

## Output
In `<base>.flavia.msh`:

- With `1`: `MESH Spring2Gr<group> ... ElemType Point Nnode 1` and one element line `<element> <node_1> <group>`.
- With `2`: `MESH Spring2Gr<group> ... ElemType Linear Nnode 2` and one element line `<element> <node_1> <node_2> <group>`; the spring also has Gauss points and an `element_group` result in `<base>.flavia.res`.

## Notes
Record metadata is defined in `db_records.cc` `db_records_initialize()`: `control_print_gid_spring2` and the global `print_gid_spring2` are `INTEGER` single values (class `CONTROL`, required parent `CONTROL_PRINT_GID` for the control record; no index for the global). `print_gi.cc` `print_gid_options_get()` reads them with `print_option()` from `miscel.cc` with default `1`, and rejects values other than `1` and `2` with `print_gid_option_error()`. `print_gi.cc` `print_gid_spring2_nodes()` returns the selected value; `print_g6.cc` `print_gid_6()` writes the mesh header and element line, and `print_gi.cc` `print_gid_types_present()` enables the spring2 Gauss point set and element result only for `2`.

## Differences with the Professional version
None known.

## See also
[control_print_gid_group](control_print_gid_group.md), [print_gid_options](../manual-developer/print_gid_options.md)

## History
Implemented 2026-11-24 with the GiD option family.
