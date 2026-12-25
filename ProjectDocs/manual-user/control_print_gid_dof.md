# control_print_gid_dof

`control_print_gid_dof` limits the dof fields written to the GiD results file to the listed ones.

**Status:** complete

## Description
The record names dof fields by their dof type, that is, by the initialisation name of the dof (`-materi_velocity`, `-materi_displacement`, `-materi_stress`, `-condif_temperature`, `-beam_rotation`, and so on). Only the named fields are written to `<base>.flavia.res` for the matching `control_print_gid`. Without the record every dof field is written. `-none` writes no dof field at all. A name that is not a dof type of a written field selects nothing.

The record is a variable-length list: add as many names as needed, in any order. It has no global form. The post-processed fields have their own record, [control_print_gid_dof_calcul](control_print_gid_dof_calcul.md). The `mesh deform` result is not a dof field of this list; it belongs to the "other" results and is removed only by [control_print_gid_other](control_print_gid_other.md).

## Syntax
```
control_print_gid_dof  index  name_0 name_1 ...
control_print_gid_dof  index  -none
```
`index` is the control index of a `control_print_gid` record.

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Control index of the parent `control_print_gid`. |
| `name_i` | Dof type name of a dof field. |
| `-none` | Write no dof field. It takes effect in any position of the list. |

## Example
The example writes only the `materi_displacement` and `condif_temperature` fields; look for their `Result` blocks in `example1.flavia.res`.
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
control_print_gid_dof 10 -materi_displacement -condif_temperature
end_data
```

## Output
Each selected dof field keeps its usual `Result` block in `<base>.flavia.res`. Unselected fields are absent from the file at every print.

## Notes
The record metadata is defined in `db_records.cc` `db_records_initialize()`: type `INTEGER`, variable length (`DATA_ITEM_SIZE`, not fixed), class `CONTROL`, required parent `CONTROL_PRINT_GID`. `print_gi.cc` `print_gid_options_get()` reads the list with `print_option_list()` from `miscel.cc`; the global record name passed there is unused, so there is no `print_gid_dof` record. `print_g6.cc` `print_gid_6()` asks `print_gi.cc` `print_gid_dof_selected()` for each written field, which compares the dof type of the field with the list entries. An empty list selects every field, and any `-none` entry selects none.

## Differences with the Professional version
No known differences.

## See also
[control_print_gid_dof_calcul](control_print_gid_dof_calcul.md), [control_print_gid_other](control_print_gid_other.md), [print_gid_options](../manual-developer/print_gid_options.md)
