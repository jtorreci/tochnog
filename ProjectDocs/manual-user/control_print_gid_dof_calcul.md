# control_print_gid_dof_calcul

`control_print_gid_dof_calcul` limits the `post_calcul` fields written to the GiD results file to the listed ones.

**Status:** complete

## Description
The post-processed fields come from `post_calcul`. Without this record every post field is written to `<base>.flavia.res` for the matching `control_print_gid`. With the record only the matching fields are written, and `-none` writes no post field.

A name matches a field when it is the unknown of the field (for example `-materi_stress` selects the stress fields), the operator of the field (for example `-mises`), or a part of the field label. The label comparison is a substring test on the name that `post_calcul_name()` returns, in the same way as [control_print_vtk_dof_calcul](control_print_vtk_dof_calcul.md).

## Syntax
```
control_print_gid_dof_calcul  index  name_0 name_1 ...
control_print_gid_dof_calcul  index  -none
```
`index` is the control index of a `control_print_gid` record.

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Control index of the parent `control_print_gid`. |
| `name_i` | Unknown, operator or label part of a `post_calcul` field. |
| `-none` | Write no post field. It takes effect only as the first value of the list. |

## Example
The model posts the averaged total strain and the von Mises stress; the record keeps only the stress fields.
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_strain_total
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 2 0
node 4 3 0
node 5 0 1
node 6 1 1.3
node 7 2 0.8
node 8 3 1
element 1 -quad4 1 2 5 6
element 2 -quad4 2 3 6 7
element 3 -quad4 3 4 7 8
group_type 0 -materi
group_materi_elasti_young 0 1.e3
group_materi_elasti_poisson 0 0.2
group_materi_memory 0 -total_linear
bounda_dof 0 1 -velx -vely
bounda_dof 2 5 -velx -vely
bounda_time 2 0.
bounda_time 0 0.
bounda_force 1 8 -vely
bounda_time 1 1.
control_timestep 10 1. 1.
control_print_gid 10 -yes
post_calcul -materi_strain_total -average -materi_stress -mises
control_print_gid_dof_calcul 10 -materi_stress
end_data
```

## Output
Only the matching `post_calcul` blocks appear in `<base>.flavia.res`. The other post fields are absent at every print, while the dof fields and the other results are unchanged.

## Notes
The record metadata is defined in `db_records.cc` `db_records_initialize()`: type `INTEGER`, variable length (`DATA_ITEM_SIZE`, not fixed), class `CONTROL`, required parent `CONTROL_PRINT_GID`. `print_gi.cc` `print_gid_options_get()` reads the names with `print_option_list()` from `miscel.cc`; the global record name is unused, so there is no global form. `print_g6.cc` `print_gid_6()` asks `print_gi.cc` `print_gid_post_selected()` for each post field, which compares the name with the unknown and operator pair of the field and with its label.

The `-none` test looks at the first list entry only. An empty list selects every post field. Names that match no field select nothing.

## Differences with the Professional version
The Professional program suppresses the post fields named in the record, as if `-none` were given. This program writes only the named fields, like `control_print_gid_dof`; see [GID-DOFCALCUL-NAMED](../DIVERGENCES-PROFESSIONAL.md). `-none` behaves the same in both programs.

## See also
[control_print_gid_dof](control_print_gid_dof.md), [control_print_vtk_dof_calcul](control_print_vtk_dof_calcul.md), [print_gid_options](../manual-developer/print_gid_options.md)
