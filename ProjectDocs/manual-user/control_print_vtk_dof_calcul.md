# control_print_vtk_dof_calcul

`control_print_vtk_dof_calcul` limits the post-calculated fields written to the `.vtk` files of `control_print_vtk` at the same control index to the listed names.

**Status:** complete

## Description
The post-calculated fields come from `post_calcul`. Without this record every post field is written. With it, a field is written when a listed name matches its underlying unknown exactly or is a substring of its label. The first value `-none` suppresses all post fields. Primary solution fields are not affected by this record.

## Syntax
```
control_print_vtk_dof_calcul  index  name_0 name_1 ...
control_print_vtk_dof_calcul  index  -none
```
`index` is the control index of a [control_print_vtk](control_print_vtk.md) record, which is a required parent record. The list is variable-length (capacity `DATA_ITEM_SIZE`, 190 values). A listed name matches a post field when:

- it equals the underlying unknown of the field, so `-materi_strain_total` selects every operator computed on the total strain and `-materi_stress` selects every stress operator; or
- its text occurs as a substring of the field label returned by `post_calcul_name()`, not of the scalar or vector output header.

For example, `post_calcul -materi_strain_total -average` has the label `a_ept` and the output header `materi_strain_total_average`; the name `-materi_strain_total` matches through the underlying unknown, and the label is `a_ept`. The field `-materi_stress -mises` has the label `mises-sig` and the output header `materi_stress_mises`. A listed name that matches no field selects nothing and produces no error.

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Control index of the parent `control_print_vtk` record. |
| `name_i` | Underlying unknown of a post field or a text that occurs in its label. |
| `-none` | Write no post field. Only the first list entry is tested. |
| absent record | Write all post fields (default). |

## Example
The model posts the averaged total strain and the von Mises stress on three indices: index 32 writes both post fields, index 33 writes none, index 34 writes only the averaged total strain:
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
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
geometry_line 1 0 0 1 0 0.01
geometry_line 2 0 0 0 1 0.01
geometry_line 3 0 1 1 1 0.01
bounda_dof 0 -geometry_line 1 -vely
bounda_dof 1 -geometry_line 2 -velx
bounda_dof 2 -geometry_line 3 -vely
bounda_time 2 0 0 1 0.02
post_calcul -materi_strain_total -average -materi_stress -mises
control_timestep 32 0.1 0.2
control_timestep 33 0.1 0.2
control_timestep 34 0.1 0.2
control_print_vtk 32 -separate_index
control_print_vtk 33 -separate_index
control_print_vtk 34 -separate_index
control_print_vtk_dof_calcul 33 -none
control_print_vtk_dof_calcul 34 -materi_strain_total
end_data
```
`<base>_032.vtk` holds both `materi_strain_total_average` and `materi_stress_mises`; `<base>_033.vtk` has no post field; `<base>_034.vtk` holds only the averaged total strain field.

## Output
Matching post fields are written in `POINT_DATA` in the same form as without the record. Fields whose flag is false are skipped in both the aggregated block and the vector-component block; the counters that form the `_0`, `_1`, `_2` component suffixes still advance, so the suffixes of the written vector fields do not change. The primary solution fields, the coordinate vector and the `other` fields are controlled by their own records.

## Notes
The record metadata is defined in `db_records.cc` `db_records_initialize()`: type `INTEGER`, data length `DATA_ITEM_SIZE`, fixed-length flag off, class `CONTROL`, required parent `CONTROL_PRINT_VTK`. The reader is `print_vt.cc` `print_vtk()`, which builds a per-field flag from the list, `POST_CALCUL_UNKNOWN_OPERAT` and `POST_CALCUL_SCAL_VEC_MAT`. The labels are built in `calcul.cc` `calculate()` and returned by `post_calcul_name()` in `initia.cc`.

`post_calcul_label` is registered in `db_records.cc` `db_records_initialize()` as a `POST` record of variable length with no index. It is an output record: `print_db.cc` writes the post item names into it, and `input.cc` reads and discards its values so that a database file can be read back. It is not a whitelist for this record; the filter resolves the input names itself.

## Differences with the Professional version
None known.

## See also
[control_print_vtk](control_print_vtk.md), [control_print_vtk_dof](control_print_vtk_dof.md), [post_calcul_label](post_calcul_label.md)
