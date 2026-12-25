# control_print_vtk_dof

`control_print_vtk_dof` limits the primary solution fields written to the `.vtk` files of `control_print_vtk` at the same control index to the listed dof types.

**Status:** complete

## Description
Without the record every primary solution field is written. With it, only the primary unknowns whose dof type matches one of the listed names are written, which keeps the VTK file smaller for large models. The derived stress magnitudes are written when the list is absent or when it contains `-materi_stress`; post-calculated fields are not affected by this record.

The test uses the first list value only for `-none`. With that first value no primary field is written. Otherwise a listed name that matches no declared dof type selects nothing and causes no error.

## Syntax
```
control_print_vtk_dof  index  name_0 name_1 ...
control_print_vtk_dof  index  -none
```
`index` is the control index of a [control_print_vtk](control_print_vtk.md) record, which is a required parent record. The list is variable-length (capacity `DATA_ITEM_SIZE`, 190 values). Each `name_i` is a dof type name as used in the initialization part, for example `-materi_stress`, `-materi_velocity`, `-materi_strain_total`, `-condif_temperature` or `-groundflow_pressure`.

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Control index of the parent `control_print_vtk` record. |
| `name_i` | Dof type to write. A primary unknown is written when its dof type equals one of the listed names. |
| `-none` | Write no primary field. Only the first list entry is tested; a later `-none` has no special effect. |
| absent record | Write all primary fields (default). |

## Example
A model with velocity and stress writes only the stress tensor, its component scalars and the derived stress magnitudes; the velocity field is omitted:
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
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
control_timestep 20 0.1 0.2
control_print_vtk 20 -separate_index
control_print_vtk_dof 20 -materi_stress
end_data
```
`<base>_020.vtk` contains the stress tensor, its component scalars and `vmises`, `tresca`, `sig1`, `sig2`, `sig3`, and no velocity output.

## Output
The filter applies to the primary-unknown blocks of `POINT_DATA`: the `SCALARS`, `VECTORS` and `TENSORS` fields, the component scalars of vector and tensor dofs, and the derived stress magnitudes. Fields that do not match are not written at all. The coordinate vector, the `other` fields and the `post_calcul` fields are controlled by their own records. When the list matches no field, no primary field is written, but the file still has the mesh and any other enabled data.

## Notes
The record metadata is defined in `db_records.cc` `db_records_initialize()`: type `INTEGER`, data length `DATA_ITEM_SIZE`, fixed-length flag off, class `CONTROL`, required parent `CONTROL_PRINT_VTK`. The reader is `print_vt.cc` `print_vtk()`, which gets the list with `db_get_vec_if_exists()` and compares each entry with the `dof_type` array from `DOF_TYPE`. That array is filled in `input.cc` from the initialization names, so the listed tokens are compared as dof types, not as component labels.

The `-none` test inspects `vtk_dof[0]` only. The derived-magnitude block checks for `-materi_stress` explicitly; without a list it always writes the derived values when a matrix dof exists. A list entry that matches no dof type is accepted and simply selects no field.

## Differences with the Professional version
None known.

## See also
[control_print_vtk](control_print_vtk.md), [control_print_vtk_dof_calcul](control_print_vtk_dof_calcul.md), [control_print_vtk_coord](control_print_vtk_coord.md)
