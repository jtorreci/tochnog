# control_mesh_delete_geometry_stop

Stops gradual geometry deletion and reactivates elements that have not been completely deleted.

**Status:** complete

## Description

Gradual deletion with `control_mesh_delete_geometry_factor` reduces an element's activity during a time interval. This record removes the remaining deletion-factor and frozen-load data, allowing partially deleted elements to participate normally again. Elements whose deletion has already completed cannot be restored.

## Syntax

```
control_mesh_delete_geometry_stop index switch
control_mesh_delete_geometry_stop_geometry index geometry_entity geometry_index
```

The second record is optional.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer control index at which the stop is applied. It need not match the index that started deletion. |
| `switch` | `-yes` stops deletion and reactivates eligible elements; `-no` does nothing. |
| `geometry_entity` | Optional geometry record name, written with a leading hyphen. |
| `geometry_index` | Integer index of the geometry restricting the stop. |

Without `control_mesh_delete_geometry_stop_geometry`, all partially deleted elements are considered. With it, only elements whose nodes all lie inside the geometry are reactivated.

## Example

Partially delete a bar during control index 10 and restore its remaining activity at index 20.

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0.
node 2 1.
element 1 -bar2 1 2
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1.
geometry_line 1 0. 1. 1.e-6
bounda_dof 0 1 -velx
bounda_time 0 0.
control_mesh_delete_geometry 10 -geometry_line 1
control_mesh_delete_geometry_factor 10 0. 0.4
control_timestep 10 0.1 0.1
control_mesh_delete_geometry_stop 20 -yes
control_timestep 20 0.1 0.1
end_data
```

The element is active again after control index 20 because its deletion factor did not reach the complete-deletion threshold.

## Notes

A deletion factor of `1.e-6` or less, the constant `EPS_ELEMENT_DELETE_FACTOR` in `delete.cc`, removes the element from the mesh. Above that value the factor is stored in the record `element_delete_factor` and the element is deleted gradually, with its stiffness scaled by the factor. The records are defined in `db_records.cc`; `delete_geom()` in `delete.cc` handles both gradual deletion and the stop operation.

## Differences with the Professional version

None known.
