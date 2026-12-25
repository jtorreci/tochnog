# control_mesh_cut_geometry

Deletes elements inside a geometry and replaces their action on the remaining mesh by equivalent nodal forces.

**Status:** complete

## Description

This record is intended for excavation and similar operations after a stress state has been calculated. An element is cut only when all its nodes lie inside the selected geometry. Unused nodes are removed. The forces transferred to the remaining boundary are stored in `node_force`, so no separate load record is required.

## Syntax

```
control_mesh_cut_geometry index geometry_entity geometry_index
control_mesh_cut_node_force index switch_0 [switch_1 [switch_2]]
```

The second record is optional. It has one switch per space dimension.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer control index at which the cut is performed. |
| `geometry_entity` | Geometry record name, written with a leading hyphen, such as `-geometry_line` or `-geometry_quadrilateral`. |
| `geometry_index` | Integer index of the geometry that encloses the removed material. |
| `switch_n` | `-yes` applies the calculated force component in that direction; `-no` suppresses it. |

If `control_mesh_cut_node_force` is absent, every direction defaults to `-yes`.

## Example

Stretch a two-element bar and then cut away its right half.

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_stress
end_initia
geometry_point 1 0. 1.e-6
geometry_point 2 1. 1.e-6
geometry_line 3 0.5 1. 1.e-4
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1.
bounda_dof 10 -geometry_point 1 -disx
bounda_time 10 0.
bounda_dof 20 -geometry_point 2 -disx
bounda_time 20 0. 0. 1. 1. 1.e8 1.
control_mesh_macro 10 -bar 0 2
control_mesh_macro_parameters 10 0. 1.
control_timestep 20 0.1 0.2
control_mesh_cut_geometry 30 -geometry_line 3
control_mesh_cut_node_force 30 -yes
control_timestep 40 0.1 0.1
end_data
```

The right element is removed. Its former action on the surviving element is represented by `node_force` at the cut boundary.

## Notes

The force calculation requires `materi_stress` and integration-point stresses. The supported elements are the tensor-product families used by `mesh_cut()`; unsupported element types, axisymmetric groups and `-quad6` interface elements are rejected. An interface element of another type, such as the `-quad4` of a converted `-bar2`, is cut as a continuum element. The records are defined in `db_records.cc`; `mesh_cut()` in `delete.cc` performs the operation.

## Differences with the Professional version

None known.
