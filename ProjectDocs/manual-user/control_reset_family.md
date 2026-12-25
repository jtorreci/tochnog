# control_reset_family

The records that limit a `control_reset_dof` reset to part of the mesh, and the records that reset interface history.

**Status:** partial: `control_reset_element_dof -yes` is accepted in the input but has no effect.

## Description

Three filter records restrict a reset of [control_reset_dof](control_reset_dof.md) to selected nodes. They are applied when at least one of them is present at the index of the reset; without them every node is reset.

- `control_reset_geometry` resets only the nodes of elements that lie completely inside a geometry.
- `control_reset_node` resets only the nodes of elements whose nodes are all in the given list.
- `control_reset_element_group` restricts the elements considered to those of the listed element groups.

An element is selected when it passes every filter that is present at the index; all nodes of a selected element are reset. The geometry test uses the reference node coordinates `node_start_refined`, which is the mesh before any deformation. The filters are evaluated in `data()` in `data.cc`.

Two further records reset the accumulated history of interface elements, independently of `control_reset_dof`:

- `control_reset_interface` resets the whole interface history: the normal strain, the normal stress, and the tangential force histories, plus the accumulated strain output records `element_interface_intpnt_strain` and `element_interface_strain_average`.
- `control_reset_interface_strain` resets the accumulated strains to zero and keeps the stresses: the normal stress history and the tangential force history are kept, so the interface continues from the stress it had at the reset.

Both interface resets act on the interface elements whose nodes all lie inside the geometry. They run once, in `control_reset_interface()` in `data.cc`, which `step_start()` calls before the first step of the control index; a further step of the same index does not reset again. The accumulated strain records therefore hold the increment of the reset step.

Typical uses are zero displacements or strains after a gravity phase, a geostatic start stress in part of a model, and a restart of interface memory after an excavation.

## Syntax

```
control_reset_dof index dof_0 [dof_1 ...]
control_reset_geometry index -geometry_name geometry_index
control_reset_node index node_0 [node_1 ...]
control_reset_element_group index group_0 [group_1 ...]
control_reset_interface index -geometry_name geometry_index
control_reset_interface_strain index -geometry_name geometry_index
control_reset_element_dof index -yes
```

`control_reset_geometry` and the two interface records take the name of a geometry record and its index. The filter records take the index of the `control_reset_dof` record.

`control_reset_geometry`, `control_reset_interface` and `control_reset_interface_strain` are INTEGER records of two values; `control_reset_node` and `control_reset_element_group` are INTEGER records of variable length; `control_reset_element_dof` is an INTEGER record of one value. See `db_records_initialize()` in `db_records.cc`.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Control index of the reset or of the interface reset. |
| `-geometry_name geometry_index` | A geometry record and its index, for example `-geometry_brick 1`. An element is inside when all its nodes lie inside this geometry. |
| `node_0 ...` | Node numbers. An element is selected when all its nodes are listed. |
| `group_0 ...` | Element group numbers. Only elements of these groups are considered. |
| `-yes` | Switch of `control_reset_element_dof`. It is accepted and ignored; the record has no effect. |

## Example

```tochnog
(
Reset the stress only on the nodes of the elements that lie inside a
geometry.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_elasti
end_initia
node 1 0 0
node 2 1 0
node 3 2 0
node 4 0 1
node 5 1 1
node 6 2 1
element 1 -quad4 1 2 5 4
element 2 -quad4 2 3 6 5
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
bounda_dof 0 1 -velx -vely
bounda_dof 1 4 -velx -vely
bounda_dof 2 2 -vely
bounda_dof 3 5 -vely
geometry_quadrilateral 0 -0.5 -0.5 1.2 -0.5 -0.5 1.2 1.2 1.2 0.01
control_timestep 10 0.05 0.05
control_reset_dof 20 -sigyy
control_reset_value_constant 20 -100.
control_reset_geometry 20 -geometry_quadrilateral 0
target_item 1 -node_dof 1 -sigyy
target_value 1 -100. 1.e-6
target_item 2 -node_dof 6 -sigyy
target_value 2 0. 1.e-6
check_combination -no
end_data
```

The left element 1 lies inside the geometry, the right element 2 does not; node 1 is reset to -100 and node 6, which belongs to element 2 only, keeps its value 0.

## Notes

- When several filter records share the index, an element must pass all of them.
- The interface resets need no `control_reset_dof` record at the index.
- A `control_reset_geometry` record requires a `control_reset_dof` record at the same index.

## Differences with the Professional version

No known differences.

## See also

- [control_reset_dof](control_reset_dof.md)
- [control_reset_dof_scoping](control_reset_dof_scoping.md)
