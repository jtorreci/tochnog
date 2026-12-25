# bounda_geometry_method

Selects which node coordinates decide whether a node lies on a geometry, when a boundary record is applied through that geometry.

**Status:** complete

## Description

A `bounda_dof` or `bounda_unknown` record can select its nodes with a geometry entity (see [geometry_list](geometry_list.md)). The test whether a node lies on the entity is made with a set of node coordinates, and this program keeps more than one: the coordinates of the current mesh (`node`) and the start coordinates (`node_start_refined`, the mesh at the start of the calculation).

`bounda_geometry_method` chooses which of them is used for the boundary record of the same index. It is read for boundary indices whose record selects its nodes through a geometry; for a record that selects its nodes with a node list or a range the choice has no effect.

## Syntax

```
bounda_geometry_method <index> -node_start_refined
bounda_geometry_method <index> -node
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Boundary index of the record applied through a geometry. |
| method | `-node_start_refined` uses the `node_start_refined` coordinates (the default when the record is absent); `-node` uses the `node` coordinates of the current mesh. |

## Example

Two `-quad4` elements in a row with the bottom edge held, and the top edge selected through a straight `geometry_line` at y = 1. Boundary 1 prescribes `-vely` = 1 on that line, boundary 2 holds `-velx` there, and `bounda_geometry_method 1 -node` makes boundary 1 test its nodes at the current mesh coordinates. The mesh is not moved here, so both coordinate sets agree and the choice does not change the result.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 2 0
node 4 0 1
node 5 1 1
node 6 2 1
element 1 -quad4 1 2 4 5
element 2 -quad4 2 3 5 6
group_type 0 -materi
group_materi_elasti_young 0 100.
group_materi_elasti_poisson 0 0.
group_materi_memory 0 -total_linear
geometry_line 1 0. 1. 2. 1. 1.e-6
bounda_dof 0 -ra -from 1 -to 3 -ra -velx -vely
bounda_time 0 0. 0. 10. 0.
bounda_dof 1 -geometry_line 1 -vely
bounda_time 1 0. 1. 10. 1.
bounda_dof 2 -geometry_line 1 -velx
bounda_time 2 0. 0. 10. 0.
bounda_geometry_method 1 -node
control_timestep 0 1. 1.
target_item 0 -node_dof 5 -vely
target_value 0 1. 1.e-8
target_item 1 -node_dof 5 -velx
target_value 1 0. 1.e-8
end_data
```

Look at `node_dof  5  0 1 0 1 ...`: node 5, at `(1, 1)`, lies on the line, so it gets `-vely` = 1 and `-velx` = 0 from the two records of the line.

## Notes

- `BOUNDA_GEOMETRY_METHOD` is defined as a one-value integer record in `db_records.cc`. `bounda()` and `bounda_veln_mpc()` in `bounda.cc` read it and pass the selected coordinate type to `geometry()` in `geometry.cc`.
- Without the record, or with a value of zero, the `node_start_refined` coordinates are used.
- A `geometry_node_type` record of the geometry entity takes precedence: `geometry()` in `geometry.cc` overrides the method of the boundary record with the node type of the geometry itself when that record exists (see [geometry_node_type](geometry_node_type.md)). The choice therefore only matters for geometries that have no `geometry_node_type` record.
- On a mesh that has not been changed since the input, `node` and `node_start_refined` hold the same coordinates and the value of the record makes no difference. They can differ after a mesh change that moves or adds nodes.

## Differences with the Professional version

- Selector `-plus_displacement`: the Professional manual also allows `-plus_displacement` here, which tests the nodes at the current coordinates plus their displacements. This program refuses it and stops with `Error detected for data item : plus_displacement`. No row in the divergence table.

## See also

- [bounda_dof](bounda_dof.md)
- [geometry_node_type](geometry_node_type.md)
- [geometry_list](geometry_list.md)
