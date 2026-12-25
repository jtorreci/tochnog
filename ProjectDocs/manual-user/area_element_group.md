# area_element_group

Assigns elements to an element group when they lie in a geometry or contain selected nodes.

**Status:** complete

## Description

`area_element_group` writes a new `element_group` value to every element that
matches a selection. The selection is a geometry entity: each node of the
element is tested with that geometry (`geometry()` in `geometry.cc`), on the
initial coordinates `node_start_refined`. The companion records at the same
index decide how many nodes must be inside, restrict the element type, replace
the geometry by a node list, include interface elements, and whether the record
is evaluated at every time step.

The routine `area_element_group()` in `group.cc` runs at three moments: when
the mesh changes (`mesh_has_changed()` in `mesh.cc`), at the start of a control
index whose [control_element_group](control_element_group.md) is `-yes`, and at
every time step when `area_element_group_time` is `-yes` (`step_start()` in
`top.cc`). A control index without `control_timestep` does not perform that
per-time-step evaluation. Typical use is a model whose element groups follow
geometric zones, or a staged analysis in which zones change group while the
calculation runs.

## Syntax

```
area_element_group <index> <geometry_item> <geometry_index> <element_group>
```

The record has three `INTEGER` values (`db_records.cc`, data class `AREA`); the
record index `<index>` selects the companion records.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Index of the record; the companions below use the same index. |
| `geometry_item` | Geometry entity, for example `-geometry_brick` or `-geometry_line`. Ignored when `area_element_group_node` is present at the index. |
| `geometry_index` | Index of that geometry record. Ignored when `area_element_group_node` is present. |
| `element_group` | Element group number written to every selected element. |

Companion records, all with the same index:

| Record | Values and default |
|---|---|
| `area_element_group_method` | One `INTEGER`: `-all` (default) requires all element nodes inside, `-any` at least one node, `-any_but_not_all` at least one but not all, and a non-negative integer N at least N nodes inside (0 matches every element). Any other value matches no element. |
| `area_element_group_element` | One element name token, for example `-quad4`. Only elements of that type are regrouped. Default `-ALL`: all element types. |
| `area_element_group_node` | A variable-length list of global node numbers. A node counts as inside when it appears in the list, and the geometry values of the master record are not used. Default: the geometry is used. |
| `area_element_group_interface` | One `INTEGER`. Default `-no`: an element whose current group has `group_interface` is skipped. Only the exact value `-yes` regroups interface elements as well. |
| `area_element_group_time` | One `INTEGER`. `-yes` evaluates the records again at every step; otherwise only when the mesh changes or at `control_element_group -yes`. |

## Example

Two separate `-quad4` blocks in group 0 (Young's modulus 1000): the brick
covers only the first block, which is moved to group 1 (Young's modulus 2000).
The method `-all` requires all nodes of an element inside the geometry. The top
nodes move down with velocity -0.01 for 0.15 s:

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
node 3 1 1
node 4 0 1
node 5 25 0
node 6 26 0
node 7 26 1
node 8 25 1
element 1 -quad4 1 2 3 4
element 2 -quad4 5 6 7 8
element_group 1 0
element_group 2 0
geometry_brick 1 0.5 0.5 0. 1. 1. 1. 0.01
area_element_group 0 -geometry_brick 1 1
area_element_group_method 0 -all
area_element_group_time 0 -yes
group_type 0 -materi
group_type 1 -materi
group_materi_memory 0 -total_linear
group_materi_memory 1 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_young 1 2000.
group_materi_elasti_poisson 0 0.
group_materi_elasti_poisson 1 0.
bounda_dof 0 1 2 5 6 -vely
bounda_dof 1 1 5 -velx
bounda_dof 2 3 4 7 8 -vely
bounda_time 0 0. 0. 100. 0.
bounda_time 1 0. 0. 100. 0.
bounda_time 2 0. -0.01 100. -0.01
post_point 1 0.5 0.5
post_point 2 25.5 0.5
control_timestep 0 0.05 0.15
target_item 1 -post_point_dof 1 -sigyy
target_item 2 -post_point_dof 2 -sigyy
target_value 1 -3.0 1.e-6
target_value 2 -1.5 1.e-6
end_data
```

The two targets report `sigyy` -3.0 in the block inside the brick (group 1,
modulus 2000) and -1.5 in the block outside it (group 0, modulus 1000).

## Output

The routine stores the index of the record that set each element's
group in the internal record `element_group_area_element_group`, which appears
in the database print of `.dbs`.

## Notes

- The records are applied in ascending index order, so for an element that
  matches several records the highest index wins.
- Node coordinates are taken from `node_start_refined`, the initial mesh.
- With `area_element_group_node` the master record still needs its three
  values: the element group is the last of them, the two geometry fields are
  not read.
- `area_element_group_time -yes` re-evaluates the records at the start of every
  time step (`step_start()` in `top.cc`), which also re-applies a group that a later
  `element_group` record changed. A control index without `control_timestep`
  does not perform this per-time-step evaluation.

## Differences with the Professional version

None known.

## See also

- [control_element_group](control_element_group.md)
- [element_group_apply](element_group_apply.md)
- [area_element_group_sequence_no_selectors](area_element_group_sequence_no_selectors.md)
