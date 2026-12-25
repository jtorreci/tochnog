# mesh_element_group_apply

Selects the element groups that are evaluated in the calculation, globally or for one control index.

**Status:** complete

## Description

`mesh_element_group_apply` restricts the element calculation to the elements of the listed element groups. Elements of other groups are skipped: they add no stiffness, load or stress, and keep the state they had when they were last evaluated. A node whose elements are all skipped is dormant: the boundary conditions do not drive it and it stays at rest, as a node of a `group_time` group that is not alive.

The selection can be given in two ways:

- `mesh_element_group_apply` applies in every timestep. The groups of all `mesh_element_group_apply` records are united.
- `control_mesh_element_group_apply` applies only at its own control index, whether or not that index also has a `control_timestep` record. A control record overrules the global records at its control index, also when it lists different groups.

Without either record every group is evaluated.

## Syntax

```
mesh_element_group_apply         index group_0 [group_1 ...]
control_mesh_element_group_apply index group_0 [group_1 ...]
```

Both records hold integer element group numbers after the index and at most `DATA_ITEM_SIZE` (190) values in total (`db_records.cc`).

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Record index. For `control_mesh_element_group_apply` it is the control index at which the selection applies; for `mesh_element_group_apply` it is only a record number, because its groups apply to every control index. |
| `group_n` | Integer number of an element group to evaluate. An element without an `element_group` record counts as group 0. |

When a selection is active, an element is evaluated if and only if its element group is in the active list; the list is not extended by a default. For a control index with a `control_mesh_element_group_apply` record, only that record is read; otherwise the union of all `mesh_element_group_apply` records is used.

## Example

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
element_group 1 0
element_group 2 1
group_type 0 -materi
group_type 1 -materi
group_materi_memory 0 -total_linear
group_materi_memory 1 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_young 1 2000.
group_materi_elasti_poisson 0 0.
group_materi_elasti_poisson 1 0.
geometry_line 1 0 0 2 0 0.01
geometry_line 3 0 1 2 1 0.01
bounda_dof 0 -geometry_line 1 -velx -vely
bounda_dof 1 -geometry_line 3 -vely
bounda_time 1 0 0 2 0.04
control_timestep 0 0.5 1
control_timestep 1 0.5 1
mesh_element_group_apply 0 0
target_item 0 -node_dof 4 -sigyy
target_value 0 50. 1.e-8
target_item 1 -node_dof 6 -sigyy
target_value 1 0. 1.e-12
end_data
```

Two quad4 elements lie side by side: element 1 in group 0 with Young's modulus 1000 and element 2 in group 1 with 2000. `mesh_element_group_apply 0 0` evaluates only group 0. The top edge of the mesh moves downwards under the prescribed vertical velocity, so the group 0 element carries a vertical stress `sigyy` of 50 at node 4, while node 6 belongs only to the skipped element 2, stays dormant and keeps `sigyy` 0. With both groups evaluated, node 6 would carry the same vertical strain with twice the modulus, `sigyy` 100.

## Output

The records write nothing of their own. They change which elements are evaluated and therefore the nodal results and the state of the skipped elements.

## Notes

- `element_group_applied()` and `element_group_apply_active()` in `group.cc` hold the selection; `elem()` in `elem.cc` skips an element whose group is not applied, and `bounda_node_dormant()` in `bounda.cc` marks the nodes whose elements are all skipped as dormant.
- The dormant rule of an excluded group does not depend on `global_node_dof_empty`: a node that belongs only to skipped elements is not driven by `bounda_dof` also with `global_node_dof_empty -no`. A node shared with an evaluated element is not dormant.
- The selection is evaluated at each control index: a `control_mesh_element_group_apply` record applies to its own control index only, and at another control index without a control record the global `mesh_element_group_apply` records apply (or, without them, every group is evaluated).
- Validation inputs in `validation-suite/test-2026/`: `mesh_element_group_apply1`, `mesh_element_group_apply2`, `control_mesh_element_group_apply1` and `control_mesh_element_group_apply2`.

## Differences with the Professional version

- The GNU reads both records with an index and applies a control selection at its control index, as the manual states. The Professional reads `mesh_element_group_apply` without an index, applies the selection only at control index 0 and deletes the other elements for the whole run; a later `control_mesh_element_group_apply` has no effect: [MESH-EG-APPLY](../DIVERGENCES-PROFESSIONAL.md#mesh-eg-apply). `mesh_element_group_apply 0 0` gives the same results in both programs.

## See also

- [control_mesh_element_group_apply](control_mesh_element_group_apply.md)
- [group_time](group_time.md)
- [global_node_dof_empty](global_node_dof_empty.md)

## History

Both records were added on 2026-11-02 (F5 W1 U5).
