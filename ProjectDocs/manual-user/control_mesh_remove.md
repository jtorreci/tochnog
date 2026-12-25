# control_mesh_remove

Removes mesh elements that are completely inside other elements, or whose nodes are all tied by an mpc.

**Status:** complete

## Description

`control_mesh_remove` deletes whole elements from the mesh. Two methods select the elements:

- `-method1` treats the active elements of the listed reference groups as containers and removes the elements of a candidate group that lie completely inside them. The meshes need not share nodes: the test uses positions. An element over a gap between two reference elements is kept when one of its integration points falls in the gap; an element that spans two adjacent reference elements is removed.
- `-method3` removes an element when every one of its nodes has an mpc, that is, is the constrained node of an `mpc_node_number` record. Such elements are the ones whose nodes were all tied, for example by `mpc_element_group` or `mpc_linear_quadratic`.

The record is evaluated on every step of its control index, also at an index without a `control_timestep`. By default the removed elements are deleted from the mesh; with `control_mesh_remove_really index -no` they become inactive instead and can return to the calculation later, as [control_mesh_remove_really](control_mesh_remove_really.md) describes.

## Syntax

```
control_mesh_remove index -method1 element_group_0 element_group_1 [element_group_2 ...]
control_mesh_remove index -method3
```

The record is a variable-length record of integer values after the index (`db_records.cc`): the method word, followed, for `-method1`, by the candidate group and at least one reference group.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer control index at which the removal is evaluated. |
| `-method1` | Select the elements of `element_group_0` that lie completely inside elements of the reference groups. |
| `element_group_0` | Group whose elements are candidates for removal. |
| `element_group_n` | Groups whose active elements are the containers. A group listed again as a candidate gives no reference elements. |
| `-method3` | Select the elements whose nodes all have an mpc. Takes no element groups: with a group the run stops with an input error for `control_mesh_remove`. |

A method word other than `-method1` or `-method3` stops the run with `Error: control_mesh_remove method must be -method1 or -method3.` With `-method1` and no reference group nothing is removed. Both methods exist only when the record is given; there is no default action.

### Selection tests

- `-method1` tests the nodes of a candidate element (the mid nodes of a quadratic element included) and, in addition, its integration points. Every point must lie inside an active element of one of the reference groups; each point may lie in a different reference element.
- A point on the boundary of a reference element counts as inside. The tolerance is about `2.02e-4` in the natural coordinates of 1D and quadrilateral and hexahedral elements, and `0.85e-4` in the barycentric coordinates of triangles, tetrahedra and prisms.
- A curved quadratic reference element is tested with its curved edges. Elements without an integration rule (trusses, beams, springs) and interface elements are tested on their nodes only.
- `-method3` tests the node numbers of the active `mpc_node_number` records: an element is removed when each of its nodes is the constrained node of such a record. A node that is only a master node does not count.
- With `control_mesh_remove_geometry index geometry_entity geometry_index` the removal is restricted to elements whose nodes all lie in that geometry. The companion record requires `control_mesh_remove` at the same index.

## Example

```tochnog
echo -no
number_of_space_dimensions 2
end_initia
node 1 -1. -1.
node 2 3. -1.
node 3 -1. 3.
node 4 3. 3.
element 1 -quad4 1 2 3 4
element_group 1 1
node 11 0. 0.
node 12 1. 0.
node 13 0. 1.
node 14 1. 1.
element 2 -quad4 11 12 13 14
element_group 2 0
control_mesh_remove 10 -method1 0 1
end_data
```

Element 2, of group 0, lies completely inside element 1, of group 1, so it is removed and the run ends with element 1 as the only element of the mesh.

## Notes

- `mesh_remove()` in `mesh_remove.cc` implements the record; `step_start()` in `top.cc` calls it on every step of the control index.
- The points of a candidate element are located in the reference elements with `point_el()` in `point_el.cc`, the locator that `post_point` also uses.
- Because the integration points are sampled, a gap or a reentrant corner between two integration points of an element is not seen: such an element is removed.
- Elements that are inactive from an earlier removal are tested again in every pass of a control index with `control_mesh_remove`; an element that is no longer selected becomes active again.
- A missing `element_group` record counts as group 0 for both candidates and reference elements.

## Differences with the Professional version

- A curved quadratic reference element: the GNU tests the curved element; the Professional tests the straight element of its corner nodes, so a node between the straight and the curved edge is inside in the GNU only: [REMOVE-METHOD1-CURVED](../DIVERGENCES-PROFESSIONAL.md#remove-method1-curved).
- `-method1` also tests the integration points of a candidate element; the Professional tests its nodes only and therefore removes an element that covers a gap or a reentrant corner between the reference elements: [REMOVE-METHOD1-INTPNT](../DIVERGENCES-PROFESSIONAL.md#remove-method1-intpnt).
- The tolerances above lie inside the windows measured on the Professional.

## See also

- [control_mesh_remove_really](control_mesh_remove_really.md)
- [control_mesh_delete_element](control_mesh_delete_element.md)
- [mpc_node_number](mpc_node_number.md)
- [mpc_element_group](mpc_element_group.md)

## History

`-method1` was changed to a position test by F5 T4 U9f (2026-11-13); before, it compared node numbers. The integration point test and the curve test of reference elements were added then as well.
