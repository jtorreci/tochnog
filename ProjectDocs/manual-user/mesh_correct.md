# mesh_correct

Corrects the node order of interface elements so that the interface opens along the direction the interface element reads its two sides from.

**Status:** complete

## Description

Interface elements are `-quad4` and `-hex8` elements of a group marked with `group_interface -yes`. Such an element has two sides whose nodes coincide (or nearly coincide) and two sides that open across the interface. The interface element accepts an opening along eta for a quad4 and along zeta for a hex8; when the coincident sides lie along another isoparametric direction instead, the element has its nodes in the wrong order and the interface behaves differently or fails.

With `mesh_correct -yes` the program examines the interface elements of the mesh and reorders the nodes of those whose opening direction is not the interface direction. The geometry is unchanged: only the node order of the element record changes.

The program measures the distance from the first node to the second, third and (for a hex8) fifth node along the isoparametric directions xi, eta and zeta. When another direction from the first node is strictly shorter than the interface direction, that direction is the opening direction and the element is reordered. An element whose shortest direction is the interface direction, or whose distances are equal (for example a square element), keeps its order.

## Syntax

```
mesh_correct -yes
```

The node orders written for an opening along a direction other than the interface direction are:

| Element | Opening along | New node order |
|---|---|---|
| `-quad4` | xi | `n1 n3 n2 n4` |
| `-hex8` | xi | `n2 n4 n6 n8 n1 n3 n5 n7` |
| `-hex8` | eta | `n1 n2 n5 n6 n3 n4 n7 n8` |

## Parameters

| Parameter | Value | Meaning |
|---|---|---|
| switch | `-yes` | Correct the node order of the interface `-quad4` and `-hex8` elements. |
| switch | `-no` | Leave all elements as they are; the default when the record is absent. |

`mesh_correct` has no index and holds one keyword value. Only the value `-yes` switches the correction on; any other value leaves the mesh unchanged.

## Example

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
mesh_correct -yes
node 1 0. 0.
node 2 1. 0.
node 3 0. 1.
node 4 1. 1.
node 5 0. 1.
node 6 1. 1.
node 7 0. 2.
node 8 1. 2.
element 1 -quad4 1 2 3 4
element 2 -quad4 5 6 7 8
element 3 -quad4 3 5 4 6
element_group 3 1
group_type -ra 0 1 -ra -materi
group_materi_elasti_young 0 1.
group_interface 1 -yes
group_interface_materi_elasti_stiffness 1 1. 1.
end_data
```

Interface element 3 covers the interface between the two solid elements. Nodes 3 and 5 coincide, so the opening runs along xi, not along eta. After the correction the database file shows `element 3 -quad4 3 4 5 6`: the second and third nodes are exchanged. Without `mesh_correct -yes` the record keeps `3 5 4 6`.

## Output

The record writes nothing of its own; it changes the node order of the corrected element records in the database.

## Notes

- `mesh_correct_interfaces()` in `mesh.cc` performs the correction; `step_start()` in `top.cc` calls it at every step start, after the mesh generators of the control index and before the material data of the step.
- Only `-quad4` elements with four nodes and `-hex8` elements with eight nodes in a group with a `group_interface` record are examined. An element without an `element_group` record counts as group 0. Quadratic interface elements such as `-quad9` and `-hex27`, and all other element types, are left unchanged.
- The correction is idempotent: after a reorder the interface direction is the shortest one, so a second call does not change the element again.
- When at least one element is changed, `mesh_has_changed(VERSION_NORMAL)` in `mesh.cc` is called, so derived mesh data are rebuilt for the new connectivity.
- Validation inputs in `validation-suite/test-2026/`: `mesh_correct1` to `mesh_correct4` and `mesh_correct_off1`.

## Differences with the Professional version

No known differences.

## See also

- [group_interface](group_interface.md)
- [mesh_interface_triangle](mesh_interface_triangle.md)

## History

The record and its node orders were added on 2026-11-08 (F5 T4 U5d).
