# control_mesh_mirror

Mirrors the whole mesh about a coordinate plane, duplicating every node and every element.

**Status:** complete

## Description

`control_mesh_mirror index -x` (or `-y`, `-z`) adds a mirrored copy of the mesh to the model. Every node is duplicated with the chosen coordinate negated, and every element is duplicated on the new nodes. A half model becomes the full model without a new mesh, and the number of nodes and elements doubles.

The mirrored nodes keep the data of their source nodes and the mirrored elements keep the state of their source elements, so a mirror can also be applied after a time step: the new nodes carry the nodal dofs and the new elements the integration point state of their sources. A node that lies on the mirror plane is duplicated as well and is not merged with its copy; use `control_mesh_merge` afterwards when the nodes on the plane must be one.

The record acts once per control index, on the first step of that index, also when the same index carries a multi-step `control_timestep`.

## Syntax

```
control_mesh_mirror index axis
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer control index at which the mesh is mirrored. |
| `axis` | `-x`, `-y` or `-z`: mirror about the plane x = 0, y = 0 or z = 0. Any other value stops the run with `Error: control_mesh_mirror axis must be -x, -y or -z.` |

The record holds one integer value after the index (`db_records.cc`). There is no default: without the record the mesh is not mirrored.

## Example

```tochnog
echo -no
number_of_space_dimensions 2
end_initia
node 1 0. 0.
node 2 1. 0.
node 3 1. 1.
node 4 0. 1.
element 1 -quad4 1 2 3 4
control_mesh_mirror 0 -x
end_data
```

The run ends with eight nodes and two elements: nodes 6, 7, 8 and 9 are the copies of nodes 1 to 4 with the x coordinate negated, and element 4 is a `-quad4` on nodes 6 to 9.

## Notes

- `mesh_mirror()` in `mesh.cc` implements the record; `step_start()` in `top.cc` calls it on the first step of the control index.
- New nodes are numbered `source + max_node + 1` and new elements `source + max_element + 1`, where `max_node` and `max_element` are the highest node and element indices the database holds before the mirror; those values can lie above the highest nodes and elements of the mesh, so numbers between the old and the new ones stay unused. The numbering follows the Professional.
- All node-class records except the coordinates are copied to the new nodes unchanged; in particular the mirrored copies of a velocity or displacement field are not negated.
- The coordinates of `node_start_refined` are mirrored as well. The new elements are created with the data of their source elements and then receive the integration point state of the source.
- In a 2D model, `-z` negates no coordinate, because a 2D model has no z coordinate: the copies coincide with their source nodes.
- On the same control index the one-shot mesh records act in the order `control_mesh_macro`, `control_mesh_copy`, `control_mesh_move`, `control_mesh_switch`, `control_mesh_mirror`.

## Differences with the Professional version

- Mirroring a `-hex27` element that carries integration point data succeeds in the GNU, which copies the element and all its records; the Professional stops with a program error on the same duplicate: [HEX27-COPY-ASSERT](../DIVERGENCES-PROFESSIONAL.md#hex27-copy-assert).

## See also

- [control_mesh_copy](control_mesh_copy.md)
- [control_mesh_once_per_control](control_mesh_once_per_control.md)

## History

Implemented on 2026-08-05; aligned with the Professional for an index after a time step in F4 T8 (2026-10-10).
