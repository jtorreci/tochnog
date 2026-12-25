# global_node_dof_empty

Sets the dofs of nodes that are connected only to empty or inactive elements to zero.

**Status:** complete

## Description

A node that is connected only to empty elements has no stiffness and no material. This record decides what happens to the dofs of such a node at the end of every time step. An element counts as empty when every `group_type` value of its group is `-empty` or `-none`, or when its group has a `group_time` record and is not alive at the end of the step. Nodes that belong to no element at all are not touched.

- `-yes` (default): all dofs of the node are set to zero. The displacement (with `materi_displacement`) keeps the value of the start of the step, and the integrated velocity (with `materi_velocity_integrated`) is kept in the same way.
- `-no`: the other dofs keep their values. Each velocity component that no `bounda_dof` prescribes is set to zero, and its displacement gets no increment. This velocity zeroing is done only when `materi_velocity` is active.

The switch also decides whether `bounda_dof` drives the nodes of elements that are not alive because of `group_time` or because of `mesh_activate_gravity_method -method1`: with `-yes` such nodes are not driven, with `-no` their `bounda_dof` records are applied. An element group excluded by `mesh_element_group_apply` or `control_mesh_element_group_apply` is not made empty by the exclusion: a non-empty excluded group keeps its state, while a group whose `group_type` is already `-empty` remains empty in the empty-type branch of `bounda_node_dormant()` in `bounda.cc`.

## Syntax

```
global_node_dof_empty switch
```

`switch` is `-yes` or `-no`. The record takes no index.

The record is defined as `GLOBAL_NODE_DOF_EMPTY` in `db_records_initialize()` in `db_records.cc`: INTEGER, one value, no index. `top()` in `top.cc` calls `node_dof_empty_apply()` in `bounda.cc` once per time step on the final nodal values; `bounda_node_dormant()` in `bounda.cc` marks the dormant nodes.

## Parameters

| Parameter | Meaning |
|---|---|
| `switch` | `-yes` (default): zero the dofs of a node connected only to empty or inactive elements, keeping the displacement and the integrated velocity. `-no`: keep the other dofs; set each velocity component that no `bounda_dof` prescribes to zero without a displacement increment. |

## Example

```tochnog
(
Two quad4; element 2 is in group 1 with group_type -empty, so nodes 3 and 6
are connected only to an empty element. Their node_dof input is 1.1 .. 2.0.
With global_node_dof_empty -yes every dof is zero except the displacement
1.3 1.4.
)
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
element_group 2 1
node_dof 3 1.1 1.2 1.3 1.4 1.5 1.6 1.7 1.8 1.9 2.0
node_dof 6 1.1 1.2 1.3 1.4 1.5 1.6 1.7 1.8 1.9 2.0
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
group_type 1 -empty
global_node_dof_empty -yes
bounda_dof 0 -ra 1 4 -ra -velx -vely
bounda_dof 1 -ra 2 5 -ra -velx
bounda_time 1 0.01
control_timestep 0 1. 1.
end_data
```

In the `.dbs` file nodes 3 and 6 have `0 0 1.3 1.4 0 0 0 0 0 0`: velocity zero, the input displacement 1.3 1.4 kept, and the six stress dofs zero.

## Notes

- Elements that are empty through `materi_density` or `materi_diffusion` (`element_empty`) are not counted as empty here.

## Differences with the Professional version

- Both the program and the Professional keep the displacement of such a node, although the manual says that all dofs are zeroed. Id: `GLOBAL-NODE-DOF-EMPTY-DISPLACEMENT`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- The exclusion by `mesh_element_group_apply` / `control_mesh_element_group_apply` does not make a non-empty group empty, so nodes of a non-empty excluded group keep their state; a group already `group_type -empty` remains empty. The Professional applies those records only at index 0. Id: `MESH-EG-APPLY`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [group_time](group_time.md)
- [bounda_dof](bounda_dof.md)

## History

- The displacement, the integrated velocity and the unprescribed velocity with `-no` were aligned with the Professional version (2026-11-03 to 2026-12-06).
