# group_time

Limits the active time window of the elements in an element group.

**Status:** complete

## Description

`group_time` gives a birth time and a death time for an element group. An element is active in a step that ends at time `t` when `birth_time < t <= death_time`, and at `t = 0` when `birth_time = 0`. Before the birth time and after the death time the element is skipped: it adds no stiffness, mass or load. This is useful for staged construction and for removing a part during a calculation.

Without `group_time` (and without [group_time_fill](group_time_fill.md)) the elements of the group are always active. If both records exist, `group_time` supplies the active window.

The record is defined in `db_records.cc` (`GROUP_TIME`) with item type `DOUBLE_PRECISION`, length 2, data class `GROUP_TIME`, required record `GROUP_TYPE`, and one record per element group. It is read in `group.cc` by `group_time_alive()`, which `elem.cc` (`elem()`) and `bounda.cc` (`bounda()` and `bounda_node_dormant()`) call. The recovery functions `element_recovery_birth()` and `node_recovery_death()` in `group.cc` also use the window.

## Syntax

```
group_time <index> <birth_time> <death_time>
```

`index` is the element group. `birth_time` is the time at which the window opens and `death_time` is the time at which it closes. Both values are required.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Element group number. |
| `birth_time` | DOUBLE, time; the group is active after this time (the birth time itself is excluded, except at `t = 0` when it is 0). |
| `death_time` | DOUBLE, time; the group remains active through this time and is inactive after it. Use a large value such as `1.e20` for no death. |

## Example

A truss group born at `t = 1`. Node 1 has a prescribed velocity from `t = 0`, but its element is inactive until `t = 1`, so node 1 reaches `disx = 0.1` at `t = 2`. Look at `node_dof` 1 `disx`.

```tochnog
(
A truss group born at t = 1.
)
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
end_initia
node 1 0.
node 2 1.
element 1 -truss 1 2
group_type 0 -truss
group_truss_memory 0 -total_linear
group_truss_area 0 1.
group_truss_elasti_young 0 1.
group_time 0 1. 1.e20
bounda_dof 0 1 -velx
bounda_time 0 0.1
control_timestep 0 5.e-1 2.
target_item 0 -node_dof 1 -disx
target_value 0 0.1 1.e-8
end_data
```

## Notes

A node whose elements are all inactive is not driven by `bounda_dof` or `bounda_unknown` while `global_node_dof_empty -yes` holds (the default). With `global_node_dof_empty -yes` such a node stays at rest: its velocity is zero and its displacement and integrated velocity keep their values. With `global_node_dof_empty -no` the boundary records are still applied to it; in a velocity analysis a free velocity component is set to zero and its displacement keeps the start-of-step value. Nodes that belong to no element are not affected.

At a birth or a death, the nodal stress and strain recovery uses the weighted average of the current point values of the elements that are active after the change, through `element_recovery_birth()` and `node_recovery_death()` in `group.cc`.

## Differences with the Professional version

No known differences.

## See also

- [group_time_fill](group_time_fill.md)
- [global_node_dof_empty](global_node_dof_empty.md)
- [nodal_stress_recovery](nodal_stress_recovery.md)

## History

- The inactive-node boundary behavior and the nodal stress and strain recovery at birth and death were aligned with the Professional version.
