# node_bounded_index

For every principal dof of a node, the index of the `bounda_dof` record that prescribes it.

**Status:** complete

## Description

`node_bounded_index` is a per-node output record. It tells, for every principal dof of every node, which `bounda_dof` record prescribes that dof. A dof that no `bounda_dof` record prescribes is marked `-nothing`.

The record answers the question "why is this dof fixed, and by which record": it replaces the manual search through the `bounda_dof` records that select a node, and gives the record index that the group records refer to. It is useful together with `group_materi_plasti_boundary`, which identifies an element on a wall by the `bounda_dof` index of its nodes, and for checking a boundary input against the mesh.

The record is written by the program; an input value has no effect, because `bounda()` in `bounda.cc` resets and refills the record at every step.

## Syntax

```
node_bounded_index 1 0 0 -nothing -nothing
```

## Parameters

| Parameter | Meaning |
|---|---|
| index | Node number. Every active node of the mesh has a record. |
| values | One integer per principal dof, in the order of the dof list: the index of the `bounda_dof` record that prescribes that dof, or `-nothing` when the dof is free. |

The record holds one integer per principal dof of the initialization part (`data_length` `ini.npuknwn` in `db_records.cc`), the same order as the dof labels. Dofs that the same node receives from several `bounda_dof` records get the highest record index. Dofs that are bounded by another mechanism, such as an `mpc` or a groundflow phreatic condition, keep `-nothing`, because no `bounda_dof` record with an index prescribes them.

## Example

A square `-quad4` element whose bottom node 1 is fixed in x and y by `bounda_dof` record 0, nodes 2 and 3 by records 2 and 3, and whose top node 4 is fixed in x only by record 1.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
bounda_dof 0 1 -velx -vely
bounda_dof 2 2 -velx -vely
bounda_dof 3 3 -velx -vely
bounda_dof 1 4 -velx
bounda_time 1 0.01
control_timestep 0 1. 1.
end_data
```

In the database, the velocity slots of node 4 read `1 -nothing`: velocity x is prescribed by `bounda_dof` record 1 and velocity y is free. The nodes without a `bounda_dof` record have `-nothing` in every slot.

## Output

`node_bounded_index <node> <index per principal dof>` in the database, written by `control_print_database -yes`. The record is marked print only in `db_records.cc`, so the post-processing printers read it as a name value.

## Notes

- The record is reset in `bounda()` in `bounda.cc` with all slots `-nothing` and then filled where a `bounda_dof` record bounds a dof; `bounda()` runs in every iteration.
- `group_materi_plasti_boundary` in `group.cc` reads `node_bounded_index` to decide whether an element lies on a wall: a velocity or displacement dof of one of its nodes must be bounded by a listed `bounda_dof` record index.
- A `bounda_dof` record that prescribes a dof through a geometry, a node list or a range fills the same slot with its own record index.

## Differences with the Professional version

None known.

## History

The record was added together with its `bounda_dof` index filling; `group_materi_plasti_boundary` was changed to read the recorded index instead of matching element groups.
