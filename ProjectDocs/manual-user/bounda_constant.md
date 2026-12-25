# bounda_constant

Keeps the prescribed value of a dof at the value it already has, instead of taking it again from the load table.

**Status:** complete

## Description

Normally a `bounda_unknown` or `bounda_dof` record prescribes a new value at every time step, taken from the `bounda_time` table of the same index. With `bounda_constant ... -yes` the node keeps the value it has from the previous step, as long as that value is not zero; the load table is used only while the previous value is still zero.

Use it when a dof must settle at the level the surrounding material has reached and stay there while the rest of the model evolves, for example a pressure or a velocity that should no longer follow the table.

## Syntax

```
bounda_constant <index> -yes
bounda_constant <index> -no
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Boundary index of the `bounda_unknown` (or `bounda_dof`) record whose dofs are kept constant. |
| switch | `-yes` keeps the value; `-no` leaves the usual table behaviour. Only the word `-yes` activates the record; any other value, and an absent record, leaves it off. |

## Example

Node 1 is held and the velocity of node 2 is prescribed by a table that is 1 up to t = 1 and 2 at t = 2. With `bounda_constant 1 -yes` the velocity of node 2 stays at 1 in the second step.

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0
node 2 1
element 1 -bar2 1 2
group_type 0 -materi
group_materi_elasti_young 0 100.
group_materi_elasti_poisson 0 0.
group_materi_memory 0 -total_linear
bounda_unknown 0 1 -velx
bounda_time 0 0. 0. 10. 0.
bounda_unknown 1 2 -velx
bounda_time 1 0. 1. 1. 1. 2. 2.
bounda_constant 1 -yes
control_timestep 0 1. 2.
target_item 0 -node_dof 2 -velx
target_value 0 1. 1.e-8
end_data
```

Look at `node_dof  2  1 2 200 0 0 0 0 0`: the velocity is 1, the value of the first step, although the table gives 2 at t = 2. Without the record the last line would be `node_dof  2  2 3 300 ...`.

## Notes

- The first step still takes the load: the value that is kept is the nodal value of the previous step, and at the start of the calculation that value is zero.
- A previous value of exactly zero does not count: while the dof holds zero the load is applied as usual. A table that starts at zero therefore still jumps to its next value.
- The record acts only on dofs placed at or after `materi_velocity` in the initialization part, that is the velocity dofs and the dofs written after them. If `materi_velocity` is not initialized, every dof is affected.
- It has no effect on a `bounda_force` load: a force is not a prescribed value that can be kept.
- The combination check requires a `bounda_unknown` record at the same index (`data_required` in `db_records.cc`). With only a `bounda_dof` record the run stops with `Data item : bounda_constant` / `can only be used in combination with : bounda_unknown` unless `check_combination -no` is set in the input.
- The kept value is also the value used by the other records that read the prescribed dof, so a target on the node dof shows it directly.

## Differences with the Professional version

No known differences.

## See also

- [bounda_dof](bounda_dof.md)
- [conventions](conventions.md)
