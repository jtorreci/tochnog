# bounda_time_until_data

Reduces the load of a boundary while a monitored data item falls from a start value to a wanted value.

**Status:** complete

## Description

`bounda_time_until_data` watches a value of the calculation, such as the summed reaction force of a node, and lowers the load of the `bounda_time` record with the same index as that value moves from the `start` level to the `wanted` level. The companion record `bounda_time_until_value_minimum` gives the two levels: the load stays at its full table value while the monitor is outside the range between them, falls with a quadratic curve inside it, and becomes zero past `wanted`.

This is used to release a prescribed velocity or displacement gradually, so that the force response of the structure ends at a minimum instead of jumping.

The records are read in `bounda()` in `bounda.cc`; the data item is read by `data_item_value()` in the same file. The definitions are `BOUNDA_TIME_UNTIL_DATA` and `BOUNDA_TIME_UNTIL_VALUE_MINIMUM` in `db_records.cc`.

## Syntax

```
bounda_time_until_data          <index> <data_item_name> <data_item_index> <data_item_number>
bounda_time_until_value_minimum <index> <wanted> <start>
```

- `<index>` is the boundary index of the `bounda_time` record whose load is reduced. Both records need a `bounda_time` record at that index; the combination check in `input_check_required()` (`input.cc`) stops the run otherwise, and `check_combination -no` switches the check off.
- `<data_item_name>` is a DOUBLE PRECISION data item of the database, written as a record name, for example `-post_node_result` (the summed value of a [post_node](post_node.md) record) or `-node_rhside`. The sign of the name is ignored.
- `<data_item_index>` is the index of that data item, and `<data_item_number>` its component: a dof label such as `-velx`, or a plain position in the record.
- If the monitored data item is not active, the record stays inactive: no reduction is applied and no error is given.
- `bounda_time_until_value_minimum` is mandatory when `bounda_time_until_data` is given. Without it the run stops with `Error detected for data item : bounda_time_until_value_minimum` and the boundary index.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Boundary index of the `bounda_time` record that is reduced. |
| `data_item_name` | Record name of the monitored data item. |
| `data_item_index` | Index of the monitored data item. |
| `data_item_number` | Component of the monitored data item. |
| `wanted` | Monitored value at which the load becomes zero. |
| `start` | Monitored value at which the reduction begins. |

### The reduction factor

Let `m` be the monitored value of the step, `W = wanted*first` and `S = start*first`, where `first` is the monitored value at the moment the mechanism first acts:

```text
m < W        : factor 0
W <= m < S   : factor ( (m - W) / (S - W) )^2, at most 1
otherwise    : factor 1
```

- The comparisons use the raw value `m`, not the ratio `m/first`. With a negative monitor, for example a summed reaction force, "lower" therefore means more negative.
- `first` is written once to the database as `bounda_time_until_first`, on the first active step of the boundary index.
- When the factor lies in the middle range it is written to `bounda_time_until_used`; outside that range no `bounda_time_until_used` record is written for that step.
- The monitor `m` is the value of the previous time step, because the data item is filled at the end of the step.
- The load of the `bounda_time` record is multiplied by the factor; the times of the table are not changed.

## Example

A bar whose node 2 is pulled at the velocity 1 of its table, with the reaction of node 2 summed by a [post_node](post_node.md) record. The monitor is the summed reaction: it starts at -10 and becomes more negative at every step. Once its magnitude passes three times the first value (the monitor is below -30) the prescribed velocity is reduced; at five times (-50) it would become zero.

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0.
node 2 1.
element 1 -bar2 1 2
group_type 0 -materi
group_materi_elasti_young 0 100.
group_materi_elasti_poisson 0 0.
group_materi_memory 0 -total_linear
bounda_dof 0 1 -velx
bounda_time 0 0. 0. 100. 0.
bounda_dof 1 2 -velx
bounda_time 1 0. 1. 100. 1.
geometry_point 0 1. 1.e-4
post_node 0 -node_rhside -sum -geometry_point 0
bounda_time_until_data 1 -post_node_result 0 -velx
bounda_time_until_value_minimum 1 5. 3.
control_timestep 0 0.1 0.7
end_data
```

After seven steps of 0.1 the `.dbs` file shows `node_dof  2  0.0928344726563 0.448345947266 44.8345947266 0 0 0 0 0`: the velocity of the node is no longer 1 but the reduced value 0.0928344726563. The two monitor records record the mechanism: `bounda_time_until_first  1  -10` and `bounda_time_until_used  1  0.0928344726563`.

## Output

- `bounda_time_until_first` at the boundary index: the monitor value `first` at the first active step.
- `bounda_time_until_used` at the boundary index: the reduction factor of the step, written when the monitor is between `wanted*first` and `start*first`.

Both are written into the `.dbs` database.

## Notes

- The record is the boundary-indexed form of the mechanism. The Professional manual writes it without an index; here the first value is the boundary index and the three values of the data item follow it.
- `bounda_time_until_force` ([bounda_time_until_force](bounda_time_until_force.md)) covers the reaction-force case without a monitored data item, with a linear reduction from the previous reaction.
- `control_timestep_until_data` ([control_timestep_until_data](control_timestep_until_data.md)) is the related record that decides whether a control index acts at all, from a monitored data item.
- `bounda_time_until_value` is not read: the run stops with `I do not know : bounda_time_until_value (use bounda_time_until_value_minimum)`. `bounda_time_until_value_maximum` is not a keyword of this program; the run stops with `I do not know : bounda_time_until_value_maximum`.
- The reduction multiplies the load of the step: the table modifiers ([bounda_time_units](bounda_time_units.md), [bounda_time_factor](bounda_time_factor.md)) first convert the table, then the reduction acts on the load, and then the spatial factors of [bounda_factor](bounda_factor.md).

## Differences with the Professional version

- The record takes a boundary index in this program; the Professional manual lists it without an index. No row in the divergence table.
- The comparison of the monitor with `wanted*first` and `start*first` follows the Professional, including the case of a negative reaction force. No known difference in the factor.

## See also

- [bounda_time_until_force](bounda_time_until_force.md)
- [post_node](post_node.md)
- [bounda_dof](bounda_dof.md)
- [control_timestep](control_timestep.md)
