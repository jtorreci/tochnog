# control_timestep_until_data

Stops the time steps of a control index when a monitored value leaves the range between a minimum and a
maximum.

**Status:** complete

## Description

`control_timestep_until_data` names the data items that the program watches during the time steps of a
control index. `control_timestep_until_minimum` and `control_timestep_until_maximum` give the lower and the
upper bound of each watched item. After every time step the program reads each watched value. When a value is
smaller than its minimum or larger than its maximum, the step that produced the value is the last step of the
time span and the calculation goes on: with the next pair of the same `control_timestep` record, or with the
next control index.

This is the way to end a phase of a calculation at the moment a condition is reached, instead of at a fixed
time. For example, a load phase can end when a stress or a displacement of a post point passes a limit, and a
second control index then continues with another loading.

One record holds up to ten watched items. Each item is a triple `record index number`, written as in
[control_print_history](control_print_history.md): the name of the record, its index, and a dof label
(`-sigyy`, `-velx`) or the position of the value in the record. For example `-node_dof 4 -sigyy` watches the
stress `sigyy` of node 4 and `-post_point_dof 3 -velx` the velocity of post point 3.

Both companion records are required at the index, with one value per watched item. When one is missing or has
another number of values, the run stops with

```
Error detected for data item : control_timestep_until_minimum
Error detected for record : <index>
```

or the same message with `control_timestep_until_maximum`. A list of watched items whose length is not a
multiple of 3 is reported as an error on `control_timestep_until_minimum`.

The records apply to a control index with `control_timestep`; the check runs after every step of that index.

## Syntax

```
control_timestep_until_data <index> <record_0> <record_index_0> <number_0> [<record_1> <record_index_1> <number_1> ...]
control_timestep_until_minimum <index> <minimum_0> [<minimum_1> ...]
control_timestep_until_maximum <index> <maximum_0> [<maximum_1> ...]
```

The index of the three records is the same: the control index whose time steps are cut short.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Control index; the index of the `control_timestep` record to stop. |
| `record_i` | Name of the watched data item, with a minus sign: `-node_dof`, `-post_point_dof`, ... |
| `record_index_i` | Index of the watched record, for example the node number for `-node_dof`. |
| `number_i` | Dof label (`-sigyy`, `-velx`) or the 0-based position of the value in the record. |
| `minimum_i` | Lower bound of item `i`, in the unit of the watched value. |
| `maximum_i` | Upper bound of item `i`, in the unit of the watched value. |

`control_timestep_until_data` holds integer values: the record names, the indices and the labels or positions.
`control_timestep_until_minimum` and `control_timestep_until_maximum` hold double-precision values.

## Example

```tochnog
(
One quad4 in compression; the time steps of index 0 stop when sigyy of
node 4 falls below the minimum, and index 1 runs its two steps.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_memory 0 -updated_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.
bounda_dof 0 1 -velx -vely
bounda_dof 1 2 -vely
bounda_dof 2 3 -velx
bounda_dof 3 4 -vely
bounda_time 3 0 0 1 -0.01
bounda_dof 4 3 -vely
bounda_time 4 0 0 1 -0.01
control_timestep 0 0.1 1.
control_timestep 1 0.1 0.2
control_print_history 0 -node_dof 4 -sigyy
control_print_history 1 -node_dof 4 -sigyy
control_timestep_until_data 0 -node_dof 4 -sigyy
control_timestep_until_minimum 0 -0.5
control_timestep_until_maximum 0 100.
end_data
```

The file `node_dof_4_sigyy.his` has five rows: 0.1 with -0.1, 0.2 with -0.3, 0.3 with -0.6 from index 0, then
0.4 with -1.0 and 0.5 with -1.5 from index 1. Index 0 stops at t = 0.3 because -0.6 is below the minimum of
-0.5; without the record index 0 would run to t = 1.

## Notes

- The check runs after the step has finished and its history has been written, so the value that leaves the
  range appears in the output of [control_print_history](control_print_history.md).
- The check ends the current time span of the `control_timestep` record only. When the record has a second
  pair, that pair still takes its first step, which is checked again at once; with a single-pair
  `control_timestep` the control index ends after the step that leaves the range.
- A triple whose record is not active at its index, or whose number lies outside the values of the record, is
  skipped; the step times of the other items still apply.
- The comparison is strict: a value equal to its minimum or its maximum stays in the range.
- The watched record must hold double-precision values. An active integer record stops the run with
  "Error detected for data item : <record>" (`db_dbl()` in `database.cc`).
- The records are read in `control_timestep_until_reached()` in `top.cc`, which calls `data_item_value()` in
  `bounda.cc` to read a watched value. The definitions are `CONTROL_TIMESTEP_UNTIL_DATA`,
  `CONTROL_TIMESTEP_UNTIL_MINIMUM` and `CONTROL_TIMESTEP_UNTIL_MAXIMUM` in `db_records.cc`
  (`db_records_initialize()`).

## Differences with the Professional version

No known differences.

## See also

- [control_timestep_until_minimum](control_timestep_until_minimum.md)
- [control_timestep_until_maximum](control_timestep_until_maximum.md)
- [control_timestep](control_timestep.md)
- [control_print_history](control_print_history.md)
- [bounda_time_until_data](bounda_time_until_data.md)

## History

- The record and its two companions follow the Professional: the step that leaves the range is the last step
  of the index, and the measurements with the Professional binary agree (2026-11-26).
