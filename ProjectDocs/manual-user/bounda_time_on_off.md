# bounda_time_on_off

Uses the load of `bounda_time` only during one part of a repeating cycle.

**Status:** GNU extension

## Description

`bounda_time_on_off` switches the load of a time table on and off in a periodic pattern. The phase of the calculation time is

```text
phase = fmod( time_total, time_on + time_off )
```

The load acts while the phase is below `time_on`. Once the phase reaches `time_on` the record prescribes nothing at all in that step: the dofs it names are free and follow from the other conditions of the model. This gives a periodic series of load pulses, for example a load that acts during part of every cycle.

The record is read in `bounda()` in `bounda.cc`; its definition is `BOUNDA_TIME_ON_OFF` in `db_records.cc`. It belongs to the time table of the same boundary index and switches that table; it does not change the values in it.

## Syntax

```
bounda_time_on_off <index> <time_on> <time_off>
```

`index` is the boundary index of the `bounda_time` record that is switched. The combination check in `input_check_required()` (`input.cc`) stops the run when no `bounda_time` record exists at that index; `check_combination -no` switches that check off. A run with `time_on` not positive or `time_off` negative stops with `Error detected for data item : bounda_time_on_off` and the boundary index.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Boundary index of the `bounda_time` record whose load is switched. |
| `time_on` | Length of the active part of the cycle. Must be positive. |
| `time_off` | Length of the inactive part of the cycle. Must be zero or positive. |

The cycle length is `time_on + time_off`; the phase always starts at the beginning of the active part at time 0.

## Example

A bar with the load 1 over the whole table, switched on for 0.5 time units and off for 0.5. The steps are 0.25 long and the last step ends at time 1.0, inside an active window.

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
bounda_time 0 0.
bounda_dof 1 2 -velx
bounda_time 1 0. 1. 10. 1.
bounda_time_on_off 1 0.5 0.5
control_timestep 0 0.25 1.0
end_data
```

At 0.25 the phase is 0.25 and the load 1 acts; at 0.5 and 0.75 the phase is inside the off window and the node is free, so the bar relaxes; at 1.0 the phase is 0 again and the load acts for one more step. The `.dbs` file shows `node_dof  2  1 0.25 25 0 0 0 0 0`: velocity 1 and displacement 0.25.

## Notes

- The switch is applied inside the reading of a time table with more than one entry. With a single-value `bounda_time` record, or with no time record at all, the record has no effect: the constant value acts at every time.
- The window is applied to the SMC table of [bounda_time_smc](bounda_time_smc.md) as well as to a time-load table and to the load-only list of [bounda_time_increment](bounda_time_increment.md). It is not applied to [bounda_sine](bounda_sine.md), which has its own start and end time.
- The phase uses the total time of the calculation, `time_total`, not the step time.
- During the off window the record prescribes no value; it does not prescribe zero. A dof that another boundary record prescribes at the same node keeps that value.
- The load itself is not reduced: during the active window the full table value acts.

## Differences with the Professional version

No known differences. The record is not listed in the Professional manual and it has no row in the divergence table; no behaviour of the Professional binary was measured for it.

## See also

- [bounda_time_increment](bounda_time_increment.md)
- [bounda_time_offset](bounda_time_offset.md)
- [bounda_time_units](bounda_time_units.md)
- [bounda_time_factor](bounda_time_factor.md)
- [bounda_dof](bounda_dof.md)
