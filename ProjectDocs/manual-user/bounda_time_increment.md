# bounda_time_increment

Reads the values of `bounda_time` as a list of loads placed at a fixed time step.

**Status:** complete

## Description

With `bounda_time_increment` the entries of the `bounda_time` record with the same index are loads only; the record holds no time points. The times follow from the increment: the load of entry `k` is applied from `offset + k*increment`, where `offset` is the time of `bounda_time_offset` (0 when that record is absent).

The record is read in `bounda()` in `bounda.cc`; its definition is `BOUNDA_TIME_INCREMENT` in `db_records.cc`. A value of zero or less leaves the table in its ordinary form of time-load pairs.

## Syntax

```
bounda_time_increment <index> <increment>
```

`index` is the boundary index of the `bounda_time` record whose values are loads. The combination check in `input_check_required()` (`input.cc`) stops the run when no `bounda_time` record exists at that index; `check_combination -no` switches that check off.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Boundary index of the `bounda_time` record that holds loads only. |
| `increment` | Time distance between two successive loads. Positive values switch the load-only reading on; default 0. |

### How the load of a step is chosen

```text
k = floor( (time_total - offset) / increment + 1e-9 ), clamped to [0, number_of_values - 1]
load = bounda_time[k]
```

- `time_total` is the time at the end of the step.
- Before `offset` the record prescribes nothing: the dofs it names are free in that step and follow from the other conditions of the model.
- The last value is repeated for every later time.
- The small term `1e-9` absorbs the round-off of the division: a time that lies on a grid point gets that index and not the one below it.

## Example

A bar fixed at node 1, pulled at node 2 by a `bounda_time` record that holds three loads, one every 0.5 time units.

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
bounda_time 1 1. 2. 3.
bounda_time_increment 1 0.5
control_timestep 0 0.5 1.5
end_data
```

The steps end at the times 0.5, 1.0 and 1.5. At 0.5 the index is `k = 1` and the load 2; at 1.0 the index is 2 and the load 3; at 1.5 the index is clamped to 2 and the load stays 3. The `.dbs` file shows `node_dof  2  3 4 400 0 0 0 0 0`: velocity 3 at the end and a displacement of `2*0.5 + 3*0.5 + 3*0.5 = 4`. The first value of the record is used only for times below one increment, that is between 0 and 0.5 here.

## Notes

- A long list of loads can be kept in its own file and read with `include` inside the `bounda_time` record; see [include](include.md).
- The increment is read for every step and every iteration. A negative value, or zero, gives the ordinary reading of the table as time-load pairs, which needs at least two pairs (four values).
- Do not combine this record with [bounda_time_units](bounda_time_units.md). The units record scales the even entries of the table as times and the odd entries as loads; in a load-only list the loads also occupy the even positions and those are then scaled by `factor_time`.
- [bounda_time_factor](bounda_time_factor.md) multiplies every entry of a load-only list, because all entries are loads here.
- The offset of the time axis is [bounda_time_offset](bounda_time_offset.md); the periodic on/off window is [bounda_time_on_off](bounda_time_on_off.md).

## Differences with the Professional version

- A table that is all zero with `bounda_time_increment`: this program follows the manual and prescribes nothing on those dofs; the Professional prescribes -1.4 there (deliberate divergence decided by the project owner, row `K08` in [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md)).

## See also

- [bounda_time_offset](bounda_time_offset.md)
- [bounda_time_factor](bounda_time_factor.md)
- [bounda_time_units](bounda_time_units.md)
- [bounda_time_on_off](bounda_time_on_off.md)
- [bounda_dof](bounda_dof.md)
- [include](include.md)
