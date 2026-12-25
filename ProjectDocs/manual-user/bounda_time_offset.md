# bounda_time_offset

Sets the time at which the load-only series of `bounda_time_increment` starts.

**Status:** complete

## Description

`bounda_time_offset` shifts the time axis of a load-only `bounda_time` table. It belongs to [bounda_time_increment](bounda_time_increment.md): the loads of the `bounda_time` record with the same index are placed at `offset + k*increment`, so the first load acts from the time `offset` and not from time 0.

This is the usual way to put a measured record, such as a base acceleration or a load history given as a plain list, at a later moment of the calculation.

The record is read in `bounda()` in `bounda.cc`; its definition is `BOUNDA_TIME_OFFSET` in `db_records.cc`. Without `bounda_time_increment` at the same index the record has no effect: the times of an ordinary time-load table are taken from the table itself.

## Syntax

```
bounda_time_offset <index> <offset>
```

`index` is the boundary index of the `bounda_time` record whose time axis is shifted. The combination check in `input_check_required()` (`input.cc`) stops the run when no `bounda_time` record exists at that index; `check_combination -no` switches that check off.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Boundary index of the `bounda_time` record that holds loads only. |
| `offset` | Time of the first load. Default 0. |

### How the load of a step is chosen

```text
k    = floor( (time_total - offset) / increment + 1e-9 ), clamped to [0, number_of_values - 1]
load = bounda_time[k]
```

For `time_total` below `offset` the record prescribes nothing and the dofs it names are free in that step. Negative offsets are accepted; the index is clamped to the list of values as in [bounda_time_increment](bounda_time_increment.md).

## Example

The three loads 1, 2 and 3 of a bar, one every 0.5 time units, starting at time 0.5. The steps are 0.25 long.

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
bounda_time_offset 1 0.5
control_timestep 0 0.25 1.5
end_data
```

The six steps end at 0.25, 0.5, 0.75, 1.0, 1.25 and 1.5. The first step is below the offset and prescribes nothing; the other five carry the loads 1, 1, 2, 2 and 3. The `.dbs` file shows `node_dof  2  3 2.25 225 0 0 0 0 0`: velocity 3 at the end and a displacement of `(1+1+2+2+3)*0.25 = 2.25`.

## Notes

- The offset is used with the load-only reading of `bounda_time` only. With a time-load table, or with [bounda_time_smc](bounda_time_smc.md), it is ignored: the base excitation of an SMC file is shifted with `bounda_time_smc_offset` instead.
- The record is not added to the time points of a table: it does not move a time-load diagram along the time axis.
- To shift the loads of a table without changing the times use [bounda_time_factor](bounda_time_factor.md).

## Differences with the Professional version

The Professional manual describes `bounda_time_offset` as a value added to the time points of the `bounda_time` record. This program reads the offset as the start time of the load-only series of `bounda_time_increment`; an ordinary time-load table keeps its own times. No row in the divergence table.

## See also

- [bounda_time_increment](bounda_time_increment.md)
- [bounda_time_factor](bounda_time_factor.md)
- [bounda_time_units](bounda_time_units.md)
- [bounda_time_on_off](bounda_time_on_off.md)
- [bounda_time_smc](bounda_time_smc.md)
