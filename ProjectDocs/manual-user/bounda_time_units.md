# bounda_time_units

Converts the units of the times and the loads of a `bounda_time` table.

**Status:** complete

## Description

`bounda_time_units` multiplies every time value of the `bounda_time` record with the same index by `factor_time` and every load value by `factor_length`. A table that was measured in other units can then be written as it is, and the conversion to the units of the model is given once.

For example, a record of base acceleration in centimetres and seconds used in a model in metres and hours is converted with `3600. 100.`.

The record is read in `bounda()` in `bounda.cc`; its definition is `BOUNDA_TIME_UNITS` in `db_records.cc`. It needs a `bounda_time` record at the same index.

## Syntax

```
bounda_time_units <index> <factor_time> <factor_length>
```

`index` is the boundary index of the `bounda_time` record to convert. The combination check in `input_check_required()` (`input.cc`) stops the run when no `bounda_time` record exists at that index; `check_combination -no` switches that check off.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Boundary index of the `bounda_time` record that is converted. |
| `factor_time` | Multiplier of the time values. Default 1. |
| `factor_length` | Multiplier of the load values. Default 1. |

With a table of time-load pairs the even entries are times and the odd entries are loads. With a single-value `bounda_time` the one value is at an even position and is multiplied by `factor_time`.

## Example

A table with the time-load pairs (0, 1) and (2, 3), read as 2 time units and 10 load units. The table becomes the pairs (0, 10) and (4, 30).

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
bounda_time 1 0. 1. 2. 3.
bounda_time_units 1 2. 10.
control_timestep 0 1. 4.
end_data
```

The four steps end at 1, 2, 3 and 4 and carry the loads 15, 20, 25 and 30. The `.dbs` file shows `node_dof  2  30 90 9000 0 0 0 0 0`: velocity 30 at the end and a displacement of `15 + 20 + 25 + 30 = 90`. The database keeps `bounda_time  1  0 1 2 3` and `bounda_time_units  1  2 10` as written; the conversion is applied to the copy of the table that `bounda()` builds, so it does not change the input records and is not applied twice.

## Notes

- The conversion is applied to the table copy that `bounda()` builds at each evaluation of the boundary, in every equilibrium iteration of the step.
- There is no range check on the factors. A zero or negative `factor_time` gives a table whose times no longer increase, and the run then stops when it reads the table with `Error detected for data item : bounda_time` and the boundary index; a zero `factor_length` zeroes the loads. A negative factor turns the entries negative.
- The record belongs to the `bounda_time` table. It has no effect on [bounda_time_smc](bounda_time_smc.md), `bounda_time_file` or [bounda_sine](bounda_sine.md). The units of an SMC file are set by `bounda_time_smc_units`.
- Do not combine the record with [bounda_time_increment](bounda_time_increment.md): in a load-only list the loads also sit at the even positions, and the even positions are scaled by `factor_time`. Scale such a list with [bounda_time_factor](bounda_time_factor.md).
- To scale only the loads and keep the times use [bounda_time_factor](bounda_time_factor.md).

## Differences with the Professional version

The Professional manual states that the record is only available for prescribed accelerations. This program applies the conversion to the `bounda_time` table of any dof of the boundary index. No row in the divergence table.

## See also

- [bounda_time_factor](bounda_time_factor.md)
- [bounda_time_increment](bounda_time_increment.md)
- [bounda_time_offset](bounda_time_offset.md)
- [bounda_time_smc](bounda_time_smc.md)
- [bounda_dof](bounda_dof.md)
