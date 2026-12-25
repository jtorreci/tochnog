# bounda_time_factor

Scales the loads of one `bounda_time` table by a constant factor.

**Status:** complete

## Description

`bounda_time_factor` multiplies the load values of the `bounda_time` record with the same index by one number. The time values of the table stay as written. This is useful when a time-load table comes from another source and its loads are expressed in another unit or as a fraction of a reference value: the table is kept unchanged and the scale is given once.

To scale the times and the loads together use [bounda_time_units](bounda_time_units.md). To read the table values as a list of loads without time points use [bounda_time_increment](bounda_time_increment.md).

The record is read in `bounda()` in `bounda.cc`; its definition is `BOUNDA_TIME_FACTOR` in `db_records.cc`. It has one value per boundary index and needs a `bounda_time` record at that index.

## Syntax

```
bounda_time_factor <index> <factor>
```

`index` is the boundary index of the `bounda_time` record to scale. The combination check in `input_check_required()` (`input.cc`) stops the run when no `bounda_time` record exists at that index:

```
Error in data part
Data item : bounda_time_factor
can only be used in combination with : bounda_time
```

`check_combination -no` in the data part switches that check off.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Boundary index of the `bounda_time` record that is scaled. |
| `factor` | Multiplier of every load value of that table. Default 1, which leaves the table unchanged. |

## Example

A bar of length 1, fixed at node 1, pulled at node 2 with the velocity 0.5 of the table. With the factor 2 the prescribed velocity is 1.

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
bounda_time 1 0. 0.5 1. 0.5
bounda_time_factor 1 2.
control_timestep 0 0.5 1.
end_data
```

In the `.dbs` file the record of node 2 is `node_dof  2  1 1 100 0 0 0 0 0`: velocity 1 in x (the table load 0.5 times 2) and displacement 1 after one unit of time. The database keeps `bounda_time  1  0 0.5 1 0.5` and `bounda_time_factor  1  2` as they were written: the scaling acts on the table copy that `bounda()` builds for each evaluation, so the stored input records are not changed and the factor is not applied twice.

## Notes

- Only the loads are scaled, that is the entries at the odd positions of a time-load table. With a single-value `bounda_time` the one value is scaled.
- The table is copied and scaled each time `bounda()` evaluates the boundary, in every equilibrium iteration of the step.
- The record belongs to the `bounda_time` table. It has no effect on [bounda_time_smc](bounda_time_smc.md), `bounda_time_file` or [bounda_sine](bounda_sine.md), which build the load in their own way.

## Differences with the Professional version

No known differences.

## See also

- [bounda_time_units](bounda_time_units.md)
- [bounda_time_increment](bounda_time_increment.md)
- [bounda_time_offset](bounda_time_offset.md)
- [bounda_factor](bounda_factor.md)
- [bounda_dof](bounda_dof.md)
