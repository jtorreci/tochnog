# control_data_activate

Deletes every record of the listed data items at a control index.

**Status:** complete

## Description

`control_data_activate <index> <data_item_0> <data_item_1> ... -no` removes the
data items named in the record from the calculation: at the control index
`index` every active record of each listed data item is deleted from the
database, so from that step on the solvers and the other routines find no
record of it. This is how a load family such as `bounda_force` or
`force_gravity`, a boundary condition family or a group record is switched off
at a stage of a calculation.

The record is read in `data()` (`data.cc`), which runs at the start of every
step. The names come first and the switch is the last value of the record; for
each name the switch `-no` deletes all indices of that item. The switch `-yes`
does nothing, because the records read from the input are active by default.
The deletion is permanent: a later `-yes` cannot bring a deleted record back.

## Syntax

```
control_data_activate <index> <data_item_0> <data_item_1> ... <-yes|-no>
```

A variable-length `INTEGER` record (`db_records.cc`: data length
`DATA_ITEM_SIZE`, variable length) with the data class `CONTROL`. The index is
the control index; the last value is the switch.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Control index at which the items are switched. |
| `data_item_0 ...` | One or more data item names, for example `-bounda_force` or `-force_gravity`. A value that is not a data item name (zero or positive) stops the run with a database error. |
| `-no` | Delete all records of the listed items. |
| `-yes` | Do nothing; the records stay active (the state they have from the input). |

## Example

A single `-quad4` block held in y, fixed on its left edge, is pulled to the
right by a `bounda_force` of 10 on the two right nodes during the first control
index. At control index 1 the name `-bounda_force` is deleted, and the
unloaded block returns to its initial state:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 1 1
node 4 0 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.
geometry_line 1 0. 0. 0. 1. 1.e-5
bounda_dof 0 -geometry_line 1 -velx
bounda_dof 1 -geometry_line 1 -vely
bounda_time 0 0. 0. 100. 0.
bounda_time 1 0. 0. 100. 0.
bounda_force 2 2 -velx
bounda_time 2 0. 10. 100. 10.
bounda_force 3 3 -velx
bounda_time 3 0. 10. 100. 10.
control_timestep 0 0.1 0.1
control_data_activate 1 -bounda_force -no
control_timestep 1 0.1 0.1
target_item 1 -node_dof 2 -disx
target_value 1 0. 1.e-6
end_data
```

The target reports `disx` 0 at node 2 at the end of control index 1: the block
was stretched during index 0 and the deletion of `bounda_force` leaves it
unloaded, so its stress and displacement relax to zero. With the force still
present the block would stay stretched.

## Notes

- All indices of a listed item are deleted, not only the index of the record
  or of the control step.
- The record runs at the start of every step of its control index; repeated
  deletions of already deleted records have no further effect.
- More than one item name may be listed in the same record; the switch is
  always the last value.
- If the deleted item is needed by a later record of the same input, that
  record is simply not found: no error is raised by the deletion itself.

## Differences with the Professional version

The implementation comments in `data.cc` identify a Professional difference: GNU deletion is destructive, so a later `-yes` is a no-op and cannot restore deleted records. This difference is not yet listed in [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [control_timestep](control_timestep.md)
- [control_data_copy](control_data_copy.md)
- [control_data_arithmetic](control_data_arithmetic.md)
