# control_repeat_save

Saves the current value of selected data items each time a `control_repeat` loop jumps back to its start index.

**Status:** complete

## Description

`control_repeat_save` names the data items whose value is stored every time the `control_repeat` record of the same control index repeats. One jump back stores one index of the result record `repeat_save_result`, with the values of all named items at the moment of the jump.

Use it to collect one or a few scalar values per realization of a repeated calculation, for example the current time or a value of a `post_point`, and to post-process the collected values inside Tochnog with
[control_repeat_save_calculate](control_repeat_save_calculate.md) or outside Tochnog from the `.dbs` dump.

The record is read by `control_repeat_save_data()` in `repeat.cc`, which `repeat()` calls before it jumps back to the start control index. The index of the record must be the index of the `control_repeat` record.

## Syntax

```
control_repeat_save index data_item_name_0 data_item_index_0 data_item_number_0 ...
```

`index` is the control index of the `control_repeat` record. One triplet follows per data item, as many as needed.

`control_repeat_save` is an INTEGER record of variable length, as `db_records_initialize()` in `db_records.cc` defines it.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Control index. It must be the index of the `control_repeat` record. |
| `data_item_name_0 ...` | Name of a data item to save, with its leading minus sign, for example `-post_point_dof` or `-time_current`. The named item must be a DOUBLE PRECISION record. |
| `data_item_index_0 ...` | Index of the named data item, that is the record index that is read. |
| `data_item_number_0 ...` | Value number inside the named data item, counted from 0. A negative dof label, for example `-disy` or `-veliy`, selects the value of that dof. |

## Example

```tochnog
(
Repeat the first control index three times and save the current time
and the vertical velocity of a point at every jump back.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_elasti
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
geometry_line 1 0 0 1 0 0.01
geometry_line 2 0 0 0 1 0.01
geometry_line 3 0 1 1 1 0.01
bounda_dof 0 -geometry_line 1 -vely
bounda_dof 1 -geometry_line 2 -velx
bounda_dof 2 -geometry_line 3 -vely
bounda_time 2 0 0 1 0.02
post_point 0 0.5 0.5
control_timestep 10 0.05 0.05
control_repeat 20 3 10
control_repeat_save 20 -post_point_dof 0 -vely -time_current 0 0
target_item 1 -repeat_save_result 2 0
target_value 1 0.0015 1.e-9
check_combination -no
end_data
```

After the three jumps the database holds `repeat_save_result` at indices 0, 1 and 2; the target checks the vertical velocity of the third jump, 0.0015.

## Output

Every jump back writes the next index of `repeat_save_result` (DOUBLE PRECISION, variable length; see `db_records_initialize()` in `db_records.cc`): index 0 for the first jump, index 1 for the second, and so on. The values of one index are stored in the order of the triplets. Read them with `target_item` or from the `.dbs` dump.

## Notes

- A triplet whose record or index is not active is an input error.
- A value number outside the named record is an input error.
- The named item must be a DOUBLE PRECISION record; an INTEGER record is an input error.
- Without a `control_repeat` record at the index the saved values are never written.

## Differences with the Professional version

- A triplet that names an INTEGER record stops with the input error `Error: a DOUBLE PRECISION data item is required here, not the INTEGER item`. Id: `C54-TYPE`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [control_repeat_save_calculate](control_repeat_save_calculate.md)
