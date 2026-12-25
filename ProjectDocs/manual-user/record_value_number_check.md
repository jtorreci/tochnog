# record_value_number_check

The rule that the value number of a record named by another record must lie inside the named record.

**Status:** complete

## Description

Some records name another record by its name and index and select one value inside it by a value number.
Value number 0 is the first value of the named record.

The value number must lie inside the named record: from 0 to the number of values of the record minus 1. Any
other number stops the run. The message is printed by `db_error()` in `database.cc`:

```
Error detected for data item : post_integrate
Error detected for record : 0
```

The same bound is checked for a negative value number, which is a dof label such as `-velx`. The program
translates the label to the position of the dof in `dof_label`; when the named record has one value per primary
unknown and `derivatives` is active, the position is divided by the number of values per unknown.

For `change_dataitem` the record must also hold at least 4 values: the data item name, its index, one or more
value numbers and the operator (`-use` or `-add`). A shorter record stops with the same error. Every value
number between the index and the operator is checked.

## Syntax

```
post_integrate             index  data_item_name data_item_index number
post_error_item            index  data_item_name data_item_index number
change_dataitem            index  data_item_name data_item_index number ... -use|-add
control_repeat_save        index  data_item_name data_item_index number ...
control_repeat_until_item  index  start criterium data_item_name data_item_index number
target_item                index  data_item_name data_item_index number
```

The records are INTEGER records; `control_repeat_save`, `change_dataitem` and `post_node` are of variable
length. See `db_records_initialize()` in `db_records.cc`.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Index of the record. |
| `data_item_name` | Negative record name of the named record. |
| `data_item_index` | Index of the named record. |
| `number` | Value number inside the named record, or a negative dof label. It must lie inside the named record. |
| `operat` | For `change_dataitem`: `-use` overwrites the values, `-add` adds the time-table value times the step size. |

## Example

```tochnog
(
post_integrate reads value number 0 of node 2. The node record holds
the two coordinates 1 and 0; value number 0, the x coordinate, is
inside the record.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
element_group 1 0
group_type 0 -materi
group_materi_elasti_young 0 100.
group_materi_elasti_poisson 0 0.
group_materi_memory 0 -total_linear
bounda_dof 10 -ra 1 3 -ra -velx
bounda_time 10 0.
bounda_dof 11 1 -vely
bounda_time 11 0.
bounda_force 12 -ra 2 4 -ra -velx
bounda_time 12 5.
post_integrate 0 -node 2 0
control_timestep 10 1. 1.
end_data
```

The run exits normally and accumulates the value in `post_integrate_result`. With
`post_integrate 0 -node 2 2` the same input stops with `Error detected for data item : post_integrate`
because the `node` record of node 2 has two values.

## Notes

- The check is made in the routine that reads the named record: `post_integrate()` in `post.cc`,
  `error()` in `error.cc`, `data()` in `data.cc`, `control_repeat_save_data()` and `repeat()` in
  `repeat.cc`, and the target check in `exit_tn()` in `miscel.cc` for `target_item`.
- `control_repeat_save` takes sets of three values: name, index and value number.
- All the other named routines require a DOUBLE PRECISION record: an INTEGER data item is refused with the type
  check of [data_item_type_check](data_item_type_check.md) before the value number is read. `target_item` accepts
  INTEGER as well as DOUBLE_PRECISION records; `exit_tn()` in `miscel.cc` compares the integer value in the same
  way.

## Differences with the Professional version

No known differences.

## See also

- [data_item_type_check](data_item_type_check.md)
- [control_repeat_save](control_repeat_save.md)

## History

- A value number equal to the number of values of the named record was accepted before `C209 T5`
  (2026-12-21): in `post_integrate`, `post_error_item` and `control_repeat_until_item` it read an undefined
  value, and in `change_dataitem` it changed nothing. It is now an input error. Valid input gives the same
  results as before.
- A `change_dataitem` record shorter than 4 values was accepted before and read past its end (`C217`); it is
  now an input error.
