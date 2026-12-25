# control_data_arithmetic

Changes a double-precision data item arithmetically at the start of each step of a control index.

**Status:** complete

## Description

`control_data_arithmetic` selects a double-precision data item, one or more
record indices, one value position and an operation. The companion record
`control_data_arithmetic_double` at the same index gives the scalar operand.
The change is made in `data()` at the start of every step of the control index:
the data item is changed before the element assembly of that step, so the
current step already uses the new value.

With `-all` the operation applies to every value of each selected record;
otherwise it applies to one zero-based value position, or to a dof-labelled
slot of a dof-based record. A `-ra ... -ra` item selects several record
indices. Only active records are changed.

This record is useful for staged changes of a group property or another
double-precision item while the calculation runs. Integer-typed records cannot
be changed with it; use `control_data_put` with its `control_data_put_integer`
companion for those. A
division by a value whose magnitude is below `1.e-20` (`TINY` in `tochnog.h`)
is rejected when the record is applied.

## Syntax

```
control_data_arithmetic <index> <data_item> <item_index|-ra ... -ra> <-all|number|dof_label> <-plus|-minus|-multiply|-divide>
control_data_arithmetic_double <index> <value>
```

`control_data_arithmetic` is an `INTEGER` control record with data length
`DATA_ITEM_SIZE`, fixed length 0 and data class `CONTROL`, indexed by the
control index (`db_records.cc`). `control_data_arithmetic_double` is a
`DOUBLE_PRECISION` control record of length 1 at the same index. Its metadata
requires the main record at the same index; `data()` reads it with `db_get()`,
so a missing companion also stops the run when the index is reached.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Control index, the same index as the `control_timestep` record whose steps are changed. |
| `data_item` | Data item name with leading minus, for example `-group_materi_elasti_young`. It must be a double-precision item; a non-negative token or an integer-typed item is rejected. |
| `item_index` | One record index, or a `-ra ... -ra` list or range of record indices. Inactive indices are skipped. |
| `number` | Zero-based value position in the record. `-all` applies the operation to every value. A negative dof label such as `-temp` selects the slot of a dof-based record. |
| `operation` | `-plus`, `-minus`, `-multiply` or `-divide`. |
| `value` | The `control_data_arithmetic_double` operand at the same index. For `-divide`, its magnitude must be at least `1.e-20`. |

There is no default for the operation, the operand or the companion record; a
main record without its companion stops when the control index runs.

## Example

A single `-quad4` block with Young's modulus 1000. Control index 1 multiplies
the value by 2.0 before its step; control index 2 adds 500 to all values of the
record before its step. The target reports the final Young's modulus 2500:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_velocity_integrated
materi_stress
end_initia

bounda_time  0  0 0 100 0
bounda_unknown  0  -ra 1 2 -ra -vely
control_data_arithmetic  1  -group_materi_elasti_young 0 0 -multiply
control_data_arithmetic  2  -group_materi_elasti_young 0 -all -plus
control_data_arithmetic_double  1  2
control_data_arithmetic_double  2  500
control_timestep  0  0.1 0.1
control_timestep  1  0.1 0.1
control_timestep  2  0.1 0.1
element  1  -quad4 1 2 3 4
element_group  1  0
group_materi_density  0  1
group_materi_elasti_poisson  0  0
group_materi_elasti_young  0  1000
group_materi_memory  0  -updated_without_rotation
group_type  0  -materi
node  1  0 0
node  2  1 0
node  3  1 1
node  4  0 1
options_convection   -no
options_inertia   -no
options_mesh   -fixed_in_space -fixed_in_space
options_processors   1
options_stabilization   -static
target_item  1  -group_materi_elasti_young 0 0
target_value  1  2500 0.001
node_dof  1  0 0 0 0 0 0 0 0 0 0
node_dof  2  0 0 0 0 0 0 0 0 0 0
node_dof  3  0 0 0 0 0 0 0 0 0 0
node_dof  4  0 0 0 0 0 0 0 0 0 0
end_data
```

## Notes

- Implementation: `db_records_initialize()` in `db_records.cc` registers the
  record pair, `data()` in `data.cc` applies the operation, and `step_start()`
  in `top.cc` calls `data()` at the start of every step, before assembly.
  `range_expand()` in `range.cc` expands an item-index range.
- `input_check_required()` in `input.cc` rejects a
  `control_data_arithmetic_double` record without its main record at the same
  index when `check_combination` is `-yes` (the default); `check_combination -no`
  suppresses this metadata check. The missing companion still stops when `data()`
  tries to read it at the control index.
- With `-all`, an operation word other than the four listed ones performs no
  arithmetic and writes the unchanged values back; for a single value target an
  unknown operation stops with a database error.
- A missing or wrong value position stops with a database error on the
  `control_data_arithmetic` record.

## Differences with the Professional version

None known.

## See also

- [control_data_copy](control_data_copy.md)
- [control_data_copy_index](control_data_copy_index.md)
- [control_data_activate](control_data_activate.md)
- [ranges](ranges.md)
