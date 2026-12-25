# check_target

Decides whether an unmet `target_item` / `target_value` pair stops the run or only writes a note.

**Status:** complete

## Description

`check_target` controls how the `target_item` / `target_value` pairs are handled
at the end of a calculation. At the end of a normal run, `exit_tn()`
(`miscel.cc`) visits every index where both `target_item` and `target_value` are
active. It reads the named data item at the given index and member (or value
number) and compares the value with the wanted value plus and minus the
tolerance. With `-yes` (the default) an unmet target writes an error entry to
`tn.log` and stops the run with exit status 1. With `-no` (or any value other
than `-yes`) the unmet target is written as a note in `tn.log` and the run
continues.

The target loop runs after the normal end-of-run database and GiD output
(`print_database()` and `print_gid()`), and before the
[check_used](check_used.md) and peak-memory reports. A failed target check exits
with status 1 but writes no error GiD files: the normal `<name>.dbs` and
`<name>.flavia.*` files are already written and are kept.

`check_target -no` does not rescue every problem. When the referenced data item
at the referenced index is not active in the database, the run still writes
`Error in calculation with data file <file>.` to `tn.log` and exits with status
1; an invalid member or value number raises a `target_item` data error. Both
happen whatever the switch says.

## Syntax

```
check_target -no
```

`check_target` is an `INTEGER` record of length 1 without an index
(`db_records.cc`); the default is `-yes` (`init_state.h`).

The checked pairs are given by two records, both indexed by the same target
index:

```
target_item <index> <data_item> <item_index> <member>
target_value <index> <value> <tolerance>
```

## Parameters

| Parameter | Meaning |
|---|---|
| `-yes` | An unmet target writes an error to `tn.log` and stops the run with exit status 1 (the default). |
| `-no` | An unmet target writes a note to `tn.log` and the run continues. Any value other than `-yes` takes this path. |
| `target_item` | `INTEGER` record of length 3: `<data_item>` is a record name written with a minus sign, `<item_index>` is the index in that record, and `<member>` is either a dof name written with a minus sign or a non-negative value number. |
| `target_value` | `DOUBLE_PRECISION` record of length 2: `<value>` is the wanted value and `<tolerance>` the allowed deviation; the value must lie within `value - tolerance` and `value + tolerance`, both included. |

`target_item` and `target_value` declare each other in `data_required`
(`db_records.cc`), and only indices where both are active are checked.

## Example

A complete elastic model whose target is deliberately not met, with the stop
switched off:

```tochnog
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
group_type 0 -materi
group_materi_elasti_young 0 1
group_materi_elasti_poisson 0 0
group_materi_memory 0 -total_linear
bounda_dof 0 1 -velx
bounda_dof 1 3 -velx
bounda_dof 2 1 -vely
bounda_dof 3 2 -vely
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0
bounda_time 2 0 0 1 0
bounda_time 3 0 0 1 0
control_timestep 0 1 1
check_target -no
target_item 0 -node_dof 4 -disx
target_value 0 100. 1.e-6
end_data
```

The model carries no load, so `disx` of node 4 is far from 100. The run still
completes with `CPU time` and exit status 0, and `tn.log` contains the note
shown below.

## Output

With `-no`, an unmet target appends to `tn.log`:

```
Note in calculation with data file <file>.
Target value (check_target -no) not met for: <item> index <index> (wanted <value>).
```

With `-yes` the same situation writes to `tn.log`:

```
Error in calculation with data file <file>.
Target value for: data item <item> with index <index> for <member> is <value>.
The actual value is <actual>.
```

and stops the run with exit status 1. When `<member>` is a non-negative value
number the second line reads `... with index <index> and value number <number>
is <value>.` instead. When the referenced data item at that index is not active,
`tn.log` gets only the `Error in calculation with data file <file>.` line and
the run stops, with either switch setting.

## Notes

- Implementation: the target loop in `exit_tn()` (`miscel.cc`); `top.cc` reads
  the switch into `check_target`, default `-yes` (`init_state.h`).
- Integer data items are compared with `>=` and `<=`. Double-precision items
  are compared so that a NaN is never inside the tolerance band and therefore
  never meets its target.
- The target check runs after `print_database()` and `print_gid()` in
  `exit_tn()` and before the `check_used` and peak-memory reports, so a failure
  prevents those two reports. It writes no error GiD files, see
  [error_exit_output](error_exit_output.md).
- A target pair with only one of the two records is reported by
  [check_data](check_data.md), and with the default `check_combination -yes` it
  is already an input error raised by `input_check_required()` (`input.cc`).

## Differences with the Professional version

[TARGET](../DIVERGENCES-PROFESSIONAL.md) records that GNU Tochnog accepts `target_*` records with GNU dof names and uses them for the exit status, whereas the Professional rejects those GNU dof names.

## See also

- [check_used](check_used.md)
- [check_memory](check_memory.md)
- [check_data](check_data.md)
- [check_error](check_error.md)
- [error_exit_output](error_exit_output.md)
