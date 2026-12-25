# control_check_data

Runs the missing-companion database check at the start of one control index.

**Status:** complete

## Description

`control_check_data <index> -yes` runs the same database check as
[check_data](check_data.md) at the start of control index `<index>`. In the
control-index loop of `top()` (`top.cc`) the record is read right after
`input_control_input()` has read the optional `<index>.dat` file for that
index and before the index is executed. The check reports active records whose
required companion is absent at the same index, and it never stops the run.

The record is useful for data that arrives through
[control_input](control_input.md): `input_check_required()` in `input.cc`
validates the main data part only, not data read later for a control index.

## Syntax

```
control_check_data <index> -yes
```

`control_check_data` is an `INTEGER` control record of length 1 with data class
`CONTROL` (`db_records.cc`). Its index is the control index. `top.cc` reads the
record at the running index with
`db_get_if_exists( CONTROL_CHECK_DATA, icontrol, ... )`; an index without the
record is treated as `-no`.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Control index at whose start the check runs. |
| `-yes` | Run the check at that index. |
| `-no` | Skip the check (the default at every index without the record; any value other than `-yes` skips it). |

## Example

A complete elastic model with the check enabled at control index 0:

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
control_check_data 0 -yes
end_data
```

The run prints one `check_data: no missing required data items.` line when
index 0 starts and completes with exit status 0.

## Output

The messages are those of [check_data](check_data.md):

```
Warning: data item <item> (index <n>) requires <other> which is not specified.
```

for each missing companion, and one summary line:

```
check_data: <n> data item(s) have a missing required item.
check_data: no missing required data items.
```

## Notes

- Implementation: the control-index loop of `top()` (`top.cc`) calls
  `check_data_integrity()` (`database.cc`) when the value at the running index
  is `-yes`. The check runs once per index, after `input_control_input()` and
  before `control_element_group_apply()`.
- The lines are written with `tn::out()`, not through `pri()`, so
  `check_error -no` and `check_warning -no` do not hide them.
- The input combination check `input_check_required()` (`input.cc`) is not
  repeated for records read by `control_input`.

## Differences with the Professional version

The GNU prints the `check_data:` summary line at each check, also when the
database is consistent; the Professional prints nothing in that case. See
[DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md) (`OUTPUT-TEXT`).

## See also

- [check_data](check_data.md)
- [control_input](control_input.md)
- [check_used](check_used.md)
