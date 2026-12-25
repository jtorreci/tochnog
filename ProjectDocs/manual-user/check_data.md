# check_data

Reports every data item whose required companion item is missing at the same index.

**Status:** complete

## Description

`check_data -yes` checks the input database once, at the start of the
calculation in `top()` (`top.cc`), before the time loop. For each record that
`db_records.cc` declares to need a companion record, it looks at every index
where the record is active and reports the index when the companion is not
active at that same index. The check only reports; it never stops the run.

The data part is validated separately when the input is read:
`input_check_required()` (`input.cc`) stops the run with an error for the same
missing pairs while `check_combination` is `-yes` (its default). `check_data`
is therefore useful with `check_combination -no`, or for the check at a control
index, see [control_check_data](control_check_data.md).

## Syntax

```
check_data -yes
```

`check_data` is an `INTEGER` record of length 1 without an index
(`db_records.cc`). Its single value is the switch; the default is `-no`
(`init_state.h`).

## Parameters

| Parameter | Meaning |
|---|---|
| `-yes` | Run the check once at the start of the calculation. |
| `-no` | Do nothing (the default). Only the exact value `-yes` enables the check. |

## Example

A complete elastic model with the combination check turned off and one record
whose companion is absent:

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
bounda_time_offset 9 0.1
control_timestep 0 1 1
check_combination -no
check_data -yes
end_data
```

The run reports `bounda_time_offset` at index 9, prints `check_data: 1 data
item(s) have a missing required item.` and still completes with exit status 0.

## Output

For each missing companion the run writes to standard output:

```
Warning: data item <item> (index <n>) requires <other> which is not specified.
```

and after the scan one of:

```
check_data: <n> data item(s) have a missing required item.
check_data: no missing required data items.
```

## Notes

- The pairs come from the `data_required` table in `db_records.cc`, for
  example `bounda_time_offset` requires `bounda_time`,
  `bounda_dof_cylindrical` requires `bounda_dof`,
  `group_materi_plasti_mohr_coul` requires `group_type`, and `target_item` and
  `target_value` require each other.
- For a record with a companion, index 0 through the highest index of that
  record is examined. A pair is reported when the record is active at an index
  and the companion is not active at the same index.
- Implementation: `check_data_integrity()` in `database.cc`. The lines are
  written with `tn::out()`, not through `pri()`, so `check_error -no` and
  `check_warning -no` do not hide them.
- The check runs once. A check at the start of each control index is
  [control_check_data](control_check_data.md).

## Differences with the Professional version

The GNU prints the `check_data:` summary line even when the database is
consistent; the Professional prints nothing in that case. See
[DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md) (`OUTPUT-TEXT`).

## See also

- [control_check_data](control_check_data.md)
- [check_used](check_used.md)
- [check_error](check_error.md)
- [check_warning](check_warning.md)
