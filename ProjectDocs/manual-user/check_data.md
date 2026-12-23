# check_data

Verifies the database: reports every data item whose required companion item is missing at the same index.

**Status:** complete

## Description

`check_data -yes` verifies the integrity of the database: for every data
item defined in the data file that requires a companion item, the check
reports each active index at which the companion item is not active at the
same index.

The check is complementary to the input validation, which already refuses
invalid combinations (`check_combination`); `check_data` only reports the
missing companions and never stops the run. It runs once at the start of the
calculation; `control_check_data <index> -yes` runs the same check at the
start of a control index (see [control_check_data](control_check_data.md)).

## Syntax

```
check_data -yes
```

## Parameters

| Parameter | Meaning |
|---|---|
| `-yes` | Enable the database-integrity check. |
| `-no` | Disable the check (default). |

## Example

A complete elastic model with the integrity check enabled:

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
check_data -yes
end_data
```

The run completes and prints `check_data: no missing required data items.`

## Output

For each missing companion the run prints, at the standard output:

```
Warning: data item <item> (index <n>) requires <other> which is not specified.
```

and at the end one of:

```
check_data: <n> data item(s) have a missing required item.
check_data: no missing required data items.
```

## Notes

- Only items whose definition names a required companion item are checked.
  Examples of such pairs: `bounda_time_offset` requires `bounda_time`,
  `target_item` requires `target_value`, `bounda_dof_cylindrical` requires
  `bounda_dof`, and `group_materi_plasti_mohr_coul` requires `group_type`.
- The warnings and the summary are written directly to the standard output,
  not through `pri()`; `check_warning -no` does not hide them.

## Differences with the Professional version

The GNU prints the result line (`check_data: ...`) even when the database is
consistent; the Professional is silent when the database is consistent
(`OUTPUT-TEXT`).

## See also

- [control_check_data](control_check_data.md)
- [check_used](check_used.md)
- [check_error](check_error.md)
- [check_warning](check_warning.md)
