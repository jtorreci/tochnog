# check_used

Reports the data items that were defined in the data file but never read during the calculation.

**Status:** complete

## Description

`check_used -yes` reports the data items that were defined in the data file
but were never read during the calculation. It helps to find orphaned data:
a record that belongs to a mechanism the model never activates, or a
leftover entry from an older input file. At the end of the run the list of
unused data items is printed, or a line saying that every item was used.

## Syntax

```
check_used -yes
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `-yes` | Enable the report at the end of the run. |
| `-no` | Disable the report (default). |

## Example

A complete elastic model with the report enabled:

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
check_used -yes
end_data
```

Every record of this input is read by the calculation, so the output ends
with `Check_used: all data items from data file were used.`

## Output

When unused items exist:

```

Check_used: data items defined in data file but not used:
  <item_name>
  ...
Check_used: <n> data items not used.
```

When every item was used:

```

Check_used: all data items from data file were used.
```

## Notes

- An item is reported when it was read from the data file, has at least one
  index in the database, and was never read (fetched) by the calculation.
- The report runs at the end of a normal run, after the `target_item` /
  `target_value` check and before the `check_memory` report.
- The report is written directly to the standard output, not through `pri()`;
  `check_warning -no` and `check_error -no` do not affect it.

## Differences with the Professional version

No known differences.

## See also

- [check_data](check_data.md)
- [check_target](check_target.md)
- [check_memory](check_memory.md)
