# check_used

Lists the data items that the input defined but the calculation never fetched.

**Status:** complete

## Description

`check_used -yes` calls `check_used_report()` (`database.cc`) at the end of a
normal run. It prints every external record that is present in the database at
some index and was never read (`db_read` stays 0) during the run, or one line
saying that every item was used. It helps to find orphaned input: a record for a
mechanism the model never triggers, or a left-over line from an older input
file.

The report depends on the final database print. With the default
`print_database_calculation -yes`, `exit_tn()` (`miscel.cc`) first writes
`<name>.dbs`, and `print_database()` reads every external record; that marks
every record as read before `check_used_report()` runs, so the report then
always says that all items were used. Set
[print_database_calculation](print_database_calculation.md) `-no` to keep the
database print out of the way and get a meaningful list.

## Syntax

```
check_used -yes
```

`check_used` is an `INTEGER` record of length 1 without an index
(`db_records.cc`). `top.cc` reads it with the default `-no` (`init_state.h`).

## Parameters

| Parameter | Meaning |
|---|---|
| `-yes` | Print the report at the end of the run. |
| `-no` | Do not print it (the default). Only the exact value `-yes` enables the report. |

## Example

A complete elastic model with the report enabled, the final database print
turned off and one user record (`groundflow_density`) that the model never
reads:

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
groundflow_density 1.
control_timestep 0 1 1
check_used -yes
print_database_calculation -no
end_data
```

After `CPU time` the run lists `groundflow_density` together with external
records that the calculation generated but never read back, then the count, and
exits with status 0.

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

- Implementation: `check_used_report()` in `database.cc`, called from
  `exit_tn()` in `miscel.cc` after the target checks and before the
  peak-memory report.
- The test is `external[idat]`, a record index present in the normal version,
  and `!db_read[idat]`. Because it only looks at these three conditions, the
  list can also contain external records that the program itself generated
  during the calculation and never read back (for example
  `element_intpnt_*`, `global_solver_error` and `number_steps`).
- `print_database()` (called from `exit_tn()` with the default
  `print_database_calculation -yes`) reads every external record and marks it
  as read, so the report then has nothing to list. That is why the example sets
  `print_database_calculation -no`.
- The lines are written with `tn::out()`, not through `pri()`, so
  `check_error -no` and `check_warning -no` do not hide them.
- A failed target check stops the run before the report.

## Differences with the Professional version

None known.

## See also

- [check_data](check_data.md)
- [check_target](check_target.md)
- [check_memory](check_memory.md)
- [print_database_calculation](print_database_calculation.md)
