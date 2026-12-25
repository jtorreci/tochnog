# check_memory

Prints the peak memory usage of the process at the end of a normal run.

**Status:** complete

## Description

`check_memory -yes` prints one line with the peak resident memory of the
process, in GB, at the end of a normal run. The line is written in `exit_tn()`
(`miscel.cc`) after the final `CPU time` line and after the target and
[check_used](check_used.md) reports. It helps to see how much memory a mesh and
its solver data needed.

## Syntax

```
check_memory -yes
```

`check_memory` is an `INTEGER` record of length 1 without an index
(`db_records.cc`). `top.cc` reads it with the default `-no` (`init_state.h`).

## Parameters

| Parameter | Meaning |
|---|---|
| `-yes` | Print the peak-memory line at the end of the run. |
| `-no` | Do not print it (the default). Only the exact value `-yes` enables the report. |

## Example

A complete elastic model with the peak-memory report enabled:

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
check_memory -yes
end_data
```

After the `CPU time` line the run prints a line such as `Peak memory usage:
0.00927734 GB.` and exits with status 0.

## Output

```
Peak memory usage: <value> GB.
```

## Notes

- Measured in `exit_tn()` (`miscel.cc`) with `getrusage( RUSAGE_SELF, &ru )`:
  the value is `ru_maxrss / 1048576`. On Linux `ru_maxrss` is in kilobytes, so
  the printed number is the peak resident set size in GiB. If `getrusage` fails,
  nothing is printed.
- The line is written directly with `tn::out()`, not through `pri()`, so
  `check_error -no` and `check_warning -no` do not affect it.
- `check_memory -yes` and [check_memory_usage](check_memory_usage.md) `-yes`
  share this block: either switch prints the line and stores the value in the
  database record `check_memory_usage_result` (index 0). The store happens
  after the final `<name>.dbs` print in `exit_tn()`, so the value does not
  appear in the database file.
- The block is reached only at the end of a normal run; an error stop or a
  failed target check ends the run earlier and prints no memory line.

## Differences with the Professional version

None known.

## See also

- [check_memory_usage](check_memory_usage.md)
- [check_used](check_used.md)
