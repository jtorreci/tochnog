# check_memory_usage

Enables the peak-memory report and writes its value to the record `check_memory_usage_result`.

**Status:** partial: the result is stored after the final database output, so it does not appear in `<name>.dbs` and nothing reads it.

## Description

`check_memory_usage -yes` enables the same peak-memory block in `exit_tn()`
(`miscel.cc`) as [check_memory](check_memory.md): it prints `Peak memory usage:
<value> GB.` to standard output (after the `CPU time` line) and puts the value
into the database record `check_memory_usage_result` at index 0 with `db_put()`.
The store happens after the final `<name>.dbs` print in `exit_tn()` and the
record has no reader, so the printed line is the observable result; see Notes.

## Syntax

```
check_memory_usage -yes
```

`check_memory_usage` is an `INTEGER` record of length 1 without an index
(`db_records.cc`). `top.cc` reads it with the default `-no` (`init_state.h`).

## Parameters

| Parameter | Meaning |
|---|---|
| `-yes` | Print the peak-memory line and store the value in `check_memory_usage_result`. |
| `-no` | Do nothing (the default). Only the exact value `-yes` enables the block. |

## Example

A complete elastic model with the peak-memory record enabled:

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
check_memory_usage -yes
end_data
```

The run prints a line such as `Peak memory usage: 0.00904083 GB.` after the
`CPU time` line and exits with status 0. The `<name>.dbs` file does not contain
`check_memory_usage_result`.

## Output

- The line `Peak memory usage: <value> GB.` on standard output.
- The record `check_memory_usage_result` is `DOUBLE_PRECISION`, length 1, no
  index (`db_records.cc`). `exit_tn()` puts the value at index 0 after the
  final database print, so no output file contains it.

## Notes

- The block is in `exit_tn()` in `miscel.cc`: `getrusage( RUSAGE_SELF, &ru )`
  and `ru_maxrss / 1048576`. On Linux `ru_maxrss` is in kilobytes, so the
  printed number is the peak resident set size in GiB.
- `check_memory -yes` and `check_memory_usage -yes` run the same code; either
  switch both prints the line and stores the record.
- The store follows `print_database()` in `exit_tn()`, and no code reads
  `check_memory_usage_result`; that is why the page is marked partial.
- The line is written directly with `tn::out()`, so `check_error -no` and
  `check_warning -no` do not hide it.
- Only a normal run that reaches the end of `exit_tn()` reaches the block; an
  error stop or a failed target check ends the run earlier.

## Differences with the Professional version

None known.

## See also

- [check_memory](check_memory.md)
- [check_used](check_used.md)
