# check_memory_usage

Records the peak memory usage of the calculation in the data record `check_memory_usage_result`.

**Status:** complete

## Description

`check_memory_usage -yes` measures the peak memory used by the calculation
at the end of the run and stores it in the data record
`check_memory_usage_result` (in GB), so that the peak consumption is available
in the database. Like [check_memory](check_memory.md), the value is the peak
resident set size that the operating system reports for the process.

## Syntax

```
check_memory_usage -yes
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `-yes` | Enable the peak-memory measurement and store the result in `check_memory_usage_result`. |
| `-no` | Disable the measurement (default). |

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

The output ends with a line like `Peak memory usage: 0.00931931 GB.` before the
final `CPU time` line, and the record `check_memory_usage_result` holds that
value.

## Output

- The line `Peak memory usage: <value> GB.` on the standard output.
- The data record `check_memory_usage_result` (index 0, one value): the peak
  memory in GB.

## Notes

- The measured value is the peak resident set size of the process
  (`ru_maxrss` of `getrusage( RUSAGE_SELF, ...)` in `miscel.cc`), divided by
  1048576; the conversion assumes the Linux unit (kilobytes).
- `check_memory -yes` and `check_memory_usage -yes` run the same code: either
  switch both prints the line and stores `check_memory_usage_result`.
- The measurement runs at the end of a normal run.

## Differences with the Professional version

No known differences.

## See also

- [check_memory](check_memory.md)
- [check_used](check_used.md)
