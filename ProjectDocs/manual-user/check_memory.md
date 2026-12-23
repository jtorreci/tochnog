# check_memory

Reports the peak memory usage of the calculation at the end of the run.

**Status:** complete

## Description

`check_memory -yes` prints the peak memory usage of the calculation just
before the run finishes, in GB. The value is the peak resident set size that
the operating system reports for the process. It is useful to check that a
mesh and its solver data fit in RAM, or to see how close a run came to the
machine's memory limit.

## Syntax

```
check_memory -yes
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `-yes` | Print the peak-memory report at the end of the run. |
| `-no` | Do not print the report (default). |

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

The output ends with a line like `Peak memory usage: 0.00931931 GB.` before the
final `CPU time` line.

## Output

```
Peak memory usage: <value> GB.
```

The same value is also stored in the data record `check_memory_usage_result`
(index 0).

## Notes

- The value is the peak resident memory of the process (`ru_maxrss` of
  `getrusage( RUSAGE_SELF, ...)` in `miscel.cc`), converted to GB by dividing
  by 1048576. The conversion assumes the Linux unit (kilobytes); on a
  platform where `ru_maxrss` is reported in bytes the printed number is not
  in GB.
- The block is shared with [check_memory_usage](check_memory_usage.md):
  enabling either switch prints the line and stores the result record.
- The report runs only at the end of a normal run.

## Differences with the Professional version

No known differences.

## See also

- [check_memory_usage](check_memory_usage.md)
- [check_used](check_used.md)
