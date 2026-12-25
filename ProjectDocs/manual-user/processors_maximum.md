# processors_maximum

Sets the thread count to every CPU available to the process when no thread count is given.

**Status:** complete

## Description

`processors_maximum` is a switch read in `top()` (`top.cc`). With `-yes` and no `processors` or
`options_processors` record, the run uses every CPU the process may use. A thread count given by a record
or by the `TOCHNOG_OPTIONS_PROCESSORS` environment variable always wins.

The CPU count comes from `available_processors()` in `top.cc`: the affinity mask of the process
(`sched_getaffinity`), so `taskset` and container CPU limits are honoured, with the number of online CPUs
as a fallback. `top()` caps the count at `MTHREAD` (64, `tochnog.h`). With any `group_user_umat` record
the run uses one thread. The resulting number is stored as `options_processors` and written to the
`.dbs`.

## Syntax

```
processors_maximum -yes
```

No index, one integer value, `-yes` or `-no`.

## Parameters

| Parameter | Meaning |
|---|---|
| `-yes` | Every CPU available to the process, capped at 64, when no thread count is given. Default. |
| `-no` | One thread when no thread count is given. |

## Example

```tochnog
(
One quad4 bar with the default thread count.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_stress
materi_strain_elasti
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
geometry_line 1 0 0 1 0 0.01
geometry_line 2 0 0 0 1 0.01
geometry_line 3 0 1 1 1 0.01
bounda_dof 0 -geometry_line 1 -vely
bounda_dof 1 -geometry_line 2 -velx
bounda_dof 2 -geometry_line 3 -vely
bounda_time 2 0 0 1 0.02
post_point 0 0.5 0.5
check_combination -no
processors_maximum -yes
end_data
```

The `.dbs` stores `options_processors` equal to the CPU count of the affinity mask, capped at 64.

## Notes

A run with several threads gives the one-thread results up to round-off; the element contributions are
summed in another order, so the last digits can change. For a run whose last digits must not depend on
the machine, give `processors 1` or set `TOCHNOG_OPTIONS_PROCESSORS=1`. See
[multithread_correctness](multithread_correctness.md).

The thread count is written to the `.dbs` as `options_processors`; the GNU has no `processors_used`
record.

## Differences with the Professional version

No known differences.

## See also

[processors](processors.md), [processors_partition](processors_partition.md),
[multithread_correctness](multithread_correctness.md)
