# processors

Sets the number of solver threads. Professional name of the `options_processors` record.

**Status:** Professional alias

## Description

`processors` is the Professional name of the `options_processors` record. `db_number()` in `database.cc`
resolves the name to the same record, so a Professional input that uses `processors` sets the same data
item as `options_processors`.

The value is the number of threads used by the element loop and the solver
(`element_loop()` in `elem.cc`, `solve()` in `so.cc`, `solve_iterative_bicg()` in `so_bicg.cc`). It is the
number of threads, not the number of physical processors.

When neither `processors` nor `options_processors` is given, `set_environment()` in `miscel.cc` reads the
environment variable `TOCHNOG_OPTIONS_PROCESSORS` and stores it as the record. Without an environment
value, the thread count is set by `processors_maximum` (default `-yes`: every CPU available to the
process).

`top()` in `top.cc` writes the resolved count to the database as `options_processors`; the `.dbs` file
holds it under that name.

## Syntax

```
processors nproc
```

No index, one integer value.

## Parameters

| Parameter | Meaning |
|---|---|
| `nproc` | Number of threads. Integer, 1 or more. Default: the value of `processors_maximum` when no thread count is given (every CPU available to the process). |

A value below 1 is an error (`db_error(OPTIONS_PROCESSORS)` in `top()`). A value above `MTHREAD` (64,
`tochnog.h`) is reduced to 64. With any `group_user_umat` record the run uses one thread
(`top()`, `top.cc`).

## Example

```tochnog
(
One quad4 bar solved with one thread.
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
processors 1
end_data
```

The `.dbs` stores `options_processors` with the value 1.

## Notes

The GNU accepts both `processors` and `options_processors`. The GNU has no `processors_used` output
record: the thread count used by a run is written to the `.dbs` as `options_processors`.

[processors_maximum](processors_maximum.md) sets the thread count when no count is given.
[processors_partition](processors_partition.md) is a separate record that has no effect.

## Differences with the Professional version

- The GNU accepts both the Professional name `processors` and the legacy name `options_processors`; the
  Professional rejects `options_processors`. Id: `DIALECT`, see
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

[processors_maximum](processors_maximum.md), [processors_partition](processors_partition.md),
[multithread_correctness](multithread_correctness.md)
