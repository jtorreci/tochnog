# print_database_calculation

Controls the database file that is written at the end of the calculation.

**Status:** complete

## Description

`print_database_calculation` is a global switch. With `-yes` (the default)
the database of the run is written to the file `<name>.dbs` when the
calculation ends, next to the input file. With `-no` that file is not
written. The switch is read in `exit_tn()` in `miscel.cc`, which calls
`print_database()` in `print_db.cc` when it is not `-no`.

The database file holds the whole state of the run: the input records, the
results and the records that the postprocessing writes. It is the input
for a later run that continues from the end state, and it is the file that
the tools of the verification suite read.

Skipping the file is useful in a large run whose final text dump would
cost more time and disk than the calculation itself.

The sibling record `print_gid_calculation` switches the GiD result files
at the end of the run in the same way; the two records are independent.

## Syntax

```
print_database_calculation -yes
print_database_calculation -no
```

## Parameters

| Parameter | Meaning |
|---|---|
| `-yes` | Write the database file at the end of the calculation (default). |
| `-no` | Do not write the database file. |

## Example

A model whose database file is not written:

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
print_database_calculation -no
end_data
```

The working directory holds no `example1.dbs` after this run; without the
record it does.

## Output

The database file `<name>.dbs`: the input file name with the suffix
`.dbs`.

## Notes

- The record only switches the file of the end of the run. The files that
  `control_print_database` writes during the run are not affected.
- The record takes no index; there is no control record of the same name.

## Differences with the Professional version

No known differences.

## See also

- [print_precision](print_precision.md)
- [zip](zip.md)
