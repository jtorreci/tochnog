# print_precision

Sets the number of digits of the values that the program prints.

**Status:** complete

## Description

`print_precision` is a global record without index. It sets the number of
significant digits of the values written through `TN_PRECISION`, the
precision macro of `tochnog.h`, which the writers apply to their output
streams. The record is read in `top()` in `top.cc` before the calculation
starts.

The writers that take the value are `print()` in `print.cc` and
`print_database()` in `print_db.cc` (the database files), and the writers of
the control prints and the result files: `.dx` (`print_dx.cc`), vtk
(`print_vt.cc`), tecplot (`print_te.cc`), the GiD files (`print_g5.cc`,
`print_g6.cc`), the `materi_stress_force` file (`print_materi_stress_force.cc`),
and the other print routines that set their stream precision from
`TN_PRECISION`.

The console output (`tn_output.cc`), the frd writer (`print_fr.cc`), the gmsh
writer (`print_gm.cc`, which writes fixed `%.12e` values), the history files
(`print_hi.cc`) and `control_print_node` (`print_node.cc`) use their own
format and do not follow the record.

The record changes the output only. The values of the calculation, the
solver and the postprocessing do not change.

## Syntax

```
print_precision <number_of_digits>
```

## Parameters

| Parameter | Meaning |
|---|---|
| `<number_of_digits>` | Number of significant digits of the printed values. The default is 12 (`tn_print_precision` in `init_state.h`). A value below 1 is an input error. |

## Example

A model that prints its values with four digits, with a Young modulus of
1.23456789012:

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
group_materi_elasti_young 0 1.23456789012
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
print_precision 4
end_data
```

The database file of this run holds the line `group_materi_elasti_young 0
1.235`; with the default 12 it holds `1.23456789012`.

## Output

The files written through `TN_PRECISION` hold the values with the number of
digits of the record.

## Notes

- The record is read before the calculation starts, so it applies to all
  the files of the run.
- The number is the count of significant digits of the value in the
  general floating-point form of the stream: with the value 4 the number
  98.123456789 is written as `98.12`, and 1.23456789012 as `1.235`.

## Differences with the Professional version

The Professional writes the number of decimals in scientific form (for
example `5.2021e+01`), while the GNU writes significant digits in general
form, as the manual's example 98.123456789 to 98.12 with the value 4 shows.
Row `PRINT-PREC` of
[DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [print_database_calculation](print_database_calculation.md)
- [print_data_name](print_data_name.md)
