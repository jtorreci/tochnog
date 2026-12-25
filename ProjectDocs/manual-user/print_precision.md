# print_precision

Sets the number of digits of every printed value.

**Status:** complete

## Description

`print_precision` is a global record. It sets the number of digits used
for every value that the program prints: the database file, the control
prints, the GiD, vtk, gmsh and tecplot files, the history files and the
text output. With the value `4` the number 98.123456789 is written as
98.12, with the value `12` (the default) it is written with twelve
significant digits.

The record changes the output only. The values of the calculation, the
solver and the postprocessing do not change.

## Syntax

```
print_precision <number_of_digits>
```

## Parameters

| Parameter | Meaning |
|---|---|
| `<number_of_digits>` | Number of digits of every printed value. The default is 12. A value below 1 is an input error. |

## Example

A model that prints its values with four digits:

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
print_precision 4
end_data
```

The values in the database file of this run are written with four digits
instead of twelve.

## Output

Every file that the program writes holds the values with the number of
digits of the record.

## Notes

- The record is read before the calculation starts, so it applies to all
  the files of the run.
- The precision of the vtk and gmsh files is set from the same value.

## Differences with the Professional version

The Professional writes the number of decimals in scientific form, so the
value 52.02 is written as `5.2021e+01` for the number 4. The GNU writes
the number of significant digits, so the same value is written as `52.02`,
as the manual of the GNU describes.

## See also

- [print_database_calculation](print_database_calculation.md)
- [print_data_name](print_data_name.md)
