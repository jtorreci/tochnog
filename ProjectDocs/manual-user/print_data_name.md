# print_data_name

Writes the names of the database records to a text file.

**Status:** complete

## Description

`print_data_name -yes` writes the name of every data item of the database
to the file `tochnog_data_name.txt` in the working directory. The record is
read in `top()` in `top.cc` right after the input part is read. The file
starts with an empty line and the word `Names:`, followed by one name per
line in the order of the database name table.

The list is a reference of the vocabulary of the program: it holds the
names of the input records and also the names of the internal records
that cannot be typed in an input file. It is the quickest way to find the
name of a record that the manual does not describe, for example with a
search for `group_` in the file.

## Syntax

```
print_data_name -yes
```

## Parameters

| Parameter | Meaning |
|---|---|
| `-yes` | Write the names to `tochnog_data_name.txt`. |
| `-no` | Do not write the file (default). |

## Example

A model that writes the list of names:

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
print_data_name -yes
end_data
```

The file `tochnog_data_name.txt` of the working directory holds the names,
one per line, among them `group_materi_elasti_young` and `node_dof`.

## Output

The file `tochnog_data_name.txt` in the working directory.

## Notes

- The file is written before the calculation starts and holds the whole
  name table, so it lists the records of the input file and the records
  that the program creates during the run as well.
- The list holds more names than the manual describes, because it also
  holds the internal records.

## Differences with the Professional version

The layout of the file is the same. The names are the names of the GNU
database, so they differ from the names of the Professional for the
records that the GNU renamed.

## See also

- [names_2026_aliases](names_2026_aliases.md)
- [print_precision](print_precision.md)
