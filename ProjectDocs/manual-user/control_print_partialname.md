# control_print_partialname

`control_print_partialname` prints every database record whose registered name starts with one of the given data-item names to standard output.

**Status:** complete

## Description
The record is a prefix variant of `control_print`: instead of printing the named data items themselves, it searches the registered record names and prints every record whose name begins with one of the given names. For example `-element` selects `element` and all records whose name extends `element`, such as `element_group`.

The record value is a list of negative data item tokens. A nonnegative value is an input error. All records whose registered name starts with any of the prefixes are printed; a record that is absent from the database is skipped. When no prefix is given nothing is printed.

The output goes to standard output. A `control_print_filter` record at the same index restricts which indices and numbers are printed, in the same way as for `control_print`.

## Syntax
```
control_print_partialname <index> <data_item_name> ...
```
One or more negative data-item tokens.

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Integer control index of the print. |
| `data_item_name` | Negative data item token whose registered name is used as a prefix, for example `-element`. A nonnegative value is an error. |

## Example
The record prints every record whose name starts with `element`, including `element_group`, to standard output and skips records of other families such as `node`.
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia

bounda_time  0  0 0 100 0
bounda_time  1  0 0 100 0
bounda_time  2  0 -0.01 100 -0.01
bounda_unknown  0  -ra 1 4 -ra -velx
bounda_unknown  1  -ra 1 2 -ra -vely
bounda_unknown  2  -ra 3 4 -ra -vely
control_print_partialname  20  -element
control_timestep  20  1 1
element  1  -quad4 1 2 3 4
element_group  1  0
group_materi_density  0  1
group_materi_elasti_poisson  0  0
group_materi_elasti_young  0  1000
group_materi_memory  0  -total
group_type  0  -materi
node  1  0 0
node  2  1 0
node  3  0 1
node  4  1 1
options_convection   -no
options_inertia   -no
options_mesh   -fixed_in_space -fixed_in_space
options_processors   1
options_stabilization   -static
end_data
```

## Output
For every matched record, one line per active index that passes the filter: the record name, then the index for an indexed record, then all values of that index. Negative integer values that are known keywords are written with a leading `-`; real values are written with a keyword when the database printer recognizes one and as a number otherwise. After the last index of a matched record an empty line is written.

## Notes
Record metadata is defined in `db_records.cc` `db_records_initialize()`: `control_print_partialname` is a variable-length `INTEGER` record of class `CONTROL` with no required parent.

`top.cc` `step_close()` calls `print_db.cc` `print_partialname( icontrol, version, ival, nval )` when the record is active at the control index. The routine loops over every registered data item (`idat`), compares its registered name with each prefix by `strncmp`, and for each match prints the active indices that pass `print_filter`. A nonnegative value in `ival` is rejected with `db_error( CONTROL_PRINT_PARTIALNAME, icontrol )`.

## Differences with the Professional version
None known.

## See also
[control_print_materi_stress_force](control_print_materi_stress_force.md), [control_print_node](control_print_node.md), [control_print_number_iterations](control_print_number_iterations.md)
