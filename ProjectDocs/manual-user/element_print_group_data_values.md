# element_print_group_data_values

Writes, for every element, the values of the group records that `print_group_data` lists for the group of that element.

**Status:** complete

## Description

A model often carries the interesting parameters in group records: a stiffness, a strength, a permeability, a layer thickness. [print_group_data](print_group_data.md) names the group records you want to see, and `element_print_group_data_values` reports their values per element in the database. The values are the ones the element actually uses in the step, so a group parameter that changes during the run, through a `dependency_item` diagram or through a distribution, is reported with the value of that step.

The record is an output record of the calculation. It is filled before the element loop of every step and written to the database.

## Syntax

```
print_group_data -<group record> -<group record> ...
element_print_group_data_values <element> <v_1> <v_2> ...
```

`print_group_data` has no index and holds the names of the group records, in the order in which you want their values. Write each name with a leading `-`, as a record name in the input file.

`element_print_group_data_values` is indexed by an element number. For each listed record it holds the values of that record for the group of the element, in the listed order. A record with several values contributes all of them. A group that has no value for a listed record contributes one `0`.

## Parameters

| Parameter | Meaning |
|---|---|
| `-<group record>` | Name of a `group_*` record, for example `-group_materi_elasti_young`. The name of a record that is not a `group_*` record contributes one `0` per element. |
| `element` | Element number; the index of `element_print_group_data_values`. |
| `v_i` | Value of the listed group record for the group of that element. Integer values are written as doubles. |

## Example

Two `-quad4` elements in different groups, one step. Element 1 is in group 0 with Young's modulus 1000 and Poisson ratio 0.3, element 2 in group 1 with Young's modulus 2000 and no Poisson ratio. `print_group_data` asks for both records: the record of element 2 reports `2000` and `0`, because group 1 has no Poisson ratio.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 2 0
node 4 0 1
node 5 1 1
node 6 2 1
element 1 -quad4 1 2 4 5
element 2 -quad4 2 3 5 6
element_group 2 1
group_type 0 -materi
group_type 1 -materi
group_materi_memory 0 -total_linear
group_materi_memory 1 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_young 1 2000.
group_materi_elasti_poisson 0 0.3
bounda_dof 10 -ra 1 2 3 -ra -velx -vely
bounda_time 10 0.
bounda_dof 20 -ra 4 5 6 -ra -vely
bounda_time 20 1.e-3
print_group_data -group_materi_elasti_young -group_materi_elasti_poisson
control_timestep 10 0.1 1.0
end_data
```

Look at the two `element_print_group_data_values` lines of the `.dbs` file:

```
element_print_group_data_values  1  1000 0.3
element_print_group_data_values  2  2000 0
```

## Notes

- The routine that fills the record is `element_print_group_data_values_calculate()` in `group.cc`, called from `step_start()` in `top.cc`. `PRINT_GROUP_DATA` and `ELEMENT_PRINT_GROUP_DATA_VALUES` are defined in `db_records.cc`; `print_group_data` has no index and a variable length, and the values record is a print record of the `ELEMENT` class.
- Without a `print_group_data` record the program writes no `element_print_group_data_values` record.
- The values are the values of the step that starts: the record is filled before the element loop, so it reports the state that the elements use in that step. A record that depends on time or on a dof through a `dependency_item` diagram is evaluated at that moment; a dof dependency uses the average of the element node values.
- The record is a print record: a value of this record given in the input file is overwritten by the calculation.
- The Professional spelling of the record is singular, `element_print_group_data_value`, while the manual and this program write `element_print_group_data_values`. Both spellings are accepted in the input file.
- The Professional manual also describes a plot of these values in GiD; this program writes the database record only.

## Differences with the Professional version

- Name of the record: this program writes the manual name `element_print_group_data_values`, the Professional writes `element_print_group_data_value` (row `PGD-VALUE-NAME` in `DIVERGENCES-PROFESSIONAL.md`). Both names are read by this program.
- A dof dependency is evaluated at the average of the element node values here, and at the last integration point in the Professional. No difference row covers this.

## See also

- [print_group_data](print_group_data.md)
- [element_intpnt_dof](element_intpnt_dof.md)
- [element_group_apply](element_group_apply.md)
