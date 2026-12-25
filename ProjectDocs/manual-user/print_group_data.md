# print_group_data

Lists `group_*` records whose values are collected per element in
`element_print_group_data_values`.

**Status:** partial: the values are collected in `element_print_group_data_values`; no GiD result field is written

## Description

`print_group_data` names one or more `group_*` data items, for example
`-group_materi_elasti_young`. The record has no index. At the start of every
time step, `element_print_group_data_values_calculate()` in `group.cc` (called
from `step_start()` in `top.cc`) collects the value of those items for the
group of each element and stores them in the record
[element_print_group_data_values](element_print_group_data_values.md).

For every active element the element group is taken from its
`element_group` record, or 0 when the element has none. The listed records
then contribute their values for that group, in the order of the list:

- an integer `group_*` record contributes its values as they are;
- a real `group_*` record is read through `get_group_data()`, so
  `dependency_item` diagrams and `control_distribute` distributions apply; a
  `-time_current` dependency is evaluated at the current time and a dof in a
  diagram is taken as the mean of the element node values;
- a group that has no such record, and a listed name that is not a `group_*`
  record, contributes one value 0.0.

In this build `print_group_data` does not write a result field into the GiD
files: no routine of the GiD writer reads the record. The only output is the
per-element record above.

## Syntax

```
print_group_data -group_materi_elasti_young
print_group_data -group_materi_elasti_young -group_materi_elasti_poisson
```

The record is global and takes no index. It holds a list of group record
names written with their leading minus, as for other keyword-valued items;
the list is variable in length and ends at the next record of the input. The
values are stored in one slot per name, in the order given.

## Parameters

| Parameter | Meaning |
| --- | --- |
| `dataitem_name_0 dataitem_name_1 ...` | Names of `group_*` records whose per-element values are collected, each written with a leading minus (`-group_materi_elasti_young`). |

## Example

The same elastic model with the Young modulus item of its group:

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
print_group_data -group_materi_elasti_young
end_data
```

The database file `example1.dbs` of the run holds `print_group_data
-group_materi_elasti_young` and `element_print_group_data_values 1 1`: element
1 belongs to group 0, whose `group_materi_elasti_young` is 1.

## Output

`element_print_group_data_values`: one value list per active element, printed
in the `.dbs` file of the run. The list is the concatenation of the values of
the listed records in list order; each record that is missing for the element
group occupies one value, 0.0.

## Notes

- The record is filled at every step start, so the `.dbs` of the run shows the
  values of the last step.
- The listed names must be real `group_*` data items; any other name adds a
  0.0 value without an error message.
- `element_print_group_data_value` (singular) is accepted at input as a
  spelling of the generated record name.

## Differences with the Professional version

- **Name of the element record** (row `PGD-VALUE-NAME`): the GNU writes
  `element_print_group_data_values`, the name of the manual; the Professional
  writes the singular `element_print_group_data_value`. The GNU reads both
  spellings. Index: [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- **GiD output**: the Professional manual describes a GiD result field with
  the group values of isoparametric elements. The GNU does not write that
  field: `print_group_data` only fills the per-element record.

## See also

- [element_print_group_data_values](element_print_group_data_values.md)
- [dependency_item](dependency_item.md)
- [control_distribute](control_distribute.md)

## History

The per-element record was first filled with the group distribution of a
`control_distribute`; since then real `group_*` records are read through the
dependency diagrams and the distributions, and the list length of
`print_group_data` is no longer limited to one name. The GiD result field is
still pending.
