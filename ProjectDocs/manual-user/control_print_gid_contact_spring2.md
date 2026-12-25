# control_print_gid_contact_spring2

`control_print_gid_contact_spring2` is accepted by the input parser and stored, but it does not change the GiD output.

**Status:** partial: the value is stored, and no routine reads it.

## Description
The record is a rendering switch for contact spring elements in GiD plots. This program accepts the record and keeps its value, and nothing else happens: the GiD writer does not read it, so the `.flavia.msh` and `.flavia.res` files are the same with or without the record. Spring elements in the GiD mesh are written as set by [control_print_gid_spring2](control_print_gid_spring2.md).

## Syntax
```
control_print_gid_contact_spring2  number_of_nodes
print_gid_contact_spring2  number_of_nodes
```
The record has no index: the value follows the record name directly, so one record applies to the whole run. `print_gid_contact_spring2` is an alias of the same record.

## Parameters
| Parameter | Meaning |
|---|---|
| `number_of_nodes` | One integer value. The program stores it without checking or using it. |

## Example
A single `-spring2` element between a fixed node and a loaded node. The `control_print_gid_contact_spring2` record is accepted and changes nothing in the GiD files.
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
end_initia
node 1 0 0
node 2 1 0
element 1 -spring2 1 2
group_type 0 -spring
group_spring_stiffness 0 100.
bounda_dof 0 1 -velx -vely
bounda_time 0 0.
bounda_force 1 2 -vely
bounda_time 1 1.
control_timestep 10 1. 1.
control_print_gid 10 -yes
control_print_gid_contact_spring2 2
end_data
```

## Output
None.

## Notes
The record metadata is defined in `db_records.cc` `db_records_initialize()`: type `INTEGER`, one value, no index, class `CONTROL`, and no required parent record. The alias `print_gid_contact_spring2` is registered in `database.cc` `db_number()`. There is no reader: `print_g6.cc` `print_gid_6()` and `print_gi.cc` `print_gid_options_get()` never read the record.

## Differences with the Professional version
None known.

## See also
[control_print_gid_spring2](control_print_gid_spring2.md), [print_gid_options](../manual-developer/print_gid_options.md)
