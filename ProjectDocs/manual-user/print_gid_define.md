# print_gid_define

Accepts the switch that asks for the geometry names in the GiD files.

**Status:** complete

## Description

`print_gid_define` is a global switch without index with the value `-yes`
(the default) or `-no`. It is registered in `db_records.cc` and read by
`print_option()` in `miscel.cc` and `print_gid_switch_check()` in
`print_gi.cc`.

In the Professional the switch asks for the names given in the
`start_define` section to be used in the GiD files instead of the geometry
names. The GiD files of the GNU hold no geometry names, so the record has
no effect on the output. It is accepted and its value is checked, so an
input file that carries the record runs unchanged.

## Syntax

```
print_gid_define -yes
print_gid_define -no
```

## Parameters

| Parameter | Meaning |
|---|---|
| `-yes` | Accepted; the GiD files are written as usual (default). |
| `-no` | Accepted; the GiD files are written as usual. |

## Example

A model that carries the record:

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
print_gid_define -no
end_data
```

The GiD files of the run are the same as without the record.

## Notes

- A value other than `-yes` or `-no` is an input error: the program
  writes an error message naming the record and stops.

## Differences with the Professional version

In the Professional `-yes` replaces the geometry names of the GiD files by
the names given in the `start_define ... end_define` sections (manual
6.984). The GiD files of the GNU hold no geometry names, so the switch has
no effect here and the files are the same with `-yes` and `-no`.

## See also

- [print_database_calculation](print_database_calculation.md)
