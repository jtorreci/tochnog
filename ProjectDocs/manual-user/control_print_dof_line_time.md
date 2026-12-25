# control_print_dof_line_time

`control_print_dof_line_time` adds the current time as a comment to each line-output block.

**Status:** complete

## Description
With `-yes`, every output file receives a `# time <time_current>` line before the samples written by that call. The default is `-no`.

## Syntax
```
control_print_dof_line_time <control_index> <-yes|-no>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `control_index` | Integer control index of the parent `control_print_dof_line`. |
| `-yes` | Write one time comment per output block. |
| `-no` | Write only sample data lines. This is the default. |

## Example
Each dof file begins with a time comment followed by the two requested samples.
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
bounda_unknown  0  -ra 1 2 -ra -vely
bounda_unknown  1  -ra 1 2 -ra -velx
bounda_unknown  2  -ra 3 4 -ra -vely
control_print_dof_line  42  -separate_index
control_print_dof_line_coordinates  42  0.5 0 0.5 1
control_print_dof_line_n  42  2
control_print_dof_line_time  42  -yes
control_timestep  42  0.1 0.1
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
node_dof  1  0 0 0 0 0 0 0 0 0 0
node_dof  2  0 0 0 0 0 0 0 0 0 0
node_dof  3  0 0 0 0 0 0 0 0 0 0
node_dof  4  0 0 0 0 0 0 0 0 0 0
end_data
```

## Output
The comment has the form `# time <time_current>` and is suitable for plotting tools that treat `#` as a comment.

## Notes
Any value other than `-yes` or `-no` is an error.

Record metadata is defined in `db_records.cc` `db_records_initialize()`. The switch is read in `print_dl.cc` `print_dof_line_point()`.

## Differences with the Professional version
The GNU output decisions and defaults are tracked as [PRINT-DECISIONS](../DIVERGENCES-PROFESSIONAL.md).

## See also
[control_print_dof_line](control_print_dof_line.md)
