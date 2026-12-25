# control_print_dof_point_time

`control_print_dof_point_time` adds the current time as a comment to each point-output block.

**Status:** complete

## Description
With `-yes`, every output file receives a `# time <time_current>` line before the sample written by that call. The default is `-no`.

## Syntax
```
control_print_dof_point_time <control_index> <-yes|-no>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `control_index` | Integer control index of the parent `control_print_dof_point`. |
| `-yes` | Write one time comment per output call. |
| `-no` | Write only sample data lines. This is the default. |

## Example
Each point-output file starts with a time comment followed by the interpolated sample.
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia

bounda_time  0  0 -0.01 100 -0.01
bounda_time  1  0 0 100 0
bounda_unknown  0  -ra 1 4 -ra -vely
bounda_unknown  1  -ra 1 4 -ra -velx
control_print_dof_point  43  -separate_index
control_print_dof_point_coordinates  43  0.5 0.5
control_print_dof_point_time  43  -yes
control_timestep  43  0.1 0.1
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
The comment has the form `# time <time_current>`. Repeated calls append another comment and sample to each file.

## Notes
Any value other than `-yes` or `-no` is an error.

Record metadata is defined in `db_records.cc` `db_records_initialize()`. The switch is read in `print_dl.cc` `print_dof_line_point()`.

## Differences with the Professional version
The GNU output decisions and defaults are tracked as [PRINT-DECISIONS](../DIVERGENCES-PROFESSIONAL.md).

## See also
[control_print_dof_point](control_print_dof_point.md)
