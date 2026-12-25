# control_print_dof_line_move

`control_print_dof_line_move` advances accepted line samples with the material velocity.

**Status:** complete

## Description
With `-yes`, each accepted sample coordinate is incremented by its interpolated velocity times the current step size. The updated coordinates are stored back into the line-coordinates record for later prints. The default is `-no`; velocity dofs must be active for movement to occur.

## Syntax
```
control_print_dof_line_move <control_index> <-yes|-no>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `control_index` | Integer control index of the parent `control_print_dof_line`. |
| `-yes` | Move accepted sample points by `velocity * DTIME` after printing. |
| `-no` | Keep the sample coordinates fixed. This is the default. |

## Example
At control index 40 the accepted points move between steps; index 41 keeps the original line.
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
control_print_dof_line  40  -separate_index
control_print_dof_line  41  -separate_index
control_print_dof_line_coordinates  40  0.5 0.5 0.5 0.6
control_print_dof_line_coordinates  41  0.5 0.5 0.5 0.6
control_print_dof_line_move  40  -yes
control_print_dof_line_n  40  2
control_print_dof_line_n  41  2
control_timestep  40  0.1 0.2
control_timestep  41  0.1 0.2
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

## Notes
Only points accepted by an element are moved. Any value other than `-yes` or `-no` is an error.

Record metadata is defined in `db_records.cc` `db_records_initialize()`. Movement is implemented in `print_dl.cc` `print_dof_line_point()`.

## Differences with the Professional version
The GNU output decisions and defaults are tracked as [PRINT-DECISIONS](../DIVERGENCES-PROFESSIONAL.md).

## See also
[control_print_dof_line](control_print_dof_line.md)
