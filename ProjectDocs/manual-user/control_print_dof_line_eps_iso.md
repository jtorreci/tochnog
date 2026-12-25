# control_print_dof_line_eps_iso

`control_print_dof_line_eps_iso` sets the point-in-element tolerance for line sampling.

**Status:** complete

## Description
The tolerance is used by the isoparametric point search when locating each sample. Increase it to accept points slightly outside an element. The default is `1.e-3`; zero is allowed.

## Syntax
```
control_print_dof_line_eps_iso <control_index> <tolerance>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `control_index` | Integer control index of the parent `control_print_dof_line`. |
| `tolerance` | Nonnegative real isoparametric tolerance. Default `1.e-3`. Negative values are an error. |

## Example
At control index 37 the enlarged tolerance accepts the endpoint just beyond the mesh; index 36 uses the default.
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
control_print_dof_line  36  -separate_index
control_print_dof_line  37  -separate_index
control_print_dof_line_coordinates  36  0.5 0.5 1.02 0.5
control_print_dof_line_coordinates  37  0.5 0.5 1.02 0.5
control_print_dof_line_eps_iso  37  1
control_print_dof_line_n  36  2
control_print_dof_line_n  37  2
control_timestep  36  1 1
control_timestep  37  1 1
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
Record metadata is defined in `db_records.cc` `db_records_initialize()`. The tolerance is read in `print_dl.cc` `print_dof_line_point()` and passed to the point-in-element search.

## Differences with the Professional version
The GNU output decisions and defaults are tracked as [PRINT-DECISIONS](../DIVERGENCES-PROFESSIONAL.md).

## See also
[control_print_dof_line](control_print_dof_line.md)
