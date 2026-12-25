# control_print_dof_line

`control_print_dof_line` writes interpolated nodal values along a polyline.

**Status:** complete

## Description
Use this record to sample primary `node_dof` values and calculated `node_dof_calcul` values at equally spaced positions along a line. The polyline vertices are mandatory. Points outside every searched element are omitted.

## Syntax
```
control_print_dof_line <control_index> <-yes|-separate_index|-separate_sequential>
control_print_dof_line_coordinates <control_index> <vertex_0> <vertex_1> [<vertex_2> ...]
```

## Parameters
| Parameter | Meaning |
|---|---|
| `control_index` | Integer control index shared by the line records. |
| `-yes` | Append to files whose suffix is the control index. |
| `-separate_index` | Append to files whose suffix is the control index. |
| `-separate_sequential` | Append to files whose suffix is a run-local sequence number. |

## Example
Three points are sampled on a vertical line. Inspect files such as `disy.30` and `vely.30`.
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
control_print_dof_line  30  -separate_index
control_print_dof_line_coordinates  30  0.5 0 0.5 1
control_print_dof_line_n  30  3
control_timestep  30  1 1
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
One append-mode file is written per dof label and per calculated post field. Each data line contains the sample-point coordinates followed by the interpolated value. Each print adds a block of samples to the file.

## Notes
Any switch other than `-yes`, `-separate_index`, or `-separate_sequential` is an error. No line output is produced when the model has no primary unknowns.

Record metadata is defined in `db_records.cc` `db_records_initialize()`. The record is dispatched by `top.cc` and implemented in `print_dl.cc` `print_dof_line()` and `print_dof_line_point()`.

## Differences with the Professional version
The GNU output decisions and defaults are tracked as [PRINT-DECISIONS](../DIVERGENCES-PROFESSIONAL.md).

## See also
[control_print_dof_line_coordinates](control_print_dof_line_coordinates.md)
[control_print_dof_line_n](control_print_dof_line_n.md)
