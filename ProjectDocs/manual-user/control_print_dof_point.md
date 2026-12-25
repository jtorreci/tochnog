# control_print_dof_point

`control_print_dof_point` writes interpolated nodal values at one point in space.

**Status:** complete

## Description
Use this record to sample primary `node_dof` values and calculated `node_dof_calcul` values at the coordinates supplied by its companion record. If the point is not accepted in any element, that call writes no sample.

## Syntax
```
control_print_dof_point <control_index> <-yes|-separate_index|-separate_sequential>
control_print_dof_point_coordinates <control_index> <x> <y> [<z>]
```

## Parameters
| Parameter | Meaning |
|---|---|
| `control_index` | Integer control index shared by the point records. |
| `-yes` | Append to files whose suffix is the control index. |
| `-separate_index` | Append to files whose suffix is the control index. |
| `-separate_sequential` | Append to files whose suffix is a run-local sequence number. |

## Example
The point `(0.5, 0.5)` is sampled at two times. Inspect files such as `disy.44`.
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
control_print_dof_point  44  -separate_index
control_print_dof_point_coordinates  44  0.5 0.5
control_timestep  44  0.1 0.2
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
post_calcul   -materi_displacement -average
node_dof  1  0 0 0 0 0 0 0 0 0 0
node_dof  2  0 0 0 0 0 0 0 0 0 0
node_dof  3  0 0 0 0 0 0 0 0 0 0
node_dof  4  0 0 0 0 0 0 0 0 0 0
end_data
```

## Output
One append-mode file is written per dof label and calculated post field. Each sample line contains the point coordinates followed by the interpolated value.

## Notes
The point search uses a fixed tolerance of `1.e-3` and the `-node_start_refined` method with fallback to `node`. The line-family element-group, count, tolerance, method, and movement records do not apply to point output.

Record metadata is defined in `db_records.cc` `db_records_initialize()`. The record is dispatched by `top.cc` and implemented in `print_dl.cc` `print_dof_point()` and `print_dof_line_point()`.

## Differences with the Professional version
Outside-mesh handling and the other documented GNU print decisions are tracked as [PRINT-DECISIONS](../DIVERGENCES-PROFESSIONAL.md).

## See also
[control_print_dof_point_coordinates](control_print_dof_point_coordinates.md)
[control_print_dof_point_time](control_print_dof_point_time.md)
