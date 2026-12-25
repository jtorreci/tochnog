# control_print_data_versus_data_factor

`control_print_data_versus_data_factor` scales values written by `control_print_data_versus_data`.

**Status:** complete

## Description
Give real multipliers in the same order as the selected data items. This changes only the text written to `tn.dvd`; it does not change the model database. A missing multiplier defaults to `1.0`.

## Syntax
```
control_print_data_versus_data_factor <control_index> <factor_0> [<factor_1> ...]
```

## Parameters
| Parameter | Meaning |
|---|---|
| `control_index` | Integer index of the running control block. The reader uses this running index, independently of the index stored in the parent data-versus-data record. |
| `factor_i` | Real multiplier for data item `i`; omitted items use `1.0`. |

## Example
The four selected post-point values are written to `tn.dvd`; the three stress/strain values use a factor of `1.e-3`.
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_velocity_integrated
materi_stress
materi_strain_total
materi_history_variables 4
end_initia

options_mesh          -fixed_in_space -fixed_in_space
options_convection    -no

node 1  0.00 0.00
node 2  1.00 0.00
node 3  0.00 1.00
node 4  1.00 1.00

node_dof -ra -from 1 -to 4 -ra
         0. 0.
         0. 0.
         -200. 0. 0. -200. 0. -200.
         0. 0. 0. 0. 0. 0.
         0.6 0.0 0.0 0.0

element 1 -quad4 1 2 3 4

geometry_line 0  0.00 0.00 0.00 1.00 1.e-5

geometry_line 1  0.00 0.00 1.00 0.00 1.e-5

geometry_line 2  0.00 1.00 1.00 1.00 1.e-5

geometry_line 3  1.00 0.00 1.00 1.00 1.e-5

force_element_edge_normal_geometry   0  -geometry_line 3
force_element_edge_normal            0  -200.

bounda_unknown 0  -geometry_line 0 -velx
bounda_time    0  0. 0. 1.e10 0.
bounda_unknown 1  -geometry_line 1 -vely
bounda_time    1  0. 0. 1.e10 0.
bounda_unknown 2  -geometry_line 2 -vely
bounda_time    2  0. -1. 1.e10 -1.

group_type           0  -materi
group_materi_memory  0  -updated_without_rotation
group_materi_plasti_hypo_wolfersdorff 0
                        30.
                        5800.e3
                        0.28
                        0.84
                        0.53
                        1.00
                        0.13
                        1.05

post_point 1 0.05 0.05

control_timestep                        20  0.001 0.04
control_print                           20  -time_current
control_print_data_versus_data          20  -post_point_dof 1 -eptyy
				            -post_point_dof 1 -sigyy
				            -post_point_dof 1 -sigxx
				            -post_point_dof 1 -hisv0
control_print_data_versus_data_factor 20 1.e-3 1.e-3 1.e-3 1

global_element_dof_from_node_dof -yes
end_data
```

## Output
Scaled values are appended to `tn.dvd`. Integer source values are converted after multiplication by truncating to a long integer.

## Notes
The companion record `control_print_data_versus_data` currently has no user-reference page.

Record metadata is defined in `db_records.cc` `db_records_initialize()`. Scaling is applied in `print_da.cc` `print_data_versus_data()`.

## Differences with the Professional version
None known.
