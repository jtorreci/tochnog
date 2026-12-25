# control_print_gid_other

`control_print_gid_other` with `-no` removes the "other" results, the mesh deformation and `element_group`, from the GiD results file.

**Status:** complete

## Description
With `-yes`, the default, the GiD writer writes the "other" results: the nodal result `mesh deform` and the `element_group` result requested by [control_print_gid_group](control_print_gid_group.md). With `-no` both are left out, also when `control_print_gid_group` is `-yes`.

The dof fields, the `post_calcul` fields, the `coord` result and the element vector results (`truss_vector` and `beam_vectors_*`) are not affected by `-no`; they keep their own records. The record has no global form.

## Syntax
```
control_print_gid_other  index  switch
```
`index` is the control index of a `control_print_gid` record.

## Parameters
| Parameter | Meaning |
| --- | --- |
| `index` | Control index of the parent `control_print_gid`. |
| `switch` | `-yes` (default): write the "other" results. `-no`: leave them out. |

## Example
The model requests `element_group` and also sets `-no`: only the dof fields, `coord` and the mesh remain in the results file.
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
beam_rotation
condif_temperature
end_initia
node 1  0 0
node 2  1 0
node 3  1 1
node 4  0 1
node 5  2 0
node 6  3 0
element 1  -quad4 1 2 4 3
element 2  -truss_beam 2 5
element 3  -spring2 5 6
element_group 1 0
element_group 2 1
element_group 3 2
group_type 0  -materi -condif
group_materi_elasti_young 0 1.e3
group_materi_elasti_poisson 0 0.2
group_materi_memory 0 -total_linear
group_condif_conductivity 0 1.
group_type 1  -truss_beam
group_beam_young 1  1.0e3
group_beam_shear 1  1.0e3
group_beam_inertia 1  1. 1. 1.
group_beam_memory 1  -total_linear
group_truss_area 1  1.0
group_truss_elasti_young 1  1.0e3
group_truss_memory 1  -total_linear
group_type 2  -spring
group_spring_memory 2  -total_linear
group_spring_stiffness 2 100.
bounda_dof 0  1 -velx -vely
bounda_time 0 0.
bounda_dof 1  4 -velx
bounda_time 1 0.
bounda_dof 2  6 -velx -vely -rotz
bounda_time 2 0.
bounda_dof 4  1 -temp
bounda_time 4 1.
bounda_dof 5  6 -temp
bounda_time 5 0.
bounda_force 3  3 -vely
bounda_time 3  0. 1. 1. 1.
control_timestep 10  0.5 1.
control_print_gid 10 -yes
control_print_gid_group 10 -yes
control_print_gid_other 10 -no
end_data
```

## Output
`<base>.flavia.res` holds no `mesh deform` block and no `element_group` block; the dof fields, the post fields and `coord` are unchanged.

## Notes
The record metadata is defined in `db_records.cc` `db_records_initialize()`: type `INTEGER`, one value, class `CONTROL`, required parent `CONTROL_PRINT_GID`. `print_gi.cc` `print_gid_options_get()` reads it with `print_gid_control_value()`, and `print_gi.cc` `print_gid_other()` is asked by `print_g6.cc` `print_gid_6()` before the `mesh deform` block and by `print_gi.cc` `print_gid_element_results()` before the `element_group` result. A value other than `-yes` or `-no` stops the run with an input error at print time.

The Gauss point declarations at the first print follow the element result requests, that is `print_gid_group` and the element vector records of any control index, and are not removed by `-no`.

## Differences with the Professional version
No known differences.

## See also
[control_print_gid_group](control_print_gid_group.md), [control_print_gid_dof](control_print_gid_dof.md), [control_print_gid_coord](control_print_gid_coord.md), [print_gid_options](../manual-developer/print_gid_options.md)
