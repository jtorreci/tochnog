# control_print_gid_beam_vectors

`control_print_gid_beam_vectors` adds beam force and moment vectors to GiD element results.

**Status:** complete

## Description
With `-yes`, the writer creates six vector fields, `beam_vectors_0` through `beam_vectors_5`, for `-beam` and `-truss_beam` elements. Each field represents one local force or moment component on the direction obtained from the beam axis and the configured normal. The default is `-no`.

## Syntax
```
control_print_gid_beam_vectors <control_index> <-yes|-no>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `control_index` | Integer control index of the parent `control_print_gid`. |
| `-yes` | Write the six beam vector fields. |
| `-no` | Do not write these fields. This is the default. |

## Example
The example writes `beam_vectors_0` through `beam_vectors_5` for two truss-beam elements.
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
beam_rotation
end_initia
node 1 0 0
node 2 1 0
node 3 2 1
element 1 -truss_beam 1 2
element 2 -truss_beam 2 3
group_type 0 -truss_beam
group_beam_young 0 1.0e3
group_beam_shear 0 1.0e3
group_beam_inertia 0 1. 1. 1.
group_beam_memory 0 -total_linear
group_truss_area 0 1.
group_truss_elasti_young 0 1.e3
group_truss_memory 0 -total_linear
bounda_dof 0 1 -velx -vely -rotz
bounda_time 0 0.
bounda_force 1 3 -vely
bounda_time 1 0. 0. 1. 2.
control_timestep 10 1. 1.
control_print_gid 10 -yes
control_print_gid_beam_vectors 10 -yes
end_data
```

## Output
Each vector field has values at two element Gauss points. The first value uses the negated first-node component and the second uses the second-node component. The vector direction is the normalized beam axis crossed with the normalized companion normal, whose default is `(0, 0, 1)`.

## Notes
Only `-yes` and `-no` are accepted. Element-group selection also applies to these results.

Record metadata is defined in `db_records.cc` `db_records_initialize()`. The option and result fields are implemented in `print_gi.cc` `print_gid_options_get()` and `print_gid_element_results()`.

## Differences with the Professional version
None known.

## See also
[control_print_gid_truss_vector](control_print_gid_truss_vector.md)
