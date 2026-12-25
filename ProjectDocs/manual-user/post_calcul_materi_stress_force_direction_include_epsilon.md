# post_calcul_materi_stress_force_direction_include_epsilon

Sets the tolerance of the face test of `post_calcul_materi_stress_force_direction_include`.

**Status:** complete

## Description

`post_calcul_materi_stress_force_direction_include_epsilon` is the tolerance
`eps` of the two face tests that belong to
[post_calcul_materi_stress_force_direction_include](post_calcul_materi_stress_force_direction_include.md)
in a 3D section force calculation; see
[post_calcul_materi_stress_force](post_calcul_materi_stress_force.md).

A face of an element is neglected by the include filter when the absolute value
of the dot product of its unit normal with the given direction is smaller than
`eps`. The same `eps` is used for the count of faces that must be perpendicular
to the direction: an element is accepted only when exactly four of its faces have
an absolute dot product below `eps`. A small `eps` accepts only almost exact
perpendicular faces; a larger `eps` accepts slightly distorted elements, and it
also neglects faces that are only nearly perpendicular.

The value is read in `msf_element_contribution_3d()` in `calcul_force.cc`, where
the default is `1.e-8` when the record is absent. The record is not validated
elsewhere; a record with an unusual value is used as given.

## Syntax

```
post_calcul_materi_stress_force_direction_include_epsilon <eps>
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `eps` | Dimensionless tolerance of the face tests; default `1.e-8`. |

## Example

The plate of
[post_calcul_materi_stress_force_direction_include](post_calcul_materi_stress_force_direction_include.md)
with the tolerance given explicitly:

```tochnog
echo -no
number_of_space_dimensions 3
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0 0
node 2 1 0 0
node 3 0 0.2 0
node 4 1 0.2 0
node 5 0 0 1
node 6 1 0 1
node 7 0 0.2 1
node 8 1 0.2 1
element 1 -hex8 1 2 3 4 5 6 7 8
group_type 0 -materi
group_materi_elasti_young 0 1000
group_materi_elasti_poisson 0 0.3
group_materi_memory 0 -total_linear
bounda_dof 1 1 3 5 7 -velx -vely -velz
bounda_time 1 0 0 1 0
bounda_dof 2 2 4 6 8 -vely
bounda_time 2 0 -0.001 1 -0.001
post_calcul_materi_stress_force_element_group 0
post_calcul_materi_stress_force_reference_point 0.5 1000. 0.5
post_calcul_materi_stress_force_direction_include 0. 0. 1.
post_calcul_materi_stress_force_direction_include_epsilon 1.e-8
post_calcul -materi_stress -force
control_timestep 1 1 1
control_print_materi_stress_force 100 -all
end_data
```

The result is the same as without the record: the bending moment `mom1s_sig` is
-0.000143 and the normal force is nearly 0.

## Notes

- The record is a single value without an index and belongs to
  [post_calcul_materi_stress_force_direction_include](post_calcul_materi_stress_force_direction_include.md);
  it has no effect when the direction is given with
  [post_calcul_materi_stress_force_direction_exclude](post_calcul_materi_stress_force_direction_exclude.md).
- The tolerance is a 3D concept; in a 2D model the direction records and their
  tolerances are ignored.
- The default `1.e-8` applies when the record is absent.

## Differences with the Professional version

No known differences.

## See also

- [post_calcul_materi_stress_force](post_calcul_materi_stress_force.md)
- [post_calcul_materi_stress_force_direction_include](post_calcul_materi_stress_force_direction_include.md)
- [post_calcul_materi_stress_force_direction_exclude_epsilon](post_calcul_materi_stress_force_direction_exclude_epsilon.md)
