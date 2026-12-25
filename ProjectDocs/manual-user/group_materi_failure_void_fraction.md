# group_materi_failure_void_fraction

Slow element deletion when the void fraction of the element exceeds a threshold.

**Status:** complete

## Description

`group_materi_failure_void_fraction` marks an element as failed when its void fraction exceeds a
threshold, and then deletes the element gradually. It works on the void fraction unknown
`materi_void_fraction`, which must be present in the initialization part.

The void fraction is a scalar dof of the model. Its initial value is set with `node_dof`; when the
model also has `materi_strain_plasti`, the dof evolves from the plastic volumetric strain, and the
value is kept between `0` and `1`.

At every time step the criterion is evaluated per element. The nodal void fraction dofs are averaged
over the nodes of the element and the absolute value is compared with `threshold`: an element is
marked as failed when the absolute average is greater than `threshold`. Its start time and end time
are stored in `element_delete_times` (the current time and the current time plus `delete_time`).
Until the end time the element stiffness is zero and its released right-hand side is scaled by
`element_delete_factor`, which falls linearly from `1` to `1.e-6`; after the end time the element
is removed from the mesh.

## Syntax

```
group_materi_failure_void_fraction index threshold delete_time
```

One record per element group with two floating-point values.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `threshold` | Void fraction at which the element fails. |
| `delete_time` | Time interval, in time units, over which the failed element is deleted. |

The record has no default value; without it no element fails on the void fraction. The earlier
spelling `group_materi_failure_voidfraction` is accepted as an alias.

## Example

A confined plane-strain element with `E = 1000`, `poisson = 0.3`, an initial void fraction of `0.3`
on every node, compressed by `0.001` in 10 steps with `threshold = 0.9` and `delete_time = 100`. The
void fraction stays at `0.3` and the element remains intact: the post point reads `sigxx = -0.5769`.
With `threshold = 0.2` the element is marked as failed in the first step, and `print_failure -yes`
shows `Failure for element : 1`.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_velocity_integrated
materi_stress
materi_void_fraction
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
bounda_dof 0 1 3 -velx
bounda_time 0 0.
bounda_dof 1 2 4 -velx
bounda_time 1 0.
bounda_dof 2 1 2 -vely
bounda_time 2 0.
bounda_dof 3 3 4 -vely
bounda_time 3 0. -0.002 100. -0.002
group_type 0 -materi
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
group_materi_failure_void_fraction 0 0.9 100.
group_materi_memory 0 -updated_without_rotation
node_dof 1 0 0 0 0 0 0 0 0 0 0 0.3
node_dof 2 0 0 0 0 0 0 0 0 0 0 0.3
node_dof 3 0 0 0 0 0 0 0 0 0 0 0.3
node_dof 4 0 0 0 0 0 0 0 0 0 0 0.3
control_timestep 0 0.05 0.5
post_point 1 0.5 0.5
target_item 1 -post_point_dof 1 -sigxx
target_value 1 -0.5769 0.02
end_data
```

## Notes

- `db_records.cc` `db_records_initialize()` defines the two-value record; `database.cc`
  `db_number()` maps the earlier spelling `group_materi_failure_voidfraction` to it. `check.cc`
  `check()` requires `materi_void_fraction` in the initialization part.
- `failure.cc` `failure()` runs once per time step. It averages the nodal dofs over the element
  nodes, takes `scalar_dabs()` of the void fraction of that average and compares it with
  `threshold`; `element_delete_times`, `element_delete_factor`, `delete_element()` and
  `mesh_has_changed()` handle the deletion as for the other failure records.
- `materi.cc` `materi()` adds the void rate term
  `volume * h_lump * (1 - void) * void * trace(inc_epp)` to the element right-hand side of the void
  dof (the `h_lump` factor is the lumped test-function weight of the element) when
  `materi_strain_plasti` is initialized; `dof.cc` `parallel_new_dof_diagonal()` keeps the nodal
  value between `0` and `1`.
- `materi_failure_apply` and `control_materi_failure_apply` `-no` switch the detection off for the
  step; `print_failure -yes` prints one line per failure.
- Write the initial void fraction per node, or as a node range with `-from` and `-to`: a range
  written as `-ra 1 4 -ra` applies only to the listed nodes `1` and `4`.

## Differences with the Professional version

- [Start void fraction lost by the Professional](../DIVERGENCES-PROFESSIONAL.md): this program
  keeps the start void fraction given by `node_dof` and evolves it at the nodes. The Professional
  loses the start value in every input form tried: the void stays `0`, Gurson behaves as von Mises
  and an element with a low threshold never fails. The guard test with a plane-strain tensile bar
  and start void `0.05` pins the result of this program.
- [GNU extensions the Professional ignores](../DIVERGENCES-PROFESSIONAL.md): the failure records
  exercised by the void fraction tests act here and meet their analytic targets, while the
  Professional returns the unmodified state.
- [Element failure runs](../DIVERGENCES-PROFESSIONAL.md): this program keeps running and deletes a
  failed element over `delete_time`; the Professional stops with a program error as soon as an
  element fails.

## See also

- [group_materi_failure_crunching](group_materi_failure_crunching.md)
