# group_materi_failure_crunching

Slow element deletion when the compression strain of the element exceeds a threshold.

**Status:** complete

## Description

`group_materi_failure_crunching` marks an element as failed when its compression strain exceeds a
threshold, and then deletes the element gradually. It works on the total strain unknown
`materi_strain_total`, which must be present in the initialization part.

At every time step the criterion is evaluated per element. The nodal `ept` dof is averaged over the
nodes of the element, the principal values of that strain tensor are computed, and the most
compressive value (the smallest principal strain) is taken and limited to at most zero. The element
is marked as failed when that value is greater than `threshold`. The consequences are:

- A positive `threshold` never triggers, because the compared value is at most zero.
- A negative `threshold` triggers while the most compressive strain is less compressive than the
  threshold in magnitude, and also when the averaged strain is zero. Give the crushing strain as a
  negative number.

When an element fails, its start time and end time are stored in `element_delete_times` (the
current time and the current time plus `delete_time`). Until the end time the element stiffness is
zero and its released right-hand side is scaled by `element_delete_factor`, which falls linearly
from `1` to `1.e-6`; after the end time the element is removed from the mesh.

## Syntax

```
group_materi_failure_crunching index threshold delete_time
```

One record per element group with two floating-point values.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `threshold` | Strain threshold of the failure criterion; the compression strain is negative. |
| `delete_time` | Time interval, in time units, over which the failed element is deleted. |

The record has no default value; without it no element fails on the compression strain. The earlier
spelling `group_materi_failure_cruching` is accepted as an alias.

## Example

A confined plane-strain element with `E = 1000`, `poisson = 0.3`, compressed by `0.001` in 10 steps
with `threshold = 0.5` and `delete_time = 100`. The positive threshold never triggers: the element
stays elastic and the post point reads `sigxx = -0.5769`. With `threshold = -0.5` the element is
marked as failed in the first step; set `print_failure -yes` to see the message
`Failure for element : 1`.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_velocity_integrated
materi_strain_total
materi_stress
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
group_materi_failure_crunching 0 0.5 100.
group_materi_memory 0 -updated_without_rotation
control_timestep 0 0.05 0.5
post_point 1 0.5 0.5
target_item 1 -post_point_dof 1 -sigxx
target_value 1 -0.5769 0.02
end_data
```

## Notes

- `db_records.cc` `db_records_initialize()` defines the two-value record; `database.cc`
  `db_number()` maps the earlier spelling `group_materi_failure_cruching` to it. `check.cc` `check()`
  requires `materi_strain_total` in the initialization part.
- `failure.cc` `failure()` runs once per time step. It averages the nodal `ept` dof over the element
  nodes, computes the principal strain with `matrix_jacobi()` and orders it with `math.cc` `sort()`,
  takes the third (most compressive) value and limits it to at most zero, then compares it with
  `threshold`. It writes `element_delete_times` and `element_delete_factor`; `delete_element()` and
  `mesh_has_changed()` are called when the end time has passed.
- `materi_failure_apply` and `control_materi_failure_apply` `-no` switch the detection off for the
  step; elements that already failed keep their deletion schedule.
- `print_failure -yes` prints one line per failure; `print_failure` is off by default.

## Differences with the Professional version

- [Element failure runs](../DIVERGENCES-PROFESSIONAL.md): this program keeps running and deletes a
  failed element over `delete_time`; the Professional stops with a program error as soon as an
  element fails. The `control_materi_failure_apply` switch is indexed in this program, as the
  manual writes it; the Professional accepts it only without an index.

## See also

- [group_materi_failure_void_fraction](group_materi_failure_void_fraction.md)

## History

The record was earlier registered under the misspelling `group_materi_failure_cruching`; the
correct spelling is now the record name and the old one is an alias.
