# group_dof_initial

Gives the elements of an element group a past dof field at their birth step.

**Status:** complete

## Description

An element that comes to life during a calculation normally starts from the dofs of the
previous step. With this record every element of a group starts instead from a given
field, as if it had that value in the past. The transient inertia of the birth step then
integrates from the given value, which is what a phased analysis needs when a new part of
the model enters with an existing state, for example an initial temperature or an
initial stress.

The record gives one value per unknown dof, the same at every node of the element. A
single value is used for all dofs; a shorter list repeats its last value for the
remaining dofs.

Two companion records set one dof only, as a linear field in space:

    group_dof_initial_specific_number <group> <dof>
    group_dof_initial_specific_value <group> <value_0> <grad_x> <grad_y> <grad_z>

`<dof>` is a dof name such as `-temp`. The value record holds `value_0` and, optionally,
gradient entries. `value_0` alone is a constant field; with gradients the element nodes
take `value_0 + grad . x`, using one gradient per space dimension. The check in
`general()` in `general.cc` accepts a value count of 1 or any count from `1 + ndim` up to
`1 + MDIM` = 4: in two dimensions counts 1, 3 and 4 are accepted, and gradient entries
beyond `ndim` are ignored, so only a count of 2 is rejected. A
`group_dof_initial_specific_number` without its value record stops with
`Error: group_dof_initial_specific_value is missing for group` followed by the group
index.

The field is used in the birth step only. Once that step has converged the element keeps
its ordinary dof history.

## Syntax

    group_dof_initial <group> <dof_0> <dof_1> ...
    group_dof_initial_specific_number <group> <dof>
    group_dof_initial_specific_value <group> <value_0> <grad_x> <grad_y> <grad_z>

`<group>` is the element group.

## Parameters

| Parameter | Meaning |
|---|---|
| `group` | Element group, integer index of the record. No default. |
| `dof_0 dof_1 ...` | Past value of each unknown dof, double, no unit. The list has one value per unknown or fewer; the last value repeats for the remaining unknowns. No default: without the record nothing is set. |
| `dof` | Dof name of `group_dof_initial_specific_number`, one integer value. Must be a defined dof label. No default. |
| `value_0` | Constant part of the linear field, double, no unit. No default. |
| `grad_x grad_y grad_z` | Gradient of the linear field, one double per space dimension, in 1/unit length. Optional. Default 0 (constant field). Entries beyond `ndim` are ignored. |

## Example

A bar with a past temperature of 0.7 for the elements of group 0:

```tochnog
(
Bar with a past temperature of 0.7 for group 0 at the birth step.
)
echo -no
number_of_space_dimensions 1
condif_temperature
end_initia
inertia_apply -yes
node 1  0
node 2  1
element 1  -bar2 1 2
bounda_dof   0  1 -temp
bounda_time  0  1.
group_type 0  -condif
group_condif_density 0  1.0
group_condif_capacity 0  2.
group_condif_conductivity 0  1.
control_timestep   0  1. 1.0
group_dof_initial 0 0.7
end_data
```

The bar starts from the past temperature 0.7 while node 1 is held at 1, so the solution
at node 2 is `node_dof 2 = 0.85`.

## Notes

- The record is read in `general()` in `general.cc`, which also applies the precedence:
  `element_dof_initial` wins over `element_dof_initial_specific_number` and its value,
  which win over `group_dof_initial`, which wins over
  `group_dof_initial_specific_number` and its value. A record given for one element
  always wins over a record of its group.
- The birth-step marker `ELEMENT_DOF_INITIAL_APPLIED` is written in `step_close()` in
  `top.cc` when the step has converged.
- The record is not applied when the element already has the marker, that is after its
  birth step.
- A group index needs a `group_type` record, as for the other group records. The element
  records are described in [element_dof_initial](element_dof_initial.md) and
  [element_dof_initial_specific_number](element_dof_initial_specific_number.md).

## Differences with the Professional version

- The Professional version ranks the full records before the specific ones, so a
  `group_dof_initial` of the group overrides an `element_dof_initial_specific_*` given for
  one element. The GNU lets the record of the element win. Id:
  `DOF-INITIAL-GROUP-PRECEDENCE`, see
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- A specific value record with `value_0` only is a constant field in the GNU, as the GNU
  manual states; the Professional version returns NaN. Id: `DOF-INITIAL-SPECIFIC-CONSTANT`,
  see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [element_dof_initial](element_dof_initial.md)
- [element_dof_initial_specific_number](element_dof_initial_specific_number.md)
- [element_dof_initial_specific_value](element_dof_initial_specific_value.md)
