# element_dof_initial

Gives an element the past value of its unknowns for its birth step.

**Status:** complete

## Description

An element that comes to live in a step assumes that its unknowns had a value in the past, and the transient inertia term (mass, heat capacity, water storage) of that step integrates from that past value. `element_dof_initial` sets the past value for one element. Without it the past value is 0 for a newly born element.

The record is useful for phased analyses and for initial conditions. A conduction element that is born in a region at temperature T0, for example, gets `T0` as its past temperature: its capacity term then integrates `C*(T - T0)/dt` instead of `C*(T - 0)/dt`, so the element starts from the field you give instead of from zero.

The record gives one value per dof of the element, in the order of `dof_label`, and the value is the same at every node of the element. When fewer values than dofs are given, the last value is used for the remaining dofs; one value therefore sets the same past value on every dof. Only the birth step uses the record: the program marks the element as initialised at the end of that step, and the following steps continue from the regular state of the element.

The records of an element win over the records of its group. The order of precedence is: `element_dof_initial`, then [element_dof_initial_specific_number](element_dof_initial_specific_number.md) with [element_dof_initial_specific_value](element_dof_initial_specific_value.md), then [group_dof_initial](group_dof_initial.md), then the group specific records. When `element_dof_initial` is given for an element, its specific records and the group records are ignored.

## Syntax

```
element_dof_initial <element> <v_0> <v_1> ...
```

The record is indexed by an element number. The values that follow are the past values of the dofs of the element, in the order of `dof_label`.

## Parameters

| Parameter | Meaning |
|---|---|
| `element` | Element number. |
| `v_i` | Past value of the dof with number `i` in the order of `dof_label`; for example the temperature in a conduction analysis, one value per velocity component in a mechanical analysis. If fewer values than dofs are given, the last value is used for the remaining dofs, so a single value is the same past value on every dof. |

## Example

A 1D conduction bar of two nodes with a prescribed temperature of 1 at the left node, lumped inertia and `element_dof_initial 1 0.4` on its only element. The capacity term of the step integrates from the past temperature 0.4, so the right node reaches the dynamic equilibrium `(1 - T) = (T - 0.4)`, that is `T = 0.7`.

```tochnog
echo -no
number_of_space_dimensions 1
condif_temperature
end_initia
inertia_apply -yes
node 1  0
node 2  1
element 1  -bar2 1 2
element_dof_initial 1 0.4
bounda_dof   0  1 -temp
bounda_time  0  1.
group_type 0  -condif
group_condif_density 0  1.0
group_condif_capacity 0  2.
group_condif_conductivity 0  1.
control_timestep   0  1. 1.0
end_data
```

Look at the `node_dof` line of node 2 in the `.dbs` file: the past value 0.4 gives 0.7 after one step.

```
node_dof  2  0.7
```

## Notes

- The record is applied in `general()` in `general.cc`, in the inertia term of the element: the term uses `past_dof` in place of the step-old value, `weight * inertia * (new_dof - past_dof) / dtime`. Only the unknowns with an inertia term feel the record, and the inertia terms exist only with `inertia_apply -yes` (default `-no`), see [inertia_apply](inertia_apply.md).
- The record applies in the birth step only: every iteration of that step sees the same initial field, and the markers `ELEMENT_DOF_INITIAL_APPLIED` are written by `step_close()` in `top.cc` when the step has converged.
- `ELEMENT_DOF_INITIAL` in `db_records.cc` is a double precision record of the `ELEMENT` class with variable length. Its values are used one per dof in `dof_label` order, and the last value is reused for the remaining dofs.
- For a past field that varies in space use the specific records, [element_dof_initial_specific_number](element_dof_initial_specific_number.md) and [element_dof_initial_specific_value](element_dof_initial_specific_value.md).

## Differences with the Professional version

- Precedence: this program ranks the records of an element before the records of its group (element full, element specific, group full, group specific). The Professional ranks the full records first, so its `group_dof_initial` beats `element_dof_initial_specific_number` with `_value` (row `DOF-INITIAL-GROUP-PRECEDENCE`). Every other combination agrees.
- The constant past field and the linear past field of the specific records are described on [element_dof_initial_specific_number](element_dof_initial_specific_number.md).

## See also

- [element_dof_initial_specific_number](element_dof_initial_specific_number.md)
- [element_dof_initial_specific_value](element_dof_initial_specific_value.md)
- [group_dof_initial](group_dof_initial.md)
- [inertia_apply](inertia_apply.md)
