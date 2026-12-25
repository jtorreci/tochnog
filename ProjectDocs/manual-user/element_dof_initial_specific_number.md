# element_dof_initial_specific_number

Names the one dof whose past value the specific value record gives to an element.

**Status:** complete

## Description

`element_dof_initial_specific_number` and [element_dof_initial_specific_value](element_dof_initial_specific_value.md) give one element a past value for one dof. They work like [element_dof_initial](element_dof_initial.md): an element that comes to live in a step assumes that the named dof had this value in the past, and the transient inertia term of its birth step (heat capacity, mass, water storage) integrates from it. After the birth step the element continues from its regular state.

Unlike `element_dof_initial`, which gives the same past value to every node of the element, the specific record gives a field that can vary linearly in space:

```
value(x) = value_0 + grad_x * x + grad_y * y + grad_z * z
```

The field is evaluated at the coordinates of each node of the element, so the nodes start from different past values. This is useful for an initial temperature, pore pressure or velocity field that changes over the region of the element.

The two records belong together: the number names the dof (a dof label of the calculation, for example `-temp`), the value gives the field. A number without a value, or a dof that the calculation does not have, is an input error. When the element also has `element_dof_initial`, that record is used and the specific records are ignored; they in turn win over the group records [group_dof_initial](group_dof_initial.md) and `group_dof_initial_specific_number` / `group_dof_initial_specific_value`.

## Syntax

```
element_dof_initial_specific_number <element> <dof_label>
element_dof_initial_specific_value  <element> <value_0> [<grad_x> <grad_y> <grad_z>]
```

The number record is indexed by an element number and holds one value: the label of the dof, written with its minus sign as in `dof_label`.

## Parameters

| Parameter | Meaning |
|---|---|
| `element` | Element number; the index of both records. |
| `dof_label` | Label of the dof whose past value is given, for example `-temp`, `-velx` or `-sigxx`. It must be one of the unknowns of the calculation. |

## Example

A 1D conduction bar of two nodes with a prescribed temperature of 1 at the left node and lumped inertia. The past temperature field is `0.1 + 0.8 x`, so the right node at x = 1 starts from 0.9 and the left node from 0.1. The dynamic equilibrium `(1 - T) = (T - 0.9)` gives 0.95 at the right node.

```tochnog
echo -no
number_of_space_dimensions 1
condif_temperature
end_initia
inertia_apply -yes
node 1  0
node 2  1
element 1  -bar2 1 2
element_dof_initial_specific_number 1 -temp
element_dof_initial_specific_value 1 0.1 0.8
bounda_dof   0  1 -temp
bounda_time  0  1.
group_type 0  -condif
group_condif_density 0  1.0
group_condif_capacity 0  2.
group_condif_conductivity 0  1.
control_timestep   0  1. 1.0
end_data
```

Look at the `node_dof` line of node 2 in the `.dbs` file: the past value 0.9 at that node gives 0.95 after one step.

```
node_dof  2  0.95
```

## Notes

- The records are read in `general()` in `general.cc` at every iteration of the birth step. The dof label is matched against `dof_label`; the field is evaluated at the coordinates of the nodes of the element; the past value is used in the inertia term in place of the step-old value.
- The birth step is the first step in which the element is present. `step_close()` in `top.cc` marks the element as initialised (`ELEMENT_DOF_INITIAL_APPLIED`) when that step has converged, so a second step integrates from the regular state.
- The precedence order is `element_dof_initial`, then the element specific records, then `group_dof_initial`, then `group_dof_initial_specific_number` with `group_dof_initial_specific_value`.
- `ELEMENT_DOF_INITIAL_SPECIFIC_NUMBER` in `db_records.cc` is an integer record of the `ELEMENT` class with one value; `ELEMENT_DOF_INITIAL_SPECIFIC_VALUE` is a double precision record of the `ELEMENT` class with variable length up to `1+MDIM` values (4).
- The number of gradient values of the value record is described on [element_dof_initial_specific_value](element_dof_initial_specific_value.md).

### Input errors

- A specific number without a specific value stops the run with `Error: element_dof_initial_specific_value is missing for element : <element>` and then `Error detected for data item : element_dof_initial_specific_number`.
- A dof that is not one of the unknowns of the calculation is an input error (`I do not know : -temp` for a temperature label in a purely mechanical run, or `Error detected for data item : element_dof_initial_specific_number` from the check in `general()`).

## Differences with the Professional version

- `value_0` alone, a constant past field, is accepted and used here; the Professional stops with a NaN in `node_dof` (row `DOF-INITIAL-SPECIFIC-CONSTANT`). The manual allows the constant field.
- A gradient count other than 0 or the number of space dimensions stops the run here with an input error naming `element_dof_initial_specific_value`; the Professional gives a NaN (row `DOF-INITIAL-SPECIFIC-CONSTANT`).
- Precedence: the element records win over the group records here; in the Professional `group_dof_initial` beats the element specific records (row `DOF-INITIAL-GROUP-PRECEDENCE`).

## See also

- [element_dof_initial_specific_value](element_dof_initial_specific_value.md)
- [element_dof_initial](element_dof_initial.md)
- [group_dof_initial](group_dof_initial.md)
- [inertia_apply](inertia_apply.md)

## History

- The specific number and value records were added in F5 T2 V6 (2026-11) against the Professional 02-08-2026 probes.
