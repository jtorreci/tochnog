# global_element_dof_from_node_dof

Controls whether elements without an input `element_intpnt_dof` record start their integration-point state from the nodal `node_dof` values or from zero.

**Status:** complete

## Description

With `global_element_dof_apply -yes`, which is the default, each element keeps its own state (strains, stresses, history variables) at its integration points in `element_intpnt_dof`. When the input gives no `element_intpnt_dof` record for an element, this record decides where its integration-point state starts:

- `-yes`: the state starts from the `node_dof` values of the element nodes, interpolated to the integration points. Use it when an initial stress, strain or history field is given in `node_dof`.
- `-no` (default): the state starts at zero.

The record has no effect with `global_element_dof_apply -no`, where the elements use the averaged nodal values, and no effect for an element that has its own `element_intpnt_dof` record in the input.

With `-no`, a `control_reset_dof` of a state dof also reaches the integration points of the elements that start at zero: the reset value is evaluated at the coordinates of every integration point of such an element whose nodes are all selected. With `-yes`, the reset reaches the integration points through the nodal values of the first time step.

## Syntax

```
global_element_dof_from_node_dof switch
```

`switch` is `-yes` or `-no`. The record takes no index.

The record is defined as `GLOBAL_ELEMENT_DOF_FROM_NODE_DOF` in `db_records_initialize()` in `db_records.cc`: INTEGER, one value, no index. `top()` in `top.cc` reads it at the start of the calculation and marks each element without an `element_intpnt_dof` record as initialised at zero when the switch is `-no`. `data()` in `data.cc` reads it again in the `control_reset_dof` path.

## Parameters

| Parameter | Meaning |
|---|---|
| `switch` | `-no` (default): the integration-point state of an element without `element_intpnt_dof` starts at zero. `-yes`: it starts from the nodal `node_dof` values, interpolated to the integration points. |

## Example

```tochnog
(
One quad4 with initial stresses in node_dof and no element_intpnt_dof.
The record -yes takes the nodal stresses as the start of the integration points.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
node_dof 1 0. 0. 0. 0. -10. 1. 0. -20. 0. -5.
node_dof 2 0. 0. 0. 0. -10. 1. 0. -20. 0. -5.
node_dof 3 0. 0. 0. 0. -12. 1. 0. -22. 0. -5.
node_dof 4 0. 0. 0. 0. -12. 1. 0. -22. 0. -5.
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
bounda_dof 0 1 -velx -vely
bounda_dof 2 2 -velx -vely
bounda_dof 3 3 -velx -vely
bounda_dof 1 4 -velx
bounda_time 1 0.01
global_element_dof_from_node_dof -yes
control_timestep 0 1. 1.
end_data
```

At the end of the step node 1 still holds the input `sigxx` -10 from its `node_dof` record. With `-no` the integration points would start at zero stress instead.

## Notes

- The switch is stored in the `.dbs` database under the name `global_element_dof_from_node_dof`.
- With `-yes` an element without `element_intpnt_dof` stays marked as not initialised, so `elem()` in `elem.cc` interpolates its state from the nodal values at the integration points while that marker is 0.

## Differences with the Professional version

No known differences.

## See also

- [global_element_dof_apply](global_element_dof_apply.md)
- [element_intpnt_dof](element_intpnt_dof.md)
- [control_reset_dof](control_reset_dof.md)

## History

- The default became `-no`, as in the Professional version (`C100`, 2026-11-03). Before, the program behaved as `-yes`.
