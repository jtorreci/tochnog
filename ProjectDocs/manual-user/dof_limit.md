# dof_limit

Limits the value of every nodal unknown to a lower and an upper bound.

**Status:** complete

## Description

`dof_limit` gives an allowed range for the value of each nodal unknown of the model. After every nodal update the value of an unknown that falls below its lower bound or above its upper bound is set back to that bound. It keeps a field inside its physical range: a temperature or a saturation that must not overshoot, a velocity that must not exceed a maximum, or a stress component with a known limit.

The record is read in `dof.cc` (`dof_limit_clamp()` and `dof_limit_apply()`); its definition is `DOF_LIMIT` in `db_records.cc`.

## Syntax

```
dof_limit <lower_0> <upper_0> <lower_1> <upper_1> ...
```

The record has no index. It holds one lower and one upper value per nodal unknown of the model, in the order of the unknowns. That order follows from the initialization records: for example `materi_velocity` adds `velx` and `vely`, `materi_displacement` adds `disx` and `disy`, `materi_stress` adds the stress components and `condif_temperature` adds `temp`. The record must hold exactly two values per unknown; any other count stops the run with `Problem reading : dof_limit`.

## Parameters

| Parameter | Meaning |
|---|---|
| `lower_i` | Lower bound of the i-th unknown of the model. |
| `upper_i` | Upper bound of the i-th unknown of the model. |

A value below `lower_i` becomes `lower_i`; a value above `upper_i` becomes `upper_i`. Give a wide range such as `-1.e20 1.e20` for an unknown that needs no limit.

## Example

Three `-quad4` elements in a row with the heat equation, temperature 0 prescribed at the left end and 100 at the right end, limited to the range 10 to 40. The model has one unknown, `temp`, so the record has one pair.

```tochnog
echo -no
number_of_space_dimensions 2
condif_temperature
end_initia
node 1 0 0
node 2 1 0
node 3 2 0
node 4 3 0
node 5 0 1
node 6 1 1
node 7 2 1
node 8 3 1
element 1 -quad4 1 2 5 6
element 2 -quad4 2 3 6 7
element 3 -quad4 3 4 7 8
group_type 0 -condif
group_condif_density 0 1.
group_condif_capacity 0 1.
group_condif_conductivity 0 1.
bounda_dof 0 -ra 1 5 -ra -temp
bounda_time 0 0.
bounda_dof 1 -ra 4 8 -ra -temp
bounda_time 1 100.
dof_limit 10. 40.
control_timestep 0 1. 1.
target_item 1 -node_dof 1 -temp
target_value 1 10. 1.e-6
target_item 2 -node_dof 2 -temp
target_value 2 33.333333333333 1.e-6
target_item 3 -node_dof 4 -temp
target_value 3 40. 1.e-6
end_data
```

Look at the `node_dof` lines of the `.dbs` file: node 1 is 10 (prescribed 0, clamped up), node 2 is 33.333 (the free value, inside the range), node 3 is 40 (the free value 66.667, clamped down) and node 4 is 40 (prescribed 100, clamped down).

```
node_dof  1  10
node_dof  2  33.3333333333
node_dof  3  40
node_dof  4  40
```

Without the `dof_limit` record the four values are 0, 33.333, 66.667 and 100.

## Notes

### Where and when the clamp acts

- `dof_limit_clamp()` is called in `parallel_new_dof_diagonal()` in `dof.cc` after the solved and updated values are stored and before the integrated dofs are computed, and again at the end of that routine, so a clamped velocity also limits the displacement increment (`displacement = old displacement + clamped velocity * dtime`).
- `dof_limit_apply()` in the same file clamps the final `node_dof` of every active node at the end of the time step, after the hoisted stress sync.
- Only the primary value of each unknown is clamped (`iuknwn = ipuknwn * ini.nder`). The time-derivative slot that `derivatives` adds is not clamped, and the integration point values of `element_intpnt_dof` are not clamped.
- Every nodal unknown is clamped, free and prescribed nodes alike, the solved dofs and the averaged dofs such as the stresses.

## Differences with the Professional version

- Every node is clamped after each nodal update, so the post-solve material pass of the time step sees the clamped values of a prescribed node too. The Professional clamps the free dofs before the element pass of the step and clamps every node at its end, so its element records can differ for elements with a prescribed node outside its limit. The final `node_dof` is the same in both programs. Row `DOF-LIMIT-PRESCRIBED` in [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- No other difference is known. The treatment of the time-derivative slot of `derivatives` has not been compared with the Professional.

## See also

- [bounda_dof](bounda_dof.md)
- [element_intpnt_dof](element_intpnt_dof.md)
