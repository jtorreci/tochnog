# element_spring_strain

Stores the accumulated elongation of a spring element in its spring direction.

**Status:** complete

## Description

This output record holds the spring elongation accumulated over the calculation when
`group_spring_stiffness_nonlinear` supplies the spring stiffness. For a `-spring2` element the increment is
the relative displacement of its two nodes projected onto the spring direction. Despite its name, the value
is a length, not a length increase divided by initial length.

The record is written by the nonlinear-stiffness update for each such spring element and can be read with
`target_item` or requested through the usual printing controls.

## Syntax

```
target_item index -element_spring_strain element 0
```

The final zero selects the only component. An optional `target_value` with the same index checks the result.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer target index shared with an optional `target_value`. |
| `element` | One-based spring element number. |
| `0` | Component zero; the record contains one floating-point value per spring element. |

## Example

The right node of a unit spring moves one unit in its axial direction. The stored elongation is therefore 1.

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
end_initia
node 1 0
node 2 1
element 1 -spring2 1 2
group_type 0 -spring
group_spring_stiffness_nonlinear 0 0. 1. 1. 1.
group_spring_direction 0 1.
group_spring_plasti 0 0.5
bounda_dof 1 1 -velx
bounda_dof 2 2 -velx
bounda_time 2 0. 1. 1. 1.
control_timestep 10 0.1 1.
target_item 1 -element_spring_strain 1 0
target_value 1 1. 1.e-10
end_data
```

The target check reads the accumulated spring elongation.

## Output

One floating-point elongation value is stored per spring element. The related `element_spring_force` record
stores the spring force and is capped independently by `group_spring_plasti`.

## Notes

`db_records.cc` defines this as a print-only element record. `spring.cc` `spring()` computes and writes it in the branch that evaluates
`group_spring_stiffness_nonlinear`.

## Differences with the Professional version

None known.

## See also

- `group_spring_stiffness_nonlinear`
- `group_spring_direction`
- `group_spring_plasti`
