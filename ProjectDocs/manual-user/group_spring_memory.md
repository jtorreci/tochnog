# group_spring_memory

Selects the memory model of the springs in an element group.

**Status:** complete

## Description

`group_spring_memory` is accepted and stored for an element group. The spring element in `spring.cc` (`spring()`) does not read the value. The elongation is always the relative displacement projected on a fixed direction, as described in [group_spring_direction](group_spring_direction.md), so the spring force is linear in that elongation and is the same for every value of `group_spring_memory`.

The record is defined in `db_records.cc` (`GROUP_SPRING_MEMORY`) with item type `INTEGER`, length 1, data class `SPRING`, required record `GROUP_TYPE`, and one value per element group.

Use the record when an input file from the GNU manual or from the Professional version contains it. It runs without changing the spring force.

## Syntax

```
group_spring_memory <index> <memory_type>
```

`index` is the element group. `memory_type` is an option word: `-updated_linear`, `-total_linear` or `-updated`.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Element group number. |
| `memory_type` | Option word: `-updated_linear`, `-total_linear` or `-updated`. No default; the value is required. The calculation ignores it. |

## Example

A `-spring2` element with `group_spring_memory 0 -total_linear`. The spring force follows the displacement projected on `group_spring_direction`.

```tochnog
(
A spring2 element with group_spring_memory -total_linear.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
end_initia
node 1 0. 0.
node 2 1. 0.
element 1 -spring2 1 2
group_type 0 -spring
group_spring_memory 0 -total_linear
group_spring_direction 0 1.0 0.0
group_spring_stiffness 0 10.
bounda_dof 1 1 -velx -vely
bounda_time 1 0.
bounda_dof 2 2 -velx
bounda_time 2 0.1
bounda_dof 3 2 -vely
bounda_time 3 0.
control_timestep 10 1.0 1.
end_data
```

## Notes

The parser accepts any registered option word for `memory_type` and does not check it against the three names listed above.

The GNU manual describes `-updated` as geometrically nonlinear for large spring rotations. The code keeps the spring direction fixed for all values, so the axis does not rotate and the force does not depend on the memory model.

## Differences with the Professional version

No known differences.

## See also

- [group_spring_direction](group_spring_direction.md)
- `group_spring_stiffness`
- [group_spring_stiffness_nonlinear](group_spring_stiffness_nonlinear.md)

## History

- The spring elongation was changed to the signed displacement projected on a fixed direction, which removed the dependence on the memory value.
