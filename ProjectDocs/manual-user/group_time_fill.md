# group_time_fill

Activates an element group while its material is gradually filled in.

**Status:** complete

## Description

`group_time_fill` combines the active window of [group_time](group_time.md) with a linear filling factor. The elements are active from `birth_empty` to `death`, with the same rule as `group_time`: at `t = 0` when `birth_empty = 0`, and otherwise for `birth_empty < t <= death`. The filling factor `f` is evaluated at the end of the step, at `t = time_current + dtime`: it is 0 while `t <= birth_empty`, rises linearly to 1 at `birth_filled`, and is 1 from `birth_filled` on.

The factor scales the density, and with it the mass and the gravity load. It also scales the total pore pressure acting on the skeleton, both for the groundflow pressure unknown and for a static phreatic level. Plasticity is ignored while `f < 1`; it becomes active in the step that reaches `birth_filled`.

The record is defined in `db_records.cc` (`GROUP_TIME_FILL`) with item type `DOUBLE_PRECISION`, length 3, data class `GROUP_TIME`, required record `GROUP_TYPE`, and one record per element group. It is read in `group.cc` by `group_time_alive()` and `group_time_fill_factor()`. The `elem()` routine in `elem.cc` uses only `group_time_alive()` for the active window; the filling factor is used in `materi.cc` (`get_materi_density()` and `materi()`) and in `plasti.cc` (`plasti_rule()`), not in `elem()`.

## Syntax

```
group_time_fill <index> <birth_empty> <birth_filled> <death>
```

`index` is the element group. `birth_empty` is the start of the filling interval, `birth_filled` is the time at which the factor reaches 1, and `death` is the last active time. All three values are required.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Element group number. |
| `birth_empty` | DOUBLE, time; the group is inactive before this time and the filling factor is 0 up to it. |
| `birth_filled` | DOUBLE, time; the filling factor reaches 1 here. It should be larger than `birth_empty`. |
| `death` | DOUBLE, time; the group remains active through this time. Use a large value such as `1.e20` for no death. |

## Example

A quad4 element with `group_time_fill 0 0. 1. 100.`. In the step that ends at `t = 0.5` the filling factor is 0.5, so the density and the gravity load are half of their full values.

```tochnog
(
A quad4 element whose density grows from zero during filling.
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
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
group_materi_density 0 1.
group_time_fill 0 0. 1. 100.
force_gravity 0 -10.
bounda_dof 0 -ra 1 2 -ra -velx -vely
bounda_dof 1 -ra 3 4 -ra -velx
control_timestep 0 0.5 1.
end_data
```

## Notes

If both `group_time` and `group_time_fill` are present for a group, `group_time` supplies the active window and `group_time_fill` still supplies the filling factor.

The total pore pressure is scaled in `materi.cc` (`materi()`) for groups with the groundflow pressure unknown and for groundflow groups with a static phreatic level.

## Differences with the Professional version

No known differences.

## See also

- [group_time](group_time.md)
- [global_node_dof_empty](global_node_dof_empty.md)
- `group_materi_density`
- `groundflow_phreatic_level_static`
