# post_point_move

Makes a post point follow the material particle: its coordinates are updated at every time step with the interpolated velocity times the step.

**Status:** complete

## Description

`post_point_move` makes a post point follow the material particle instead of
staying at its initial coordinates. After the solution of each time step the
velocity at the post point is interpolated from the nodal velocities, and the
post point coordinates are advanced by that velocity times the time step. The
record has no index and is read by `post()` in `post.cc`; the switch is
`POST_POINT_MOVE` in `db_records.cc`. It is useful to track the history of a
material point in large-deformation problems.

The model needs `materi_velocity` initialized (the velocity dofs) and at least
one [post_point](post_point.md) record.

## Syntax

```
post_point_move -yes
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `-yes` | Update each post point coordinate every step with the interpolated velocity. |
| `-no` | Keep the post points at their initial coordinates (default). |

## Example

A post point at (0.25, 0.25) in a unit square that moves rigidly with
`-velx` = 1 for two steps of 0.1:

```tochnog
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
group_materi_elasti_young 0 1
group_materi_elasti_poisson 0 0
group_materi_memory 0 -total_linear
bounda_dof 0 -all -velx
bounda_dof 1 -all -vely
bounda_time 0 1.
bounda_time 1 0.
post_point 0 0.25 0.25
post_point_move -yes
control_timestep 0 0.1 0.2
target_item 0 -post_point 0 0
target_value 0 0.45 1.e-6
end_data
```

The post point starts at x = 0.25 and follows the uniform velocity 1 during
the two steps of 0.1, so its x coordinate becomes 0.45. The target checks
that coordinate; the run ends with `CPU time` and no error.

## Output

The updated coordinates are written back to the `post_point` record at each
step in which the point was found and a time step size (`dtime`) is
available; `post_point_dof` is the interpolated solution at the moved point.

## Notes

- `post_point_move` updates the coordinates after the step, so the reported
  `post_point_dof` of a step is evaluated at the post point position before
  that step's advance.
- The advance uses the velocity interpolated at the post point and the time
  step of the step just closed.
- Without `materi_velocity`, or without a `post_point` record, the switch has
  no effect.

## Differences with the Professional version

No known differences.

## See also

- [post_point](post_point.md)
- [post_point_eps_iso](post_point_eps_iso.md)
- [post_point_node_type](post_point_node_type.md)
