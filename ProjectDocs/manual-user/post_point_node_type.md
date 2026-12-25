# post_point_node_type

Selects which node coordinates are used to locate a post point.

**Status:** complete

## Description

`post_point_node_type` chooses the geometry in which the element of a
[post_point](post_point.md) is searched: the node coordinates at the start
of the calculation or the current node coordinates.

- `-node_start_refined` (default): the coordinates of the mesh at the start
  of the calculation, after the refinement of the mesh. The point refers to
  the material that was at that place at the start.
- `-node`: the coordinates that the nodes have now. In a calculation whose
  mesh follows the material (`mesh -follow_material`) the point refers to
  the material that is at that place now.

Any other value stops the run with an input error for the record.

During a step the node coordinates change only when the mesh option
`-follow_material` is given for the dimension (`mesh -follow_material
-follow_material`). `materi_displacement` forces the mesh option
`-fixed_in_space`, so in such a model `-node` and `-node_start_refined`
give the same result.

The record is read by `post()` in `post.cc`, which rejects any other value
with `db_error()`. It has the index of the `post_point` record that it
steers and can only be given with a `post_point` at the same index; the
input check `input_check_required` in `input.cc` stops otherwise, unless
`check_combination -no` is given.

## Syntax

```
post_point_node_type <index> <node_type>
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `<index>` | Index of the `post_point` record whose search geometry is set. |
| `<node_type>` | `-node_start_refined` (default) for the node coordinates at the start of the calculation, or `-node` for the current node coordinates. |

## Example

A unit square whose mesh follows the material, with a post point beyond the
initial right edge:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_stress
end_initia
mesh -follow_material -follow_material
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 1
group_materi_elasti_poisson 0 0
group_materi_memory 0 -updated_linear
bounda_dof 0 1 -velx
bounda_dof 1 3 -velx
bounda_dof 2 1 -vely
bounda_dof 3 2 -vely
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0.1
bounda_time 2 0 0 1 0
bounda_time 3 0 0 1 0
post_point 0 1.05 0.5
post_point_node_type 0 -node
control_timestep 0 1 1
target_item 0 -post_point_dof 0 -velx
target_value 0 0.0518744580887 1.e-9
end_data
```

The right edge of the square moves beyond x = 1 during the step, so the
point at (1.05, 0.5) lies in the deformed element and is found there with
`velx` 0.0518744580887. With `-node_start_refined` the point lies outside
the initial square and no `post_point_dof` is written.

## Notes

- The search geometry is the element geometry of the step; the interpolated
  values are the nodal dofs of that step.
- A point found with `-node` is at the current position of a material
  particle, so its value changes with the deformation of the mesh.

## Differences with the Professional version

- The Professional version gives the `-node_start_refined` result for
  `-node` as well. The GNU follows the manual; this is a deliberate
  divergence of the project owner.
- When the point is not found, the Professional writes a `post_point_dof` of
  zeros; the GNU writes none.

Both are the row `POST-POINT-SEARCH` of
[DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [post_point](post_point.md)
- [post_point_element_group](post_point_element_group.md)
- [post_point_eps_iso](post_point_eps_iso.md)
- [post_point_move](post_point_move.md)
