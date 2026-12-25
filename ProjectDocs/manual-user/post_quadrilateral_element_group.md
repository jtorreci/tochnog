# post_quadrilateral_element_group

Restricts the sample points of a `post_quadrilateral` patch to the elements of one element group.

**Status:** complete

## Description

`post_quadrilateral` defines a patch by four corner points; the dofs on the
patch are sampled on a grid of the reference square and averaged. The
computation is in `post()` in `post.cc`.

`post_quadrilateral_element_group` limits the search for the element that
holds a sample point to the elements of one element group. Sample points
that lie outside the group's elements are skipped, and the average is taken
over the sample points that were found. It is useful when groups overlap
and the value of one group is wanted on a patch that crosses a group
boundary.

The record has the index of the `post_quadrilateral` record that it steers.
Without it, or at another index, every active element is searched. It can
only be given with a `post_quadrilateral` at the same index; the input
check `input_check_required` in `input.cc` stops otherwise, unless
`check_combination -no` is given.

## Syntax

```
post_quadrilateral               <index> <x0> <y0> <x1> <y1> <x2> <y2> <x3> <y3>
post_quadrilateral_element_group <index> <element_group>
```

For three space dimensions each corner has a `z` value as well.

## Parameters

| Parameter | Meaning |
| --- | --- |
| `<index>` | Index of the `post_quadrilateral` record whose sample points are restricted. |
| `<element_group>` | Number of the element group in which each sample point is searched. |

## Example

A unit square sampled over the square itself, restricted to group 0:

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
bounda_dof 0 1 -velx
bounda_dof 1 3 -velx
bounda_dof 2 1 -vely
bounda_dof 3 2 -vely
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 1
bounda_time 2 0 0 1 0
bounda_time 3 0 0 1 0
post_quadrilateral 0 0 0 1 0 0 1 1 1
post_quadrilateral_element_group 0 0
control_timestep 0 1 1
target_item 0 -post_quadrilateral_dof 0 -velx
target_value 0 0.5 1.e-9
end_data
```

The corners (0, 0), (1, 0), (0, 1) and (1, 1) are the corners of the
element, which is in group 0. The mean `velx` over the patch is 0.5, the
mean of the four nodal values 0, 0.3333, 1 and 0.6667.

## Output

`post_quadrilateral_dof` is written at the same index with one value per
nodal dof, in the order of `dof_label`. When no sample point is found, the
record is written with zeros.

## Notes

- The corners are given in the node order of a quad4: the corner at the
  lower left of the reference square, the lower right, the upper left and
  the upper right. The patch is mapped bilinearly from the reference square,
  so any convex quadrilateral can be given.
- A sample point is located as a [post_point](post_point.md) with the
  default search settings: tolerance `1.e-3` and the node coordinates at the
  start of the calculation. The records `post_point_eps_iso` and
  `post_point_node_type` do not apply to a patch.
- The number of sample points per direction is the value of
  `post_quadrilateral_n`, 5 by default.
- The values at the sample points are averaged with the Gauss weights of the
  reference square. For a rectangle this is the area mean; for a strongly
  sheared patch the weights are those of the reference square.

## Differences with the Professional version

No known differences.

## See also

- [post_point_element_group](post_point_element_group.md)
- [post_point](post_point.md)
