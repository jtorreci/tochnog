# post_point_element_group

Restricts the element search of one post point to the elements of a single element group.

**Status:** complete

## Description

`post_point_element_group` limits the search for the element that holds a
[post_point](post_point.md) to the elements of one element group. It is
useful when groups overlap, for example a group with a modified material
inside another group, and the value of one group is wanted at a point that
lies in both.

The record is read by `post()` in `post.cc`, which hands the group to
`parallel_post_point()` in the same file. It has the index of the
`post_point` record that it steers. Without it, or at another index, every
active element is searched (`post_point_search_default()` sets the search
group to `-1`). An element that carries no `element_group` record counts as
group 0. Of the elements of the group the lowest-numbered one that contains
the point is used. When no element of the group contains the point, the point
is not found and no
`post_point_dof` is written for that index.

The record can only be given with a `post_point` at the same index: the
input check `input_check_required` in `input.cc` stops when the point of
that index is missing, unless `check_combination -no` is given.

## Syntax

```
post_point_element_group <index> <element_group>
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `<index>` | Index of the `post_point` record whose search is restricted. |
| `<element_group>` | Number of the element group in which the element is searched. |

## Example

A unit square whose element belongs to group 0, with the point at the
centre restricted to group 0:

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
post_point 0 0.5 0.5
post_point_element_group 0 0
control_timestep 0 1 1
target_item 0 -post_point_dof 0 -velx
target_value 0 0.5 1.e-9
end_data
```

Element 1 is in group 0, so the point is found there and the interpolated
`velx` is 0.5. Restricted to a group without that element the same point
would not be found.

## Notes

- Only the group of the elements is restricted. The other search settings
  stay at their defaults: the isoparametric tolerance is `1.e-3` and the
  coordinates are the ones at the start of the calculation.
- [post_quadrilateral_element_group](post_quadrilateral_element_group.md)
  is the same restriction for the sample points of a `post_quadrilateral`
  patch.

## Differences with the Professional version

The search result is the same. When the point is not found, the
Professional version writes a `post_point_dof` of zeros for the index; the
GNU writes none. Row `POST-POINT-SEARCH` of
[DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [post_point](post_point.md)
- [post_point_eps_iso](post_point_eps_iso.md)
- [post_point_node_type](post_point_node_type.md)
- [post_quadrilateral_element_group](post_quadrilateral_element_group.md)
