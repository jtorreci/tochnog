# post_point_eps_iso

Sets the tolerance on the isoparametric position of a post point inside an element.

**Status:** complete

## Description

`post_point_eps_iso` sets the tolerance on the isoparametric position with
which an element accepts a [post_point](post_point.md). The record is read
by `post()` in `post.cc` and handed to the search; the default is `1.e-3`.
Increasing it, for example to `0.1`, lets a point on the border of the mesh
or just outside the mesh be found.

The tolerance is compared with the position of the point in the element, in
`point_el` in `point_el.cc`: the area coordinates of a triangle or
four-node tetrahedron and the isoparametric coordinates of a quadrilateral,
hexahedron or prism must not exceed the element by more than `eps`, and the
distance from the point to the element must be at most `eps` times the
largest size of the element.

The point is located by minimizing its distance to the element, so an
accepted point outside the element is projected onto the closest point of
the element, and the interpolated value is the value at that point.

The record has the index of the `post_point` record that it steers and can
only be given with a `post_point` at the same index; the input check
`input_check_required` in `input.cc` stops otherwise, unless
`check_combination -no` is given.

## Syntax

```
post_point_eps_iso <index> <eps>
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `<index>` | Index of the `post_point` record whose tolerance is set. |
| `<eps>` | Tolerance on the isoparametric position of the point, default `1.e-3`. |

## Example

A post point just outside the unit square, accepted with a tolerance of
0.1:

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
post_point 0 1.01 0.5
post_point_eps_iso 0 0.1
control_timestep 0 1 1
target_item 0 -post_point_dof 0 -velx
target_value 0 0.5 1.e-9
end_data
```

The unit square ends at x = 1, so the point at x = 1.01 lies outside it.
With the record the point is accepted, projected onto the edge at
(1, 0.5) and `velx` is 0.5 there; with the default tolerance the point is
not found and no `post_point_dof` is written.

## Notes

- A `post_quadrilateral` patch always uses the default tolerance `1.e-3`
  for its sample points.
- A large tolerance makes a point far outside the mesh return the value at
  the nearest border point, which can hide an input error in the point
  coordinates.

## Differences with the Professional version

- The Professional version accepts the record but does not apply it: it
  does not find the point beyond the mesh with `0.1` either. The GNU follows
  the manual; this is a deliberate divergence of the project owner.
- When the point is not found, the Professional writes a `post_point_dof` of
  zeros; the GNU writes none.

Both are the row `POST-POINT-SEARCH` of
[DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [post_point](post_point.md)
- [post_point_element_group](post_point_element_group.md)
- [post_point_node_type](post_point_node_type.md)
