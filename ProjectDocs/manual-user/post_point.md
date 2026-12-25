# post_point

Asks for the interpolated solution at an arbitrary point of the mesh.

**Status:** complete

## Description

`post_point` defines a point that need not be a node of the mesh. At the
close of every time step `post()` in `post.cc` searches the elements for
the one that holds the point, interpolates the nodal dofs there and writes
the result to `post_point_dof` at the same index. This gives the solution
at a gauge or at a sample point of a test, and the value can be checked
with `target_item` (`target_item <n> -post_point_dof <index> <dof>`).

The search is done by `parallel_post_point` in `post.cc` with `point_el` in
`point_el.cc`. Elements are visited in ascending element number and the
lowest-numbered active element that contains the point wins. The search
uses the default settings unless the records
[post_point_element_group](post_point_element_group.md),
[post_point_eps_iso](post_point_eps_iso.md) and
[post_point_node_type](post_point_node_type.md) are given at the same
index.

Inside the element the point is located by the shape functions and the
nodal `node_dof` values are interpolated with the shape function weights
of that position. The dofs of the new state of the step are used when they
exist, otherwise the last stored ones.

## Syntax

```
post_point <index> <x> <y> [<z>]
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `<index>` | Number of the post point. `post_point_dof` and the search setting records use the same index. |
| `<x> <y> [<z>]` | Coordinates of the point, one value per space dimension (`number_of_space_dimensions`). |

## Example

A unit square with a prescribed velocity at the upper left node and a post
point at the centre of the element:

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
control_timestep 0 1 1
target_item 0 -post_point_dof 0 -velx
target_value 0 0.5 1.e-9
end_data
```

The point lies in element 1, and the interpolated `velx` at (0.5, 0.5) is
0.5; the target confirms the value of `post_point_dof`.

## Output

`post_point_dof` is written at the same index with one value per nodal dof,
in the order of `dof_label`. When no element contains the point, no
`post_point_dof` is written for that index.

With `control_print_gid` the post points are written into the GiD mesh as a
Point mesh `PostPoint`: one node per active post point at its coordinates,
numbered after the nodes of the mesh, and one Point element per node,
numbered after the elements of the mesh, with the material number 1000 plus
the post point index. Every post point is written, also one outside the
mesh, and the post point nodes carry no nodal results.

## Notes

- The point is located with the full isoparametric map of the element, so a
  point on a node returns the nodal value.
- By default the coordinates are matched against the node coordinates at
  the start of the calculation; use
  [post_point_node_type](post_point_node_type.md) `-node` to search in the
  current mesh.
- With [post_point_move](post_point_move.md) the coordinates stored in the
  record are advanced at every step.

## Differences with the Professional version

- GiD mesh with slip surfaces: the GNU numbers the post point elements after
  the slip surface elements, so all element numbers are unique; the
  Professional numbers them after the solid mesh, on the numbers of the
  first slip elements (`POST-POINT-GID-ELEMENT-NUMBERS`, deliberate
  divergence of the project owner). Without slip surfaces both write the
  same mesh.
- Curved or distorted quad9 and hex27 elements: the GNU locates the point
  with the full isoparametric map of the element, so a point on a node
  returns the nodal value; the Professional locates it with the corner nodes
  only and then interpolates with the quadratic shape functions (`C78`,
  deliberate divergence of the project owner).
- `tet10`: the GNU interpolates with the quadratic shape functions of the
  ten nodes, the Professional linearly from the corner nodes (`TET10-PPOINT`,
  deliberate divergence of the project owner).
- `prism12` and `prism18`: the GNU interpolates with the shape functions of
  the element, the Professional linearly from the corner nodes
  (`PRISM12-POST-POINT`, `PRISM18-POST-POINT`).
- When no element contains the point, the GNU writes no `post_point_dof` for
  the index; the Professional writes a value of zeros
  (`POST-POINT-SEARCH`).

The rows `POST-POINT-GID-ELEMENT-NUMBERS`, `C78`, `TET10-PPOINT`,
`PRISM12-POST-POINT`, `PRISM18-POST-POINT` and `POST-POINT-SEARCH` of
[DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [post_point_move](post_point_move.md)
- [post_point_element_group](post_point_element_group.md)
- [post_point_eps_iso](post_point_eps_iso.md)
- [post_point_node_type](post_point_node_type.md)
