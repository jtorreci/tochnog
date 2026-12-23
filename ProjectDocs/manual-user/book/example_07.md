# Example 7: Global mesh refinement over polynomial domain

A mesh-only model of a domain bounded by two polynomials and two vertical
lines, refined globally four times with new nodes kept on the geometry.

## Problem

This example shows that mesh refinement follows the boundaries of a
domain: when the nodes of an element edge lie on a geometry entity, the
new nodes generated on that edge are placed on the same entity. The manual
describes a domain bounded on the left and right by vertical lines at x =
0 and x = 10, at the bottom by one polynomial and at the top by another,
starting from a single four-node quadrilateral. After four global
refinements the mesh is shown.

## Model

**Geometry and mesh.** One `quad4` element on four nodes is placed on the
rectangle 0 <= x <= 10, -10 <= y <= 10; its nodes lie on the geometry
entities. The left edge is `geometry_line 0` from (0, -10) to (0, 10) and
the right edge is `geometry_line 1` from (10, -10) to (10, 10). The bottom
edge is `geometry_polynomial 0` and the top edge `geometry_polynomial 1`.
`geometry_set 0` groups all four edges.

**Materials and physics.** None. The model declares only the two space
dimensions and the mesh; it has no fields, no material group and no
unknowns.

**Records that shape the domain.** In `geometry_polynomial` in two
dimensions the values are the polynomial coefficients `c0`, `c1`, ...,
then the x-range `x0`, `x1` and the tolerance; `geometry.cc` (`geometry()`)
evaluates `y = c0 + c1 x + c2 x^2 + ...` for `x0 <= x <= x1`. The two
records of this input therefore describe:

- `lower_edge -10.0 -10.0 +1.0 -100. +100. 0.01`: y = x^2 - 10 x - 10 for
  -100 <= x <= 100, a parabola that reaches its minimum -35 at x = 5.
- `top_edge +10.0 0.0 +1.0 -0.1 -100. +100. 0.01`: y = 10 + x^2 - 0.1 x^3
  for -100 <= x <= 100, with a maximum of about 24.77 near x = 6.7.

## Input explained

The initialization part holds only `echo -no` and
`number_of_space_dimensions 2`. After `end_initia` come the four nodes and
the one `quad4` element. Four `start_define ... end_define` blocks name
the two polynomial edges and the two vertical lines; those blocks come
before the `geometry_line` and `geometry_polynomial` records that define
the entities, because the names refer to them. `geometry_set 0` combines
the four edges.

The four refinement pairs `control_mesh_refine_globally i -h_refinement`
and `control_mesh_refine_globally_geometry i -geometry_set 0` (indices 0
to 3) refine all elements once each. `refine_g.cc`
(`refine_globally()`) calls `interpolate_geometry()` for the new edge
nodes, so the new nodes stay on the polynomials and lines and the domain
shape is preserved through all four levels.

See [Input file](../input_file.md), [conventions](../conventions.md) and
[control_mesh_split](../control_mesh_split.md) for the element split and
refinement family.

## Complete input

The block below is the documented input; it is the original input and runs
as it is.

```tochnog
( Example 7. See manual. )

echo -no
number_of_space_dimensions 2
end_initia

node 1    0.0 -10.0
node 2   10.0 -10.0
node 3    0.0 +10.0
node 4   10.0 +10.0
element 1  -quad4 1 2 3 4

start_define
  lower_edge geometry_polynomial 0
end_define
start_define
  top_edge   geometry_polynomial 1
end_define
start_define
  left_edge  geometry_line 0
end_define
start_define
  right_edge geometry_line 1
end_define
start_define
  all_edges  geometry_set 0
end_define

lower_edge  -10.0 -10.0 +1.0  -100. +100.  0.01
top_edge    +10.0  0.0  +1.0  -0.1  -100. +100. 0.01
left_edge     0. -10.    0.  +10.  0.01
right_edge   10. -10.   10.  +10.  0.01
all_edges -lower_edge -top_edge -left_edge -right_edge

control_mesh_refine_globally           0  -h_refinement
control_mesh_refine_globally_geometry  0  -all_edges 

control_mesh_refine_globally           1  -h_refinement
control_mesh_refine_globally_geometry  1  -all_edges

control_mesh_refine_globally           2  -h_refinement
control_mesh_refine_globally_geometry  2  -all_edges 

control_mesh_refine_globally           3  -h_refinement
control_mesh_refine_globally_geometry  3  -all_edges

end_data
```

![Mesh after four global refinements over the polynomial domain](fig/example_07.svg)

## What to inspect in the output

The run exits 0. The mesh is written to `examp7.flavia.msh`: 289 nodes and
256 `quad4` elements. The node coordinates span x from 0 to 10 and y from
-35 to about 24.77, which are the bottom minimum and the top maximum of
the two bounding polynomials. `examp7.flavia.res` repeats the coordinates
and the element groups. There are no field results because the model has
no unknowns.

## Current result

The reference run of the input exits 0. The final mesh has 289 nodes and
256 `quad4` elements after the four global refinements, which matches the
four refinement levels described in the manual. The uniform grid in the
interior bends along the two polynomial boundaries, showing that the new
nodes follow the geometry.

## Sources

- GNU manual, chapter 4, section 4.7 ("Example 7: Global mesh refinement
  over polynomial domain").
- Source input `examp7.dat` from the 2014 GNU example set
  (`validation-suite/test-2014/test/examp7.dat`).
- Mesh size and coordinate ranges from the documented run:
  `examp7.flavia.msh`.
