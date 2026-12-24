# Example 15: Generation of two holes in a 2D mesh

A mesh-only example that refines a square, splits it into triangles and
deletes two circular holes from the mesh.

## Problem

The example demonstrates mesh manipulation. The start is a single
four-node quadrilateral of size 1 by 1. After four global refinements and
splitting the quadrilaterals into 3-node triangles, two circular holes are
taken out of the mesh. The manual notes that remeshing gives more nicely
shaped elements afterwards. The input checks that the node created at the
corner of the refined mesh is still present.

## Model

**Geometry and mesh.** A unit square from 0 to 1 in x and y with four
nodes and one `quad4` element. Four global `h_refinement` passes (control
indices 1 to 4) give a 16 by 16 grid of 256 `quad4` elements on 289
nodes. `control_mesh_split 10 -yes` replaces each quadrilateral by four
triangles around a new centre node (`control_mesh_split` in
`control_mesh_split.md`), giving 1024 `tria3` elements and 545 nodes. The
two holes are `geometry_point 1` at (0.3, 0.3) with tolerance 0.2 and
`geometry_point 2` at (0.7, 0.6) with tolerance 0.1: in `geometry.cc`
(`geometry()`) the tolerance of a point is its radius. `delete_geom()` in
`delete.cc` removes the nodes and elements of the two
`control_mesh_delete_geometry` records. The final mesh has 507 nodes and
913 `tria3` elements.

**Materials and physics.** None. The model declares only the two space
dimensions and the mesh; it has no fields, material groups or unknowns.

**Check.** `target_item 0 -node 545 0` with `target_value 0 0.96875
1.e-5` checks the x-coordinate of node 545 of the database. Node 545 is
the centre node that the split added to the last quadrilateral; it lies at
(0.96875, 0.96875), outside both holes. This target remains in the input
and is met.

## Input explained

The initialization part holds only `echo -no` and
`number_of_space_dimensions 2`. The unit square element follows. Two
`geometry_point` records describe the holes and four `geometry_line`
records describe the outer boundary with tolerance 1.e-4.

The refinement and mesh operations follow in order: four
`control_mesh_refine_globally ... -h_refinement` records, then
`control_mesh_split 10 -yes`, then two `control_mesh_delete_geometry`
records at indices 20 and 30. The target records check the presence of the
last split node. See [Input file](../input_file.md),
[conventions](../conventions.md), [control_mesh_split](../control_mesh_split.md)
and [check_target](../check_target.md).

## Complete input

The block below is the documented input; it is the original input and runs
as it is, including its target records.

```tochnog
(Example 15. See manual)

echo -no
number_of_space_dimensions 2
end_initia

node 1  0 0
node 2  1 0
node 3  0 1
node 4  1 1
element 1  -quad4 1 2 3 4

geometry_point 1  0.3 0.3 0.2
geometry_point 2  0.7 0.6 0.1
geometry_line 1  0. 0. 1. 0. 1.e-4
geometry_line 2  1. 0. 1. 1. 1.e-4
geometry_line 3  1. 1. 0. 1. 1.e-4
geometry_line 4  0. 1. 0. 0. 1.e-4

control_mesh_refine_globally  1  -h_refinement
control_mesh_refine_globally  2  -h_refinement
control_mesh_refine_globally  3  -h_refinement
control_mesh_refine_globally  4  -h_refinement
control_mesh_split           10  -yes
control_mesh_delete_geometry 20  -geometry_point 1
control_mesh_delete_geometry 30  -geometry_point 2

(The presence of the last node ist checked for)
target_item 0  -node 545  0
target_value 0 0.96875 1.e-5
end_data
```

![Triangular mesh of the square with the two removed circular holes](fig/example_15.svg)

## What to inspect in the output

The run writes `examp15.flavia.msh` with 507 nodes and 913 `tria3`
elements, `examp15.flavia.res` with the coordinates and element groups,
and `examp15.dbs`. In the database node 545 has the coordinates (0.96875,
0.96875); the database keeps the numbering of the mesh before the deletion,
with gaps up to node 545, while the GiD mesh is renumbered from 1 to 507.
The mesh shows the two circular holes in the lower left and upper right
part of the square.

## Current result

The reference run of the input exits 0, including its target check:

- target: `node 545`, value number 0 (its x-coordinate),
- expected: 0.96875, tolerance 1.e-5,
- actual: 0.96875.

The manual mentions 10 remeshing passes to improve the element shapes
after the holes are removed; the input contains no such record, only the
two `control_mesh_delete_geometry` records.

## Sources

- GNU manual, chapter 4, section 4.15 ("Example 15: Generation of two
  holes in 2D mesh").
- Source input `examp15.dat` from the example set distributed with
  the GNU Tochnog 3.0 release (2014).
- Mesh size and node coordinates from the documented run:
  `examp15.flavia.msh` and `examp15.dbs`.
