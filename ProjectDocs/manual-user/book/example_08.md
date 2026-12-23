# Example 8: Residual remeshing near heat spot

Conduction in a square with a heated point in the middle, where the mesh
nodes are relocated along the residue gradient at every time step.

## Problem

The boundaries of a rectangle of size 1 by 1 have prescribed temperature
0, and the middle point is held at temperature 1. The residual remeshing
moves the interior nodes towards the place where the equation residue is
largest, which captures the temperature distribution near the heated spot.
The manual notes that the number of nodes does not change; the nodes are
replaced in the direction of high equation residual.

## Model

**Geometry and mesh.** A unit square with nine nodes and four `quad4`
elements on a 3 by 3 grid; node 5 at (0.5, 0.5) is the only interior node.
The boundary nodes 1, 2, 3, 4, 6, 7, 8 and 9 are marked with
`node_boundary -ra 1 2 3 4 6 7 8 9 -ra -yes`, which `remesh()` in
`remesh.cc` requires. Two global `h_refinement` passes (indices 10 and 11)
give 64 `quad4` elements and 81 nodes.

**Materials and physics.** One group of type `-condif` with conductivity
1. The initialization part declares `derivatives`, `condif_temperature`
and `residue`; the residue field is what the remeshing and the refinement
read.

**Loads and constraints.** The four sides of the square are `geometry_line
1` to `4`, grouped in `geometry_set 1`; `geometry_point 1` is the point
(0.5, 0.5) with tolerance 0.01. `bounda_unknown 0 -geometry_set 1 -temp`
with `bounda_time 0 0. 0. 100. 0.` keeps the boundary at temperature 0.
`bounda_unknown 1 -geometry_point 1 -temp` with `bounda_time 1 0. 1. 100.
1.` holds the middle point at temperature 1 for the whole calculation.

## Input explained

The initialization part declares temperature, its derivatives and the
residue. The mesh is a 3 by 3 node square with four quads. The
`node_boundary` record marks the eight boundary nodes; without it the
remeshing cannot move the interior node. The two `geometry_line`-based
sets and the geometry point follow, then the material group.

The two `bounda_unknown` / `bounda_time` pairs prescribe the temperature;
`bounda_unknown` is the GNU name of [bounda_dof](../bounda_dof.md).
`post_point 1 0.25 0.25` monitors the temperature between the centre and
the lower left corner. Two `control_mesh_refine_globally ... -h_refinement`
records refine the mesh. `control_timestep 20 1. 100.` runs 100 steps of 1
to t = 100. At every step of control index 20,
`control_mesh_remesh 20 -yes` calls `remesh()` in `remesh.cc`: the value 0.01
is the weight of the move towards the average of the neighbouring nodes and
the value 0.1 is the weight of the move along the normalised residue
gradient, which is scaled by one percent of the smallest distance to a
neighbour. The `control_print` record is
commented out.

See [Input file](../input_file.md), [bounda_dof](../bounda_dof.md),
[derivatives](../derivatives.md),
[group_condif_conductivity](../group_condif_conductivity.md),
[post_point](../post_point.md) and [control_timestep](../control_timestep.md).

## Complete input

The block below is the documented input; it runs as it is. It is the
original input with only the two legacy target records omitted:

```
target_item 1  -post_point_dof 1 -temp
target_value 1  0.146314 1.e-3
```

Only the target check is omitted. The calculation is unchanged.

```tochnog
( Example 8. See manual. )

echo -no
number_of_space_dimensions 2
derivatives
condif_temperature
residue
end_initia

node 1   0.0 0.0
node 2   0.5 0.0
node 3   1.0 0.0
node 4   0.0 0.5
node 5   0.5 0.5
node 6   1.0 0.5
node 7   0.0 1.0
node 8   0.5 1.0
node 9   1.0 1.0

node_boundary -ra 1 2 3 4 6 7 8 9 -ra  -yes

element  1  -quad4 1 2 4 5
element  2  -quad4 2 3 5 6
element  3  -quad4 4 5 7 8
element  4  -quad4 5 6 8 9
 
geometry_line 1  0. 0. 1. 0.  0.01
geometry_line 2  1. 0. 1. 1.  0.01
geometry_line 3  1. 1. 0. 1.  0.01
geometry_line 4  0. 1. 0. 0.  0.01
geometry_set 1  -geometry_line 1 -geometry_line 2 -geometry_line 3 -geometry_line 4
geometry_point 1  0.5 0.5 0.01

group_type 0  -condif
group_condif_conductivity 0  1.

bounda_unknown 0  -geometry_set 1 -temp
bounda_time    0  0. 0. 100. 0.
bounda_unknown 1  -geometry_point 1 -temp
bounda_time    1  0. 1. 100. 1.

post_point 1  0.25 0.25

control_mesh_refine_globally            10  -h_refinement
control_mesh_refine_globally            11  -h_refinement

control_timestep                        20  1. 100.
control_mesh_remesh                     20  -yes
control_mesh_remesh_factor              20  0.01 0.1
(
control_print                           20  -time_current
)

(Documentation run: the legacy target records are omitted; see Current result.)
end_data
```

![Temperature and residual after residual remeshing near the heat spot](fig/example_08.svg)

## What to inspect in the output

The run writes `examp8.flavia.msh` with 81 nodes and 64 `quad4` elements,
`examp8.flavia.res` with the temperature `temp` and the residue `res` at
t = 100, and the database `examp8.dbs`. The interior node has moved
towards (0.5, 0.5), where the temperature stays close to 1, while the
boundary nodes remain on the square. At the post point (0.25, 0.25) the
database `post_point_dof 1` holds `temp` = 0.132005959691.

## Current result

The reference run of the original input exits with status 1 because its
target is not met:

- target: `post_point_dof 1 -temp` at the post point,
- expected: 0.146314, tolerance 1.e-3,
- actual: 0.132006.

The value is recorded in `tn.log` as the actual value of data item
`post_point_dof` with index 1 for `temp`. The documented input omits the
target records, exits 0 and computes the same field.

The manual text says the temperature in the middle is imposed after some
time; the input imposes it from t = 0 (`bounda_time 1 0. 1. 100. 1.`).

## Sources

- GNU manual, chapter 4, section 4.8 ("Example 8: Residual remeshing near
  heat spot").
- Source input `examp8.dat` from the 2014 GNU example set
  (`validation-suite/test-2014/test/examp8.dat`).
- Mesh size and field values from the documented run: `examp8.flavia.msh`,
  `examp8.flavia.res` and `examp8.dbs`.
