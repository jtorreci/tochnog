# Example 20: Three-dimensional local mesh refinement near heat source

Conduction in a cube with a heated centre and a cold sphere, with local
refinement driven by the equation residue.

## Problem

A sphere has temperature 0 on its surface and contains a heat source in
the middle such that the temperature in the middle is 1. The temperature
distribution is calculated. The local refinement algorithm uses the
residue in the temperature equation to select the elements to refine; the
residue is largest near the heat source, so most elements are placed near
the middle. The manual shows wire frame plots of the mesh before and
after refinement.

## Model

**Geometry and mesh.** The unit cube 0 <= x, y, z <= 1 with eight nodes
and one `hex8` element. `geometry_sphere 1 0.5 0.5 0.5 0.866025 1.e-4` is
the sphere with centre (0.5, 0.5, 0.5), radius 0.866025 and tolerance
1.e-4; its radius is the distance from the centre to the cube corners, so
all eight nodes lie on the sphere. Two geometry-following `h_refinement`
passes (indices 5 and 6) give 64 `hex8` elements, and `control_mesh_split
7 -yes` splits them into 12 tetrahedra each: 768 `tet4` elements. The
local refinement at index 15 refines the 5 percent of elements with the
largest residue and places the new nodes on the sphere, giving a final
mesh of 263 nodes and 1200 `tet4` elements. Because new nodes are
projected onto the sphere, the final mesh extends outside the unit cube to
-0.366 and 1.366 in each direction.

**Materials and physics.** One `-condif` group with density 1, capacity
10 and conductivity 1. The initialization part declares `derivatives`,
`condif_temperature` and `residue`; `options_inertia -no` switches the
transient terms off. `geometry_point 1 0.5 0.5 0.5 1.e-4` is the point at
the centre.

**Loads and constraints.** `bounda_unknown 0 -geometry_sphere 1 -temp`
with `bounda_time 0 0. 0. 100. 0.` keeps the sphere surface at
temperature 0. `bounda_unknown 1 -geometry_point 1 -temp` with
`bounda_time 1 0.0 1.0 100.0 1.` holds the centre point at temperature 1.

## Input explained

The initialization part declares temperature, its derivatives and the
residue. The `hex8` element, the material group and the two geometry
entities follow. `bounda_unknown` with index 0 selects the sphere and with
index 1 the centre point; `bounda_unknown` is the GNU name of
[bounda_dof](../bounda_dof.md). `post_point 1 0.25 0.25 0.25` and
`print_filter 1 -post_point_dof 1 -temp` monitor the temperature at that
point.

The mesh records follow the geometry-based refinement: the two
`control_mesh_refine_globally ... -h_refinement` records with their
`control_mesh_refine_globally_geometry ... -geometry_sphere 1` partners,
then `control_mesh_split 7 -yes`, then
`control_timestep 10 1. 1.0` (one step to t = 1). The `control_print`
record is commented out. After the time step,
`control_mesh_refine_locally 15 5.` refines the 5 percent of elements with
the highest residue and `control_mesh_refine_locally_geometry 15
-geometry_sphere 1` keeps the new nodes on the sphere; `refine_l.cc`
(`refine_locally()`) selects the elements by the residue when `residue` is
initialized and uses `control_mesh_refine_locally_geometry` for the
projection. The target records at the end remain in the input and are
checked; see [check_target](../check_target.md).

See [Input file](../input_file.md), [bounda_dof](../bounda_dof.md),
[derivatives](../derivatives.md),
[group_condif_conductivity](../group_condif_conductivity.md),
[post_point](../post_point.md), [control_mesh_split](../control_mesh_split.md)
and [control_timestep](../control_timestep.md).

## Complete input

The block below is the documented input; it is the original input and runs
as it is, including its target records.

```tochnog
( Example 20. See manual. )

echo -no
number_of_space_dimensions 3
derivatives
condif_temperature
residue
end_initia

options_inertia -no

node 1  0 0 0
node 2  1 0 0
node 3  0 1 0
node 4  1 1 0
node 5  0 0 1
node 6  1 0 1
node 7  0 1 1
node 8  1 1 1
element 1  -hex8 1 2 3 4 5 6 7 8

geometry_point 1  0.5 0.5 0.5 1.e-4
geometry_sphere 1  0.5 0.5 0.5 0.866025 1.e-4

bounda_unknown 0  -geometry_sphere 1 -temp
bounda_time    0  0. 0. 100. 0.
bounda_unknown 1  -geometry_point 1 -temp
bounda_time    1  0.0 1.0 100.0 1.

group_type 0  -condif
group_condif_density 0  1.
group_condif_capacity 0  10.
group_condif_conductivity 0  1.

post_point 1  0.25 0.25 0.25
print_filter 1 -post_point_dof 1 -temp

control_mesh_refine_globally             5  -h_refinement
control_mesh_refine_globally_geometry    5 -geometry_sphere 1

control_mesh_refine_globally             6  -h_refinement
control_mesh_refine_globally_geometry    6 -geometry_sphere 1

control_mesh_split                       7  -yes

control_timestep                        10  1. 1.0
(control_print                          10  -time_current -post_point_dof)

control_mesh_refine_locally             15  5.
control_mesh_refine_locally_geometry    15 -geometry_sphere 1

target_item 1  -post_point_dof 1 0
target_value 1  0.23726 1.e-3
end_data
```

![Locally refined tetrahedral mesh and temperature of the heated sphere](fig/example_20.svg)

## What to inspect in the output

The run writes `examp20.flavia.msh` with 263 nodes and 1200 `tet4`
elements, `examp20.flavia.res` with `temp` and `res` at t = 1, and the
database `examp20.dbs`. The temperature falls from 1 at the centre to 0 on
the sphere, and the residue `res` reaches 1.84. The database
`post_point_dof 1` at (0.25, 0.25, 0.25) holds `temp` = 0.237260130531.

## Current result

The reference run of the input exits 0, including its target check:

- target: `post_point_dof 1`, value number 0 (the temperature at the post
  point),
- expected: 0.23726, tolerance 1.e-3,
- actual: 0.237260130531.

The input does not agree with the manual text: the manual describes an
initial mesh of `-TET4` elements and a local refinement of 10 percent of
the elements, while the input starts from one `-hex8` element, splits it
into tetrahedra with `control_mesh_split`, and refines 5 percent of the
elements (`control_mesh_refine_locally 15 5.`).

## Sources

- GNU manual, chapter 4, section 4.20 ("Example 20: Three-dimensional
  local mesh refinement near heat source").
- Source input `examp20.dat` from the 2014 GNU example set
  (`validation-suite/test-2014/test/examp20.dat`).
- Mesh size and field values from the documented run: `examp20.flavia.msh`,
  `examp20.flavia.res` and `examp20.dbs`.
