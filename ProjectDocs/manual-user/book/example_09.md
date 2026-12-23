# Example 9: 2D impact of metal plate, rebuilding the mesh

Impact of a metal plate on a rigid sphere with a new mesh built
periodically and the state mapped onto it, described in the GNU manual as
rebuilding of the mesh after large deformations.

## Problem

A metal plate with an initial vertical velocity impacts a rigid sphere
above it. The plate undergoes large deformations. In every cycle a new
mesh is built to prevent the elements from becoming too distorted, and
state variables such as velocities and stresses are mapped from the old
mesh onto the new one. The manual shows the initial mesh, the mesh after
the time steps and the equivalent plastic strain distribution.

## Model

**Geometry and mesh.** The plate is 2 wide and 1 high: -1 <= x <= 1, 0 <=
y <= 1, with four `tria3` elements around the interior node 5 at (0,
0.5). `control_mesh_new_mesh 10 0.2` builds a new mesh with element size
0.2 at every pass of control index 10; `new_mesh()` in `new_mesh.cc`
builds a regular grid of `tria3` elements of that size over the bounding box
of the current mesh (the default element type for two dimensions) and maps
the element and node state onto it (`parallel_map_element`,
`parallel_map_node`). The final mesh has 127 nodes and 220 `tria3` elements.

**Materials and physics.** One `-materi` group with density 8.e-3,
Young's modulus 2.e4, Poisson ratio 0.3, memory `-updated` and von Mises
yield stress 24.3. The initialization part declares `materi_velocity`,
`materi_strain_total`, `materi_strain_plasti`, `materi_plasti_kappa` and
`materi_stress`.

**Loads and constraints.** The four corner nodes are marked as boundary
nodes with `node_boundary -ra 1 2 3 4 -ra -yes`.
`node_dof -ra 1 2 3 4 5 -ra ...` gives all five nodes the same initial
vector, whose entry 1 (the `-vely` value) is 1.e3, so the plate moves
upward. The rigid sphere is `geometry_point 1 0. 1.3 0.3`: a point at
(0, 1.3) with tolerance 0.3, which contact treats as a circular target of
radius 0.3 touching the plate at y = 1. `contact_geometry 0
-geometry_point 1`, `contact_penalty_velocity 1.e6` and
`contact_relaxation 10.` complete the contact model.

## Input explained

The initialization part declares the five unknown groups, the mesh and the
material group follow. `node_boundary` marks the outer nodes, and
`node_dof` supplies the initial velocity. `post_point 1 0. 0.5` monitors
the centre of the plate and `print_filter 1 -post_point_dof 1 -vely -kap`
selects its vertical velocity and plastic strain measure.

The control records work as a cycle:

- `control_mesh_new_mesh 10 0.2` rebuilds the mesh.
- `control_timestep 120 1.e-5 1.e-5` takes one step of 1.e-5 with three
  equilibrium iterations (`control_timestep_iterations 120 3`) and the
  SuperLU matrix solver (`control_options_solver 120 -matrix_superlu`).
  The `control_print` and `control_print_history` records are commented
  out.
- `control_repeat 200 40 10` jumps back to control index 10 forty times;
  `repeat()` in `repeat.cc` decrements the repeat counter on every jump
  and lets the run finish when the counter reaches 0.

See [Input file](../input_file.md), [contact_target_geometry](../contact_target_geometry.md)
(the GNU name `contact_geometry`), [materi_plasti_kappa](../materi_plasti_kappa.md),
[materi_strain_plasti_vonmises](../materi_strain_plasti_vonmises.md),
[post_point](../post_point.md) and [control_timestep](../control_timestep.md).

## Complete input

The block below is the documented input; it is the original input and runs
as it is. It has no target records.

```tochnog
(Example 9. See manual. )

echo -yes
number_of_space_dimensions 2
materi_velocity
materi_strain_total
materi_strain_plasti
materi_plasti_kappa
materi_stress
end_initia

node 1  -1. 0.
node 2  +1. 0.
node 3  -1. 1.
node 4  +1. 1.
node 5   0. 0.5

element  1  -tria3 1 2 5
element  2  -tria3 2 4 5
element  3  -tria3 4 3 5
element  4  -tria3 3 1 5

group_type 0  -materi
group_materi_density 0  8.e-3
group_materi_elasti_young   0  2.e4
group_materi_elasti_poisson 0  0.3
group_materi_memory 0  -updated
group_materi_plasti_vonmises 0  24.3

(target circle)
geometry_point  1  0. 1.3 0.3 

contact_geometry 0  -geometry_point 1
contact_penalty_velocity  1.e6
contact_relaxation 10.

node_boundary -ra 1 2 3 4 -ra  -yes

node_dof -ra 1 2 3 4 5 -ra 0. 1.e3 
                           0. 0. 0. 0. 0. 0.
                           0. 0. 0. 0. 0. 0.
                           0.
                           0. 0. 0. 0. 0. 0.

post_point 1  0. 0.5
print_filter 1 -post_point_dof 1 -vely -kap

control_mesh_new_mesh         10  0.2

control_timestep             120  1.e-5 1.e-5
control_timestep_iterations  120  3
control_options_solver       120  -matrix_superlu
(
control_print                120  -time_current -post_point_dof -control_repeat
control_print_history        120  -post_point_dof 1 -vely
)

control_repeat               200  40 10
end_data
```

![Final mesh and field results of the impacting plate after the new-mesh cycles](fig/example_09.svg)

## What to inspect in the output

The run writes `examp9.flavia.msh` with 127 nodes and 220 `tria3` elements
and `examp9.flavia.res` with `materi_velocity`, `materi_strain_t`,
`materi_strain_p`, `kap`, `materi_stress` and `mesh deform` at the final
time 0.00041, plus the database `examp9.dbs`. Every solve prints
`Solution Found - L\U ...` to the run log.

In the documented run, and in the identical reference run of the original
input, all velocity, strain, plastic strain, `kap` and stress values of
the final GiD print are 0, and the final `node_dof` of the database is 0
as well. The plastic strain distribution shown in the manual's figure is
therefore not present in the final printed state of this run; the final
mesh of 127 nodes and 220 triangles is.

## Current result

The reference run of the original input exits 0 and the input has no
target records. The documented input is identical to it and writes the
same mesh and results.

The manual reports the equivalent plastic strain distribution after the
time steps. The final print of the current program holds zero plastic
strain and zero stress, as listed above; this difference from the manual
is recorded here as it is observed.

## Sources

- GNU manual, chapter 4, section 4.9 ("Example 9: 2D Impact of metal
  plate, rebuilding of mesh after large deformations").
- Source input `examp9.dat` from the 2014 GNU example set
  (`validation-suite/test-2014/test/examp9.dat`).
- Mesh size and field values from the documented run: `examp9.flavia.msh`,
  `examp9.flavia.res`, `examp9.dbs` and `run.log`.
