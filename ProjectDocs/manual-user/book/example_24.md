# Example 24: 3D impact of metal plate, rebuilding the mesh

The three-dimensional version of example 9: a `tet4` plate impacts a rigid
sphere with a periodically rebuilt mesh.

## Problem

This is essentially the same calculation as example 9, now in three
dimensions. The metal plate is modelled with `tet4` elements and moves
with an initial vertical velocity towards a rigid sphere above it. At the
end time the sphere starts to penetrate the plate completely. The manual
shows only the equivalent plastic strain distribution in the final mesh.

## Model

**Geometry and mesh.** The plate is the box -1 <= x, y <= 1 and 0 <= z <=
1. Twelve `tet4` elements on nine nodes form the initial mesh: the eight
corner nodes and the interior node 102 at (0, 0, 0.5). `control_mesh_new_mesh
10 0.25` builds a new mesh with element size 0.25 at every pass of control
index 10; `new_mesh()` in `new_mesh.cc` builds a regular grid of `tet4`
elements of that size over the bounding box of the current mesh (the
default element type for three dimensions) and maps the element and node
state onto it. The final mesh has 1005 nodes and 4860 `tet4` elements.

**Materials and physics.** One `-materi` group with density 8.e3, Young's
modulus 2.e10, Poisson ratio 0.3, memory `-updated`, and von Mises yield
data made a function of `-kap` by `dependency_item 1
-group_materi_plasti_vonmises 0 -kap 2` with `dependency_diagram 1 0. 1.
24.3e6 248.3e6`: 24.3e6 at `kap` = 0 and 248.3e6 at `kap` = 1. The
initialization part declares `materi_velocity`, `materi_strain_total`,
`materi_strain_plasti`, `materi_plasti_kappa` and `materi_stress`.

**Loads and constraints.** The eight corner nodes are marked with
`node_boundary -ra 1 2 3 4 5 6 7 8 -ra -yes`.
`node_dof -ra 1 2 3 4 5 6 7 8 102 -ra ...` gives all nine nodes the same
initial vector, whose entry 2 (the `-velz` value) is 1.e4, so the plate
moves upward towards the sphere. The rigid sphere is `geometry_point 1 0.
0. 1.5 .5`: a point at (0, 0, 1.5) with tolerance 0.5, which contact
treats as a spherical target of radius 0.5 touching the plate at z = 1.
`contact_geometry 0 -geometry_point 1` selects it and
`contact_penalty_velocity 1.e14` sets the penalty.

## Input explained

The initialization part declares the five unknown groups. The elements and
nodes follow, then the boundary node list, the material group, the
hardening diagram and the contact records. `node_dof` supplies the initial
vertical velocity to every node; `post_point 1 0. 0. 0.5` and
`print_filter 1 -post_point_dof 1 -kap` select the plastic strain measure
at the centre of the plate.

The control records form a cycle. `control_mesh_new_mesh 10 0.25` rebuilds
the mesh, `control_timestep 100 1.e-6 1.e-6` takes one step of 1.e-6 with
one equilibrium iteration (`control_timestep_iterations 100 1`), and
`control_repeat 200 150 10` jumps back to control index 10 150 times. The
`control_print` record is commented out.

See [Input file](../input_file.md),
[contact_target_geometry](../contact_target_geometry.md) (the GNU name
`contact_geometry`), [materi_plasti_kappa](../materi_plasti_kappa.md),
[materi_strain_plasti_vonmises](../materi_strain_plasti_vonmises.md),
[dependency_item](../dependency_item.md), [post_point](../post_point.md)
and [control_timestep](../control_timestep.md).

## Complete input

The block below is the documented input; it is the original input and runs
as it is. It has no target records.

```tochnog
(Example 24. See manual. )

echo -no
number_of_space_dimensions 3
materi_velocity
materi_strain_total
materi_strain_plasti
materi_plasti_kappa
materi_stress
end_initia

(initial elements)
element  0  -tet4 1 2 4 102 
element  1  -tet4 1 4 3 102 
element  2  -tet4 5 6 8 102 
element  3  -tet4 5 8 7 102 
element  4  -tet4 2 4 8 102 
element  5  -tet4 2 8 6 102 
element  6  -tet4 1 3 7 102 
element  7  -tet4 1 7 5 102 
element  8  -tet4 1 2 6 102 
element  9  -tet4 1 6 5 102 
element  10  -tet4 3 4 8 102 
element  11  -tet4 3 8 7 102 
 
(initial nodes)
node  1  -1 -1 0 
node  2  1 -1 0 
node  3  -1 1 0 
node  4  1 1 0 
node  5  -1 -1 1 
node  6  1 -1 1 
node  7  -1 1 1 
node  8  1 1 1 
node  102  0 0 0.5 

(nodes on boundary)
node_boundary -ra 1 2 3 4 5 6 7 8 -ra  -yes 

(material)
group_type 0  -materi
group_materi_density 0  8.e3
group_materi_elasti_young   0  2.e10
group_materi_elasti_poisson 0  0.3
group_materi_memory 0  -updated
dependency_item 1  -group_materi_plasti_vonmises 0 -kap 2
dependency_diagram 1  0. 1.  24.3e6 248.3e6

(target sphere)
geometry_point  1  0. 0. 1.5 .5 

(contact data)
contact_penalty_velocity  1.e14
contact_geometry 0  -geometry_point 1

(initial unknowns: vertical velocity field)
node_dof -ra 1 2 3 4 5 6 7 8 102 -ra 0. 0. 1.e4  0. 0. 0. 0. 0. 0.   0. 0. 0. 0. 0. 0.  0. 0. 0. 0. 0. 0.    0.

post_point 1  0. 0. 0.5
print_filter 1 -post_point_dof 1 -kap

(make a new mesh)
control_mesh_new_mesh           10  0.25

(perform timesteps)
control_timestep               100  1.e-6 1.e-6
control_timestep_iterations    100  1
(
control_print                  100  -time_current -control_repeat -post_point_dof
)

(jump back, make new mesh again and perform timsteps again)
control_repeat                 200  150 10
end_data
```

![Final tetrahedral mesh and field results of the 3D impacting plate](fig/example_24.svg)

## What to inspect in the output

The run writes `examp24.flavia.msh` with 1005 nodes and 4860 `tet4`
elements, `examp24.flavia.res` with `materi_velocity`,
`materi_strain_t`, `materi_strain_p`, `kap`, `materi_stress` and
`mesh deform` at the final time 0.000151, and the database `examp24.dbs`.
The final mesh occupies the original box -1 <= x, y <= 1 and 0 <= z <= 1.

In the documented run, and in the identical reference run of the original
input, the final velocities are of order 1e-10, the stresses of order
1e-5 and the plastic strain and `kap` are 0 at every node. The equivalent
plastic strain distribution shown in the manual's figure is therefore not
present in the final printed state of this run; the final mesh of 1005
nodes and 4860 tetrahedra is.

## Current result

The reference run of the original input exits 0 and the input has no
target records. The documented input is identical to it and writes the
same mesh and results.

The manual states that at the end time the sphere starts completely
penetrating the plate and shows the equivalent plastic strain in the final
mesh. The final print of the current program holds zero plastic strain and
zero `kap`, as listed above; this difference from the manual is recorded
here as it is observed.

## Sources

- GNU manual, chapter 4, section 4.23 ("Example 24: 3D Impact of metal
  plate, rebuilding of mesh after large deformations").
- Source input `examp24.dat` from the 2014 GNU example set
  (`validation-suite/test-2014/test/examp24.dat`).
- Mesh size and field values from the documented run: `examp24.flavia.msh`,
  `examp24.flavia.res` and `examp24.dbs`.
