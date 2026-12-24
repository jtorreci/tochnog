# Example 23: Automatic local mesh refinement near shear band

Vertical compression of a specimen with a corner hole, where the hole
triggers a shear band and the elements with the highest plastic strain are
refined locally.

## Problem

A test specimen is compressed vertically. A hole in the lower left corner
triggers a shear band. Symmetry boundary conditions mean that in fact a
quarter of the total specimen is modelled. After the specimen is
compressed, automatic local mesh refinement is applied: the elements with
the highest plastic strains are refined and the calculation restarts on
the new mesh. The manual describes this refinement plus automatic restart
as done three times and shows the deformed mesh after the refinements.

## Model

**Geometry and mesh.** The quarter specimen covers 0 <= x <= 0.04 and 0 <=
y <= 0.07. Twelve nodes and six `quad4` elements form the initial mesh.
Two global `h_refinement` passes (control indices 1 and 2) give 96
quadrilaterals and `control_mesh_split 5 -yes` gives 384 `tria3` elements.
`geometry_point 1 0.00 0.00 1.e-2` and `geometry_circle 1 0.00 0.00
1.e-2 1.e-5` describe the circular hole at the lower left corner;
`control_mesh_delete_geometry 10 -geometry_point 1` removes the nodes
inside it. `control_mesh_refine_locally 130 20.` then refines the 20
percent of elements with the highest plastic strain
(`control_mesh_refine_locally_unknown 130 -materi_strain_plasti`), places
the new nodes on the geometry set 1
(`control_mesh_refine_locally_geometry 130 -geometry_set 1`) and the
calculation restarts with `control_restart 20 -yes`. The final mesh has
586 nodes and 1118 `tria3` elements.

**Materials and physics.** One `-materi` group with Young's modulus 1.e4,
memory `-updated_without_rotation` and Drucker-Prager plasticity
`group_materi_plasti_druckprag 0 0.30 5. 0.30`: friction angle 0.30 rad,
cohesion 5 and flow angle 0.30 rad. The initialization part declares
`derivatives`, `materi_velocity`, `materi_strain_total`,
`materi_strain_plasti`, `materi_stress` and `residue`.

**Loads and constraints.** `geometry_line 0` is the left edge x = 0 (the
symmetry axis), `geometry_line 1` the lower edge y = 0, `geometry_line 2`
the upper edge y = 0.07, and `geometry_set 1` groups the left edge, the
lower edge and the hole circle. The left edge has `-velx` = 0 and the lower
edge `-vely` = 0. The upper edge has `-vely` = -3.e-1, a downward
compression of 0.3.

**Output selection.** `post_calcul -materi_strain_plasti -sizetot` writes
the plastic strain size as `s_epp`. `post_point 0 0.01 0.0` with
`print_filter 1 -post_point_dof 0 -eppyy` selects the vertical plastic
strain at that point. `post_node 0 -node_rhside -sum -geometry_line 2`
sums the right-hand side over the upper edge.

## Input explained

The initialization part declares the unknowns, the derivatives and the
residue. The mesh, the four geometry entities and the element group follow.
Three `bounda_unknown` / `bounda_time` pairs set the symmetry conditions
and the compression; `bounda_unknown` is the GNU name of
[bounda_dof](../bounda_dof.md). The post calculation records and the two
post selectors come next.

The refinement records come in three groups: the two global refinements,
the split, and the delete and local refine records. The time stepping
record `control_timestep 30 5.e-6 1.e-3` takes 200 steps of 5.e-6 to t =
1.e-3. `control_restart 20 -yes` resets the state to the initial values on
the refined mesh, and `control_repeat 200 1 20` jumps back to control
index 20 once, so the sequence restart, time stepping, local refinement
and repeat runs once from index 20. The `control_print` record is
commented out.

See [Input file](../input_file.md), [bounda_dof](../bounda_dof.md),
[derivatives](../derivatives.md),
[group_materi_plasti_druckprag](../group_materi_plasti_druckprag.md),
[materi_strain_plasti_druckprag](../materi_strain_plasti_druckprag.md),
[post_point](../post_point.md), [post_node](../post_node.md),
[control_mesh_split](../control_mesh_split.md),
[control_restart](../control_restart.md) and
[control_timestep](../control_timestep.md).

## Complete input

The block below is the documented input; it is the original input and runs
as it is. It has no target records.

```tochnog
(Example 23. See manual. )

echo -no
number_of_space_dimensions 2
derivatives
materi_velocity
materi_strain_total
materi_strain_plasti
materi_stress
residue
end_initia

options_convection -no
options_mesh  -fixed_in_space -fixed_in_space

node 1  0.00 0.00
node 2  0.02 0.00
node 3  0.04 0.00
node 4  0.00 0.02
node 5  0.02 0.02
node 6  0.04 0.02
node 7  0.00 0.04
node 8  0.02 0.04
node 9  0.04 0.04
node 10  0.00 0.07
node 11  0.02 0.07
node 12  0.04 0.07

element 1 -quad4 1 2 4 5
element 2 -quad4 2 3 5 6
element 3 -quad4 4 5 7 8
element 4 -quad4 5 6 8 9
element 5 -quad4 7 8 10 11
element 6 -quad4 8 9 11 12

(left edge)
geometry_line 0  0.00 0.00 0.00 0.07 1.e-5
(lower edge)
geometry_line 1  0.00 0.00 0.04 0.00 1.e-5
(upper edge)
geometry_line 2  0.00 0.07 0.04 0.07 1.e-5
(hole)
geometry_point 1 0.00 0.00 1.e-2
geometry_circle 1 0.00 0.00 1.e-2 1.e-5
(all edges)
geometry_set 1 -geometry_line 0 -geometry_line 1 -geometry_line 0 -geometry_circle 1

bounda_unknown 0  -geometry_line 0 -velx
bounda_time    0  0. 0. 1.e10 0.
bounda_unknown 1  -geometry_line 1 -vely
bounda_time    1  0. 0. 1.e10 0.
bounda_unknown 2  -geometry_line 2 -vely
bounda_time    2  0. -3.e-1 1.e10 -3.e-1

group_type 0  -materi
group_materi_elasti_young 0 1.e4
group_materi_memory 0  -updated_without_rotation
group_materi_plasti_druckprag 0  0.30 5. 0.30

post_calcul -materi_strain_plasti -sizetot
post_point 0  0.01 0.0
print_filter 1  -post_point_dof 0 -eppyy

post_node 0 -node_rhside -sum -geometry_line 2

control_mesh_refine_globally           1  -h_refinement
control_mesh_refine_globally           2  -h_refinement
control_mesh_split                     5  -yes

control_mesh_delete_geometry          10  -geometry_point 1

control_restart                       20  -yes

control_timestep                      30  5.e-6 1.e-3
(
control_print                         40  -control_repeat -time_current
)

control_mesh_refine_locally          130  20.
control_mesh_refine_locally_geometry 130  -geometry_set 1
control_mesh_refine_locally_unknown  130  -materi_strain_plasti

control_repeat                       200  1 20

end_data
```

![Locally refined mesh and plastic strain at the shear band](fig/example_23.svg)

## What to inspect in the output

The run writes `examp23.flavia.msh` with 586 nodes and 1118 `tria3`
elements, `examp23.flavia.res` with `materi_velocity`, `materi_stress`,
`materi_strain_t`, `materi_strain_p`, `res`, `s_epp` and `mesh deform` at
t = 0.001, and the database `examp23.dbs`. The components of the plastic
strain reach 0.0833 and its size `s_epp` reaches 0.0974; the residue
reaches 6336; the refinement is concentrated along the shear band that
starts at the hole and runs to the upper edge.

## Current result

The reference run of the input exits 0 and the input has no target
records. The documented input is identical to it.

The input does not agree with the manual text about the number of
refinement cycles: the manual says the refinement plus automatic restart
is done three times, while the input has `control_repeat 200 1 20`, which
sends the sequence back to control index 20 once.

## Sources

- GNU manual, chapter 4, section 4.22 ("Example 23: Automatic local mesh
  refinement near shear band").
- Source input `examp23.dat` from the example set distributed with
  the GNU Tochnog 3.0 release (2014).
- Mesh size and field values from the documented run: `examp23.flavia.msh`,
  `examp23.flavia.res` and `examp23.dbs`.
