# Example 10: Shear of low-tension material (cracking)

Shear of a plate whose material cannot sustain a positive principal
stress above 0.002, modelled with the tension plasticity law on linear
triangles.

## Problem

The top edge of a 1 by 1 plate is sheared to the right and the bottom edge
to the left. The material cracks when a principal stress tries to exceed
0.002. The manual models this with `group_materi_plasti_tension` and shows
the deformed mesh, the largest positive principal stress (which reaches
0.002 along the tension diagonal) and the plastic strain (which appears
especially at the corners of that diagonal).

## Model

**Geometry and mesh.** A unit square from 0 to 1 in x and y. One `quad4`
element on four nodes is refined globally three times (control indices
10, 20 and 30) to 64 quadrilaterals and then split with
`control_mesh_split 40 -yes` into four triangles per quad: 256 `tria3`
elements and 145 nodes. The manual quotes linear triangles.

**Materials and physics.** One `-materi` group with Young's modulus 1.0,
memory `-updated_without_rotation` and `group_materi_plasti_tension 0
2.e-3`. The tension record is a Rankine cut-off on the principal stresses
(see [group_materi_plasti_tension](../group_materi_plasti_tension.md)).
The initialization part declares velocity, total strain, plastic strain
and stress.

**Loads and constraints.** `geometry_line 1` is the bottom edge y = 0 and
`geometry_line 2` the top edge y = 1, both with tolerance 1.e-2. Both
edges have `-vely` = 0. The bottom edge has `-velx` = -1.e-2 and the top
edge `-velx` = +1.e-2 for the first time unit. `control_timestep 50
1.e-2 0.5` ends the run at t = 0.5, so each edge has moved 0.005 and the
plate is sheared 0.01 in total.

**Output selection.** `post_point 1 0.5 0.5` places the post point at the
centre. `post_calcul -materi_stress -prival` writes the three principal
stresses as `va0_sig`, `va1_sig` and `va2_sig`, and `post_calcul
-materi_strain_plasti -sizetot` writes the plastic strain size as `s_epp`.
`print_filter` and the commented `control_print` records refer to the
`post_point_dof_calcul` record.

## Input explained

The initialization part declares the four fields, the element and the
material group follow. Six `bounda_unknown` / `bounda_time` pairs set the
velocities of the two edges: indices 0 and 1 fix `-vely` at the bottom and
top edge, indices 2 and 3 prescribe `-velx` = -1.e-2 at the bottom and
+1.e-2 at the top. `bounda_unknown` is the GNU name of
[bounda_dof](../bounda_dof.md).

The three `control_mesh_refine_globally ... -h_refinement` records and the
`control_mesh_split 40 -yes` record produce the triangular mesh; the
`control_mesh_split` page describes how a `quad4` becomes four `tria3`
around a new centre node. The post calculation records, the post point and
the time stepping follow. The `control_print` records are commented out.

See [Input file](../input_file.md), [bounda_dof](../bounda_dof.md),
[materi_strain_plasti_tension](../materi_strain_plasti_tension.md),
[post_point](../post_point.md), [control_mesh_split](../control_mesh_split.md)
and [control_timestep](../control_timestep.md).

## Complete input

The block below is the documented input; it runs as it is. It is the
original input with only the two legacy target records omitted:

```
target_item 1  -post_point_dof_calcul 1 0
target_value 1  0.002 2.e-4
```

Only the target check is omitted. The calculation is unchanged.

```tochnog
( Example 10. See manual. )

echo -no
number_of_space_dimensions 2
materi_velocity
materi_strain_total
materi_strain_plasti
materi_stress
end_initia

node 1  0 0
node 2  1 0
node 3  0 1
node 4  1 1
element 1  -quad4 1 2 3 4

geometry_line 1  0. 0. 1. 0. 1.e-2
geometry_line 2  0. 1. 1. 1. 1.e-2

bounda_unknown 0  -geometry_line 1 -vely
bounda_time    0  0. 0. 1. 0.
bounda_unknown 1  -geometry_line 2 -vely
bounda_time    1  0. 0. 1. 0.
bounda_unknown 2  -geometry_line 1 -velx
bounda_time    2  0. -1.e-2 1. -1.e-2
bounda_unknown 3  -geometry_line 2 -velx
bounda_time    3  0. +1.e-2 1. +1.e-2

group_type 0  -materi
group_materi_elasti_young 0  1.0
group_materi_memory 0  -updated_without_rotation
group_materi_plasti_tension 0  2.e-3

post_point 1  0.5 0.5
post_calcul -materi_stress -prival -materi_strain_plasti -sizetot

control_mesh_refine_globally       10  -h_refinement
control_mesh_refine_globally       20  -h_refinement
control_mesh_refine_globally       30  -h_refinement
control_mesh_split                 40  -yes

control_timestep                   50  1.e-2 0.5
(
control_print                     50 -time_current -post_point_dof_calcul
control_print_history             50 -post_point_dof_calcul 1 0
)

(Documentation run: the legacy target records are omitted; see Current result.)
end_data
```

![Deformed mesh, principal stress and plastic strain of the sheared plate](fig/example_10.svg)

## What to inspect in the output

The run writes `examp10.flavia.msh` with 145 nodes and 256 `tria3`
elements, `examp10.flavia.res` with `materi_velocity`, `materi_stress`,
`materi_strain_t`, `materi_strain_p`, `va0_sig`, `va1_sig`, `va2_sig`,
`s_epp` and `mesh deform` at t = 0.5, and the database `examp10.dbs`.

At the post point (0.5, 0.5) the database record `post_point_dof_calcul 1`
holds four values: -0.00402076886551, 2.50227756076e-16,
0.00199966669665 and 0.00100024527613. The first three are the principal
stresses in ascending order (value 0 is the negative one, value 2 is the
positive one) and the fourth is the plastic strain size. In the GiD
results the largest principal value `va2_sig` reaches 0.00199998 near the
0.002 limit and the plastic strain `s_epp` reaches 0.0219.

## Current result

The reference run of the original input exits with status 1 because its
target is not met:

- target: `post_point_dof_calcul 1`, value number 0,
- expected: 0.002, tolerance 2.e-4,
- actual: -0.00402077.

The value is recorded in `tn.log` as the actual value of data item
`post_point_dof_calcul` with index 1 and value number 0. The documented
input omits the target records, exits 0 and computes the same field. As
the values above show, the positive principal stress 0.00199967 at the
post point lies in value 2 of the record rather than in value 0.

## Sources

- GNU manual, chapter 4, section 4.10 ("Example 10: Shear of low-tension
  material (cracking)").
- Source input `examp10.dat` from the 2014 GNU example set
  (`validation-suite/test-2014/test/examp10.dat`).
- Mesh size and field values from the documented run: `examp10.flavia.msh`,
  `examp10.flavia.res` and `examp10.dbs`.
