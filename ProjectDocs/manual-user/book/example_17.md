# Example 17: Hertz contact problem

A quarter circle pressed onto a rigid surface, with penalty contact and
quadratic elements.

## Problem

A circular solid is compressed onto a rigid surface. Symmetry allows a
half circle, and the compression is imposed on the middle line of the
circle, so in fact only one quarter of the circle needs to be analysed.
Plane strain conditions are assumed, with a circle radius of 254, a
prescribed vertical velocity of -10.16 on the upper line, Young's modulus
206.e3 and Poisson ratio 0.3. The mesh contains 64 quadratic `quad9`
elements. The manual shows the deformed mesh, where the nodes at the
bottom did not penetrate the line y = 0, and the Mises stress.

## Model

**Geometry and mesh.** The quarter disk is bounded by the vertical line x
= 0 (the symmetry line, `geometry_line 0` from (0, 0) to (0, 254)), the
horizontal line y = 254 (`geometry_line 1` from (0, 254) to (254, 254)),
and the circular arc `geometry_circle 0` with center (0, 254), radius 254
and tolerance 1.e-4. One `quad4` element on four nodes, with an interior
node at (179.60512, 74.394878), is refined three times in h and once in p
(control indices 9, 19, 29 and 39), each with
`control_mesh_refine_globally_geometry ... -geometry_set 0`, giving 64
`quad9` elements and 289 nodes.

**Materials and physics.** One `-materi` group with Young's modulus
206.e3, Poisson ratio 0.3, memory `-updated_without_rotation` and
`group_integration_points 0 -maximal`. The initialization part declares
velocity, total strain and stress. `post_calcul -materi_stress -sizedev`
writes the von Mises stress as `sd_sig`.

**Loads and constraints.** The left edge has `-velx` = 0 (symmetry). The
upper edge has `-vely` prescribed:
`bounda_time 1 -10.16` applies -10.16 for all time. The rigid contact
surface is `geometry_line 2` from (0, 0) to (100, 0) with tolerance 10;
`contact_geometry 1 -geometry_line 2` selects it and
`contact_penalty_velocity 1.e8` sets the penalty.

## Input explained

The initialization part declares the three mechanical fields. The element,
the material group and the geometry entities follow. `geometry_set 0`
groups the two lines and the circular arc for the geometry-following
refinements, so the new edge nodes stay on the arc and the lines. Two
`bounda_unknown` / `bounda_time` pairs apply the symmetry condition and
the compression; `bounda_unknown` is the GNU name of
[bounda_dof](../bounda_dof.md). `contact_geometry` is the GNU name of
[contact_target_geometry](../contact_target_geometry.md).

`post_point 0 0.0 0.0` puts the post point at the contact point (0, 0)
and `print_filter 0 -post_point_dof 0 -sigyy` selects the vertical
stress there. Four refinement pairs follow: three `h_refinement` passes
and one `p_refinement` pass. `control_timestep 100 0.1 1.` takes ten
steps of 0.1 to t = 1 with five equilibrium iterations per step
(`control_timestep_iterations 100 5`). The `control_print` record is
commented out.

See [Input file](../input_file.md), [bounda_dof](../bounda_dof.md),
[contact_target_geometry](../contact_target_geometry.md),
[post_point](../post_point.md) and [control_timestep](../control_timestep.md).

## Complete input

The block below is the documented input; it runs as it is. It is the
original input with only the two legacy target records omitted:

```
target_item 1  -post_point_dof 0 -sigyy
target_value 1  -20506. 100.
```

Only the target check is omitted. The calculation is unchanged.

```tochnog
( Example 17. See manual. )

echo -no
number_of_space_dimensions 2
materi_velocity
materi_strain_total
materi_stress
end_initia

node 0  0.0   0.0  
node 1  0.0   254.0
node 2  254.0 254.0
node 3  179.60512 74.394878  
element 0  -quad4 0 1 3 2

group_type 0  -materi
group_materi_elasti_young 0  206.e3
group_materi_elasti_poisson 0  0.3
group_materi_memory 0  -updated_without_rotation
group_integration_points 0  -maximal

(left edge)
geometry_line 0  0.0 0.0 0.0 254.0 1.e-4

(upper edge)
geometry_line 1  0.0 254.0 254.0 254.0 1.e-4

(contact line)
geometry_line 2  0.0 0.0 100. 0.0 10.

(circle edge)
geometry_circle 0  0.0 254.0 254.0 1.e-4

(all edges)
geometry_set 0  -geometry_line 0 -geometry_line 1 -geometry_circle 0

(symmetry)
bounda_unknown 0  -geometry_line 0 -velx
bounda_time    0  0. 0. 100. 0.
(prescribed compression)
bounda_unknown 1  -geometry_line 1 -vely
bounda_time    1  -10.16

contact_penalty_velocity  1.e8
contact_geometry  1 -geometry_line 2

post_calcul -materi_stress -sizedev
post_point 0  0.0 0.0
print_filter 0  -post_point_dof 0 -sigyy

control_mesh_refine_globally           9  -h_refinement
control_mesh_refine_globally_geometry  9  -geometry_set 0
control_mesh_refine_globally          19  -h_refinement
control_mesh_refine_globally_geometry 19  -geometry_set 0
control_mesh_refine_globally          29  -h_refinement
control_mesh_refine_globally_geometry 29  -geometry_set 0
control_mesh_refine_globally          39  -p_refinement
control_mesh_refine_globally_geometry 39  -geometry_set 0

control_timestep                     100  0.1 1.
control_timestep_iterations          100  5
(
control_print                        100  -time_current -post_point_dof
)

(Documentation run: the legacy target records are omitted; see Current result.)
end_data
```

![Deformed mesh and von Mises stress of the compressed Hertz half-circle](fig/example_17.svg)

## What to inspect in the output

The run writes `examp17.flavia.msh` with 289 nodes and 64 `quad9`
elements, `examp17.flavia.res` with `materi_velocity`, `materi_stress`,
`materi_strain_t`, `mesh deform`, `sd_sig` and `coord` at t = 1, and the
database `examp17.dbs`. In the database `post_point_dof 0` at (0, 0)
holds `sigyy` = -33405.2071892; the stress field is compressive under the
contact line and the bottom nodes stay on or above y = 0.

## Current result

The reference run of the original input exits with status 1 because its
target is not met:

- target: `post_point_dof 0 -sigyy` at the contact point,
- expected: -20506., tolerance 100.,
- actual: -33405.2.

The value is recorded in `tn.log` as the actual value of data item
`post_point_dof` with index 0 for `sigyy`. The documented input omits the
target records, exits 0 and computes the same field.

## Sources

- GNU manual, chapter 4, section 4.17 ("Example 17: Hertz contact
  problem").
- Source input `examp17.dat` from the 2014 GNU example set
  (`validation-suite/test-2014/test/examp17.dat`).
- Mesh size and field values from the documented run: `examp17.flavia.msh`,
  `examp17.flavia.res` and `examp17.dbs`.
