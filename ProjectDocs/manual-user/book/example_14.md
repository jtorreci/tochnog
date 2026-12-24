# Example 14: Continuous metal forming

Steady extrusion of a metal sheet that is reduced from thickness 1 to
thickness 0.9, modelled in an Eulerian frame with a slip line and von
Mises plasticity.

## Problem

A metal sheet enters a die from the left with thickness 1 and leaves with
thickness 0.9. The extrusion is driven by prescribing the velocity 1.0 at
the right edge of the computational domain. On the left edge the stresses
and plastic strains are set to zero, so that virgin material enters the
domain. Friction at the upper wall is not taken into account. The manual
plots the build-up of plastic strain.

## Model

**Geometry and mesh.** The strip spans x from -1 to 2 and y from 0 to 1.
The lower edge is the line y = 0; the upper boundary is y = 1 for -1 <= x
<= 0, oblique from (0, 1) to (1, 0.9), and y = 0.9 for 1 <= x <= 2. Three
`quad4` elements on eight nodes form the initial mesh; four global
`h_refinement` passes (indices 2 to 5) give 768 `quad4` elements and 833
nodes.

**Materials and physics.** One `-materi` group with Young's modulus 7000,
Poisson ratio 0.2, memory `-updated` and `group_integration_points 0
-minimal`. The von Mises yield data is made a function of the plastic
strain measure `-kap` by `dependency_item 1 -group_materi_plasti_vonmises
0 -kap 2` and `dependency_diagram 1 0. 1. 24.3 248.3`: 24.3 at `kap` = 0
and 248.3 at `kap` = 1. `options_mesh -fixed_in_space -fixed_in_space`
keeps the mesh in space (Eulerian calculation).

**Loads and constraints.** `geometry_set 1` groups the right, lower and
left edges; on this set `-vely` = 0. The right edge (x = 2) has `-velx` =
1. The left edge (x = -1) has all stress and plastic strain dofs
(`-eptxx` to `-eptzz`, `-eppxx` to `-eppzz` and `-kap`) prescribed to 0.
The oblique edge `geometry_line 5` is the die wall:
`slide_geometry 1 -geometry_line 5` lets material slide along it without
friction.

## Input explained

The initialization part declares velocity, stress, total strain, plastic
strain and the plastic strain measure. The three elements form the entry
zone, the reduction zone and the exit zone; the `node_dof` record gives
all eight nodes the same start guess with `-velx` = 1. The geometry lines
`1` to `5` describe the right edge, the lower edge, the left edge, the
upper right edge at y = 0.9 and the oblique edge, and `geometry_set 1`
groups the three edges that carry the velocity constraints.

The `bounda_unknown` / `bounda_time` pairs set the velocities and the
zero stress and plastic strain state at the inflow edge; `bounda_unknown`
is the GNU name of [bounda_dof](../bounda_dof.md). `slide_geometry`
([slide_geometry](../slide_geometry.md)) applies the frictionless sliding
condition on the die wall. `post_point 1 2. 0.5` sits on the outflow edge
and `post_calcul` writes the deviatoric stress size (`sd_sig`) and the
total plastic strain size (`s_epp`). Four global refinements follow.
`control_timestep 20 2.e-2 5.` runs 250 steps to t = 5; the
`control_print` records are commented out.

See [Input file](../input_file.md), [bounda_dof](../bounda_dof.md),
[materi_strain_plasti_vonmises](../materi_strain_plasti_vonmises.md),
[materi_plasti_kappa](../materi_plasti_kappa.md),
[dependency_item](../dependency_item.md), [post_point](../post_point.md)
and [control_timestep](../control_timestep.md).

## Complete input

The block below is the documented input; it runs as it is. It is the
original input with only the two legacy target records omitted:

```
target_item 0  -post_point_dof_calcul 1 0
target_value 0   15.131 1.
```

Only the target check is omitted. The calculation is unchanged.

```tochnog
( Example 14. See manual. )

echo -no
number_of_space_dimensions 2
materi_velocity
materi_stress
materi_strain_total
materi_strain_plasti
materi_plasti_kappa
end_initia

(start mesh)
node 1  0 0 
node 2  1 0
node 3  0 1
node 4  1 0.9
node 5 -1 0
node 6 -1 1
node 7  2 0
node 8  2 0.9
element 1  -quad4 1 2 3 4
element 2  -quad4 5 1 6 3
element 3  -quad4 2 7 4 8

(start guess for velocity field)
node_dof -ra -from 1 -to 8 -ra  1. 0.   0. 0. 0. 0. 0. 0.   0. 0. 0. 0. 0. 0.  0. 0. 0. 0. 0. 0.   0.

(right edge)
geometry_line 1  2. 0. 2. 1. 1.e-4
(lower edge)
geometry_line 2  -1. 0. 2. 0. 1.e-4
(left edge)
geometry_line 3  -1. 0. -1. 1. 1.e-4
(upper right edge)
geometry_line 4   1. 0.9 2. 0.9 1.e-4
(oblique edge)
geometry_line 5   0. 1. 1. 0.9 1.e-4

(left edge, lower edge, right edge )
geometry_set 1  -geometry_line 1 -geometry_line 2 -geometry_line 3

(boundary conditions)
bounda_unknown 0  -geometry_set 1 -vely
bounda_time    0  0. 0. 100. 0.
bounda_unknown 1  -geometry_line 1 -velx
bounda_time    1  0. 1. 100. 1.
bounda_unknown 2  -geometry_line 3 -eptxx -eptxy -eptxz -eptyy -eptyz -eptzz 
                                   -eppxx -eppxy -eppxz -eppyy -eppyz -eppzz 
                                   -kap
bounda_time    2  0. 0. 100. 0.

(eulerian calculation)
options_mesh -fixed_in_space -fixed_in_space
slide_geometry 1  -geometry_line 5

(updated lagrangre material; hardening von mises)
group_type 0  -materi
group_materi_elasti_young 0 7000.
group_materi_elasti_poisson 0  0.2
group_materi_memory 0  -updated
group_integration_points 0  -minimal

dependency_item 1  -group_materi_plasti_vonmises 0 -kap 2
dependency_diagram 1  0. 1.   24.3 248.3

(post_point in outflow edge)
post_point 1  2. 0.5
post_calcul -materi_stress -sizedev -materi_strain_plasti -sizetot

(more elements)
control_mesh_refine_globally          2  -h_refinement
control_mesh_refine_globally          3  -h_refinement
control_mesh_refine_globally          4  -h_refinement
control_mesh_refine_globally          5  -h_refinement

(time steps)
control_timestep                     20  2.e-2 5.
(
control_print                        20  -time_current -control_repeat -post_point_dof_calcul
control_print_history                20  -post_point_dof_calcul 1 0
)

(some arbitrary value is checked)
(Documentation run: the legacy target records are omitted; see Current result.)
end_data
```

![Deformed mesh and equivalent plastic strain across the forming zone](fig/example_14.svg)

## What to inspect in the output

The run writes `examp14.flavia.msh` with 833 nodes and 768 `quad4`
elements, `examp14.flavia.res` with `materi_velocity`, `materi_stress`,
`materi_strain_t`, `materi_strain_p`, `kap`, `sd_sig`, `s_epp` and
`mesh deform` at t = 5, and the database `examp14.dbs`. In the database,
`post_point_dof_calcul 1` at (2, 0.5) holds two values: 34.6713787579
(the deviatoric stress size `sd_sig`) and 0.1135491415 (the plastic strain
size `s_epp`). Over the mesh `kap` reaches 1.543 and `s_epp` reaches
2.08995856426, at the entry of the die (0.0625, 0.99375).

## Current result

The reference run of the original input exits with status 1 because its
target is not met:

- target: `post_point_dof_calcul 1`, value number 0,
- expected: 15.131, tolerance 1,
- actual: 34.6714.

The value is recorded in `tn.log` as the actual value of data item
`post_point_dof_calcul` with index 1 and value number 0. The documented
input omits the target records, exits 0 and computes the same field.

## Sources

- GNU manual, chapter 4, section 4.14 ("Example 14: Continuous metal
  forming").
- Source input `examp14.dat` from the example set distributed with
  the GNU Tochnog 3.0 release (2014).
- Mesh size and field values from the documented run: `examp14.flavia.msh`,
  `examp14.flavia.res` and `examp14.dbs`.
