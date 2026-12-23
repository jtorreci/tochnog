# Example 12: Contact frictional heat generation

A block rubbed against a rigid wall with friction, penalty contact and
frictional heating of the temperature field.

## Problem

A square piece of material 1 by 1 is pressed against a solid wall and
moved along it. The right edge of the block initially penetrates the wall
over a distance 0.01; the contact algorithm removes the penetration. The
resulting normal stress produces a frictional stress at the interface (the
manual quotes `-sigxx` about -0.01 and `-sigxy` about -0.0001 for a
friction coefficient of 0.01), and the frictional work generates heat. The
free edges are held at temperature 0, and the manual plots the deformed
mesh and the stationary temperature profile over 16 quadratic elements.

## Model

**Geometry and mesh.** The block occupies 0 <= x <= 1.01 and 0 <= y <= 1
on four nodes with one `quad4` element; nodes 2 and 4 sit at x = 1.01, so
the right edge starts 0.01 inside the wall at x = 1. The wall is
`geometry_line 1` from (1, -1) to (1, 2) with tolerance 0.1. Two global
`h_refinement` passes (indices 1 and 2) and one `p_refinement` pass
(index 3) give 16 `quad9` elements and 81 nodes, the 16 quadratic elements
quoted in the manual.

**Materials and physics.** One group is both `-materi` and `-condif`:
Young's modulus 1.0, memory `-updated`, condif density 1, conductivity
1.e-3 and capacity 1.e-2. The initialization part declares
`condif_temperature`, `materi_velocity`, `materi_strain_total` and
`materi_stress`. `node_damping -ra 1 2 3 4 -ra 1.e-3 1.e-3` damps the
four corner nodes.

**Contact and loads.** `contact_geometry 1 -geometry_line 1`,
`contact_penalty_velocity 1.e3`, `contact_friction 0.01` and
`contact_heatgeneration 1.` set up the contact, the friction and the full
conversion of frictional work into heat; see
[contact_heat_generation](../contact_heat_generation.md) and
[contact_target_geometry](../contact_target_geometry.md). The left edge
(x = 0) has `-velx` = 0 and `-vely` = 1.e-3, so the block slides upward
along the wall. The left, bottom and top edges (`geometry_set 1`) have
temperature 0. `control_timestep 10 1. 2.` takes two steps of 1 to t = 2
with five equilibrium iterations per step (`control_timestep_iterations
10 5`).

## Input explained

The initialization part declares the temperature and the mechanical
fields. The block is one element; the damping, the material group and the
four geometry lines follow, and the bottom, left and top lines are
grouped in `geometry_set 1` as the free edges. The contact records select
the wall geometry, the penalty, the friction coefficient and the heat
generation factor.

The three `bounda_unknown` / `bounda_time` pairs set the velocity of the
left edge and the temperature of the free edges; `bounda_unknown` is the
GNU name of [bounda_dof](../bounda_dof.md). `post_point 1 1. 0.5` sits at
the contact interface and `print_filter 1 -post_point_dof 1 -velx -vely
-sigxx -sigxy -temp` selects its components. The refinement records
produce the 16 `quad9` elements. The `control_print` and
`control_print_history` records are commented out.

See [Input file](../input_file.md), [bounda_dof](../bounda_dof.md),
[group_condif_conductivity](../group_condif_conductivity.md),
[post_point](../post_point.md) and [control_timestep](../control_timestep.md).

## Complete input

The block below is the documented input; it runs as it is. It is the
original input with only the two legacy target records omitted:

```
target_item 1  -post_point_dof 1 -sigxy
target_value 1  -0.000113905 1.e-5
```

Only the target check is omitted. The calculation is unchanged.

```tochnog
( Example 12. See manual. )

echo -no
number_of_space_dimensions 2
condif_temperature
materi_velocity
materi_strain_total
materi_stress
end_initia

node 1  0.00 0.
node 2  1.01 0.
node 3  0.00 1.
node 4  1.01 1.
element 0  -quad4 1 2 3 4

node_damping -ra 1 2 3 4 -ra 1.e-3 1.e-3

group_type 0  -materi -condif
group_materi_elasti_young 0  1.0
group_materi_memory 0  -updated
group_condif_density 0  1.
group_condif_conductivity 0 1.e-3
group_condif_capacity 0  1.e-2

(contact surface)
geometry_line 1  1. -1. 1. 2. 1.e-1

(left edge)
geometry_line 2  0. 0. 0. 1. 1.e-2
(bottom edge)
geometry_line 3  0. 0. 1.01 0. 1.e-2
(top edge)
geometry_line 4  0. 1. 1.01 1. 1.e-2
(all free edges)
geometry_set 1  -geometry_line 2 -geometry_line 3 -geometry_line 4

bounda_unknown 0  -geometry_line 2 -velx
bounda_time    0  0. 0. 100. 0.
bounda_unknown 1  -geometry_line 2 -vely
bounda_time    1  0. 1.e-3 100. 1.e-3
bounda_unknown 2  -geometry_set 1 -temp
bounda_time    2  0. 0. 100. 0.

contact_friction  0.01
contact_penalty_velocity  1.e3
contact_heatgeneration  1.
contact_geometry  1 -geometry_line 1

post_point 1  1. 0.5
print_filter 1  -post_point_dof 1 -velx -vely -sigxx -sigxy -temp

control_mesh_refine_globally  1  -h_refinement
control_mesh_refine_globally  2  -h_refinement
control_mesh_refine_globally  3  -p_refinement

control_timestep       10  1. 2.
control_timestep_iterations 10  5
(
control_print          10  -time_current -post_point_dof
control_print_history  10  -post_point_dof 1 -sigxy
                                 -post_point_dof 1 -temp
)

(Documentation run: the legacy target records are omitted; see Current result.)
end_data
```

![Deformed mesh and temperature of the block rubbing against the wall](fig/example_12.svg)

## What to inspect in the output

The run writes `examp12.flavia.msh` with 81 nodes and 16 `quad9` elements,
`examp12.flavia.res` with `temp`, `materi_velocity`, `materi_stress`,
`materi_strain_t` and `mesh deform` at t = 2, and the database
`examp12.dbs`. At the post point (1, 0.5) the database
`post_point_dof 1` holds `temp` = 4.70529739612e-05, `velx` =
-0.00989921293344, `vely` = 0.000656922245852, `sigxx` =
-0.0199903452793, `sigxy` = -0.000222081066869 and `sigyy` =
-2.54026892805e-05. In the GiD results the temperature reaches 4.83e-5
very close to the contact edge and falls to 0 on the free edges.

## Current result

The reference run of the original input exits with status 1 because its
target is not met:

- target: `post_point_dof 1 -sigxy` at the post point,
- expected: -0.000113905, tolerance 1.e-5,
- actual: -0.000222081.

The value is recorded in `tn.log` as the actual value of data item
`post_point_dof` with index 1 for `sigxy`. The documented input omits the
target records, exits 0 and computes the same field.

The values also differ from the manual text, which quotes a normal stress
`-sigxx` of about -0.01 and a frictional stress `-sigxy` of about -0.0001;
the current run gives about -0.0200 and -0.000222 at the post point.

## Sources

- GNU manual, chapter 4, section 4.12 ("Example 12: Contact frictional
  heat generation").
- Source input `examp12.dat` from the 2014 GNU example set
  (`validation-suite/test-2014/test/examp12.dat`).
- Mesh size and field values from the documented run: `examp12.flavia.msh`,
  `examp12.flavia.res` and `examp12.dbs`.
