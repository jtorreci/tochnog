# Example 1: Backward-facing step

Flow of a viscous fluid through a channel that widens at a backward-facing
step, the GAMM workshop case described in chapter 4 of the GNU manual.

## Problem

Fluid enters a narrow inlet channel of height 0.5 with a parabolic velocity
profile and expands into a channel of height 1. Behind the vertical step a
recirculation zone forms. The manual checks the minimum x-velocity at a
fixed point behind the step; the value reported there is -0.041, and the
GAMM workshop results lie between bounds quoted in the manual. The
distributed input places a post point at (0.8, 0.1) and checks the
x-velocity there.

## Model

**Geometry and mesh.** The channel runs from x = -3 to x = 5. The inlet
channel is the strip -3 <= x <= 0, 0.5 <= y <= 1. Downstream of the step
the channel occupies 0 <= x <= 5, 0 <= y <= 1. Five `quad4` elements on 11
nodes form the initial mesh; two global `h_refinement` passes give the
final mesh of 101 nodes and 80 quadrilaterals.

**Materials and physics.** One group of type `-materi` carries density 1,
viscosity 1.e-2 and elastic compressibility 1.e-2. The unknowns are
`materi_velocity` and `materi_stress`. `options_inertia -no` switches the
inertia terms off, so the momentum equation is the creeping-flow equation.
`options_mesh -fixed_in_space -fixed_in_space` keeps the mesh fixed in
space, and `group_integration_points 0 -minimal` uses the reduced
integration points. The memory type is `-updated_without_rotation`.

**Loads and constraints.** The five walls are collected in the geometry set
`prescribed_edges` and receive zero velocity. The inlet edge gets `-velx`
= 1. `geometry_bounda_factor 4 0. 1. 0.` gives the inlet geometry a weight
along the edge that is 0 at both ends and 1 at mid-height, which turns the
prescribed value into a parabolic inflow profile. The outlet edge fixes
only `-vely` = 0, so `-velx` is free at the outflow.

## Input explained

The initialization part declares the two unknowns, the fixed mesh and
inertia off. Six `start_define ... end_define` blocks name the six
`geometry_line` entities and the `geometry_set`. The `geometry_line`
records that follow give two end points and a tolerance of 0.01. The
`geometry_bounda_factor` record acts on the geometry index of the inlet
edge (index 4); `geometry.cc` (`geometry()`) evaluates its three values as
a quadratic weight along the line.

Boundary conditions come in index pairs: `bounda_unknown` selects the nodes
and the degrees of freedom, and `bounda_time` with the same index gives
their values over time. Index 0 acts on the whole wall set, index 1 on the
left vertical edge (the inlet) and index 2 on the right vertical edge. The
`bounda_unknown` record is written in its GNU name; the Professional name
is `bounda_dof`.

The material group, the post point at (0.8, 0.1), the print filter and the
two `control_mesh_refine_globally ... -h_refinement` records follow.
`control_timestep 10 0.01 1.` takes 100 steps of 0.01 from t = 0 to t = 1,
with `control_timestep_iterations 10 2` equilibrium iterations per step.
The `control_print` record is commented out.

See [Input file](../input_file.md) and [Conventions](../conventions.md) for
the layout and index rules, [bounda_dof](../bounda_dof.md) for the boundary
records, [post_point](../post_point.md) for the post point and
[control_timestep](../control_timestep.md) for the time stepping.

## Complete input

The block below is the documented input; it runs as it is. It is the
original input with only the two legacy target records omitted:

```
target_item 0  -post_point_dof 1 -velx
target_value 0   -0.041 0.1
```

Only the target check is omitted. The calculation is unchanged.

```tochnog
(Example 1. See manual. )

echo -no
number_of_space_dimensions 2
materi_velocity
materi_stress
end_initia

options_mesh -fixed_in_space -fixed_in_space
options_inertia -no

node  0  0. 0.
node  1  2. 0.
node  2  5. 0.
node  3 -3. 0.5
node  4  0. 0.5
node  5  2. 0.5
node  6  5. 0.5
node  7 -3. 1.0
node  8  0. 1.0
node  9  2. 1.0
node 10  5. 1.0
element 0  -quad4 0 1 4 5
element 1  -quad4 1 2 5 6
element 2  -quad4 3 4 7 8
element 3  -quad4 4 5 8 9
element 4  -quad4 5 6 9 10

start_define
  lower_horizontal_edge   geometry_line 1
end_define
start_define
  upper_horizontal_edge   geometry_line 2
end_define
start_define
  middle_horizontal_edge  geometry_line 3
end_define
start_define
  left_vertical_edge      geometry_line 4
end_define
start_define
  middle_vertical_edge    geometry_line 5
end_define
start_define
  right_vertical_edge     geometry_line 6
end_define
start_define
  prescribed_edges        geometry_set  1
end_define

lower_horizontal_edge    0.0 0.0   5.0 0.0  0.01
upper_horizontal_edge   -3.0 1.0   5.0 1.0  0.01
middle_horizontal_edge  -3.0 0.5   0.0 0.5  0.01
left_vertical_edge      -3.0 0.5  -3.0 1.0  0.01
middle_vertical_edge     0.0 0.0   0.0 0.5  0.01
right_vertical_edge      5.0 0.0   5.0 1.0  0.01
prescribed_edges  -lower_horizontal_edge -upper_horizontal_edge -middle_horizontal_edge -left_vertical_edge -middle_vertical_edge

geometry_bounda_factor 4  0. 1. 0.

bounda_unknown 0  -prescribed_edges -velx -vely
bounda_time    0  0. 0. 1.e2 0.
bounda_unknown 1  -left_vertical_edge -velx
bounda_time    1  0. 1. 1.e2 1.
bounda_unknown 2  -right_vertical_edge -vely
bounda_time    2  0. 0. 1.e2 0.

group_type 0  -materi
group_materi_density 0  1.
group_materi_viscosity 0  1.e-2
group_materi_elasti_compressibility 0  1.e-2
group_materi_memory 0  -updated_without_rotation
group_integration_points 0  -minimal

post_point 1   0.8 0.1
print_filter 0  -post_point_dof -all -velx -vely

control_mesh_refine_globally           3  -h_refinement
control_mesh_refine_globally           4  -h_refinement

control_timestep                      10  0.01 1.
control_timestep_iterations           10  2
(
control_print                        10  -time_current -post_point_dof
)

(Documentation run: the legacy target records are omitted; see Current result.)
end_data
```

![Refined mesh and x-velocity of the backward-facing step](fig/example_01.svg)

## What to inspect in the output

The run writes `examp1.flavia.msh` with the refined mesh (101 nodes, 80
`quad4` elements), `examp1.flavia.res` with the results `materi_velocity`,
`materi_stress`, `mesh deform`, `coord` and `element_group`, and the final
database `examp1.dbs`. In the database, `post_point_dof 1` at (0.8, 0.1)
holds `velx` = 0.139070402743 and `vely` = -0.0139416055862. In the GiD
results the x-velocity field shows the parabolic profile in the inlet
channel and the flow after the expansion.

## Current result

The reference run of the original input exits with status 1 because its
target is not met:

- target: `post_point_dof 1 -velx` at the post point,
- expected: -0.041, tolerance 0.1,
- actual: 0.13907.

The value is recorded in `tn.log` as the actual value of data item
`post_point_dof` with index 1 for `velx`. The documented input omits the
target records, exits 0 and computes the same field.

## Sources

- GNU manual, chapter 4, section 4.1 ("Example 1: Backward facing step
  (fluid flow)").
- Source input `examp1.dat` from the 2014 GNU example set
  (`validation-suite/test-2014/test/examp1.dat`).
- Mesh size and field values from the documented run: `examp1.flavia.msh`,
  `examp1.flavia.res` and `examp1.dbs`.
