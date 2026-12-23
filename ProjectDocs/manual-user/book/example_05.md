# Example 5: Inverse modeling of indenter test

Estimation of the Young's modulus of a plate from a measured displacement
under a concentrated top load, using the inverse iteration records.

## Problem

A plate 1 by 1 is clamped at the bottom and loaded at the middle of its
top edge by a concentrated load of -0.0001 in the y-direction. The
y-displacement at the loaded point is measured and used to estimate the
Young's modulus. The manual states the measured displacement as -0.00025571
and starts the estimation at Young's modulus 0.2; the target is 1.0, which
the manual reaches after nine iterations. The distributed input uses four
quadratic elements and feeds the inverse iteration with the measured
displacement -5.55415e-05.

## Model

**Geometry and mesh.** A unit square from 0 to 1 in x and y. One `quad4`
element on four nodes is first refined in p (`control_mesh_refine_globally
0 -p_refinement`, a `quad9` element) and then refined in h once
(`control_mesh_refine_globally 1 -h_refinement`), which gives four `quad9`
elements and 25 nodes. The manual quotes four quadratic elements.

**Materials and physics.** One `-materi` group with Young's modulus 0.2
and memory `-total` (total Lagrange). The unknowns are
`materi_displacement`, `materi_velocity`, `materi_strain_total` and
`materi_stress`. `node_damping -ra 1 2 3 4 -ra 5.e-3 5.e-3` adds nodal
damping to the four corner nodes.

**Loads and constraints.** `geometry_line 1` is the bottom edge y = 0 with
tolerance 1.e-4; `bounda_unknown 1 -geometry_line 1 -velx -vely` with
`bounda_time 1 0. 0. 1000. 0.` clamps it. `geometry_point 1` is the point
(0.5, 1) with tolerance 1.e-4; `bounda_force 2 -geometry_point 1 -vely`
with `bounda_time 2 0. 0. 1. -1.e-4 1000. -1.e-4` applies the downward
load of 1.e-4, ramped up over the first time unit and then held.

## Input explained

The initialization part declares displacement, velocity, total strain and
stress. The mesh, the damping and the material group follow. The two
boundary conditions pair `bounda_unknown` / `bounda_force` with
`bounda_time` through their index; `bounda_unknown` is the GNU name of
[bounda_dof](../bounda_dof.md). `post_point 1 0.5 0.5` places the post
point at the centre and `print_filter 1 -post_point_dof 1 -disy` selects
its vertical displacement.

The inverse machinery is the group of records at the end:

- `inverse_iterations 10` sets the number of inverse updates.
- `inverse_parameter 1 -group_materi_elasti_young 0 0` names the data item
  that is adjusted: value 0 of the Young's modulus record of group 0.
- `inverse_target 1 -post_point_dof 1 -disy` names the calculated quantity
  that must reach the measurement.
- `inverse_target_data 1 -5.55415e-05 1.0` gives the measured value and
  its scale.

`control_timestep 10 1. 1.` runs one step of 1. The `control_print`
record that would print the inverse iteration number and the current
Young's modulus is commented out.

See [Input file](../input_file.md), [bounda_dof](../bounda_dof.md),
[group_materi_elasti_poisson](../group_materi_elasti_poisson.md),
[post_point](../post_point.md) and [control_timestep](../control_timestep.md).

## Complete input

The block below is the documented input; it runs as it is. It is the
original input with only the two legacy target records omitted:

```
target_item 1  -group_materi_elasti_young 0 0
target_value 1  1.0 1.e-2
```

Only the target check is omitted. The calculation is unchanged.

```tochnog
( Example 5. See manual. )

echo -no
number_of_space_dimensions 2
materi_displacement
materi_velocity
materi_strain_total
materi_stress
end_initia

node 1  0 0
node 2  1 0
node 3  0 1
node 4  1 1
element 1  -quad4 1 2 3 4

node_damping -ra 1 2 3 4 -ra 5.e-3 5.e-3

group_type 0  -materi
group_materi_elasti_young   0  0.2
group_materi_memory 0  -total

geometry_line 1  0. 0. 1. 0. 1.e-4
geometry_point 1  0.5 1. 1.e-4
post_point 1  0.5 0.5

bounda_unknown 1  -geometry_line 1 -velx -vely
bounda_time    1  0. 0. 1000. 0.
bounda_force   2  -geometry_point 1 -vely
bounda_time    2  0. 0. 1. -1.e-4 1000. -1.e-4

print_filter 1  -post_point_dof 1 -disy

control_mesh_refine_globally  0  -p_refinement
control_mesh_refine_globally  1  -h_refinement

control_timestep             10  1. 1.
(
control_print                20  -inverse_iteration_number -post_point_dof -materi_elasti_young
)

inverse_iterations   10
inverse_parameter 1  -group_materi_elasti_young 0 0
inverse_target 1  -post_point_dof 1 -disy
inverse_target_data 1 -5.55415e-05 1.0

(Documentation run: the legacy target records are omitted; see Current result.)
end_data
```

![Quadratic mesh and vertical displacement of the indenter plate](fig/example_05.svg)

## What to inspect in the output

The run writes `examp5.flavia.msh` with 25 nodes and four `quad9` elements,
`examp5.flavia.res` with `materi_displace`, `materi_velocity`,
`materi_strain_t`, `materi_stress` and `mesh deform`, and the database
`examp5.dbs`. In the database the inverse iteration has reached
`group_materi_elasti_young 0` = 1.03527892815, `inverse_iteration_number`
is 10, and at the post point `post_point_dof 1` holds `disy` =
-5.55364510653e-05, close to the inverse target -5.55415e-05.

## Current result

The reference run of the original input exits with status 1 because its
target is not met:

- target: `group_materi_elasti_young 0`, value number 0 (the Young's
  modulus of group 0),
- expected: 1.0, tolerance 1.e-2,
- actual: 1.03528.

The value is recorded in `tn.log` as the actual value of data item
`group_materi_elasti_young` with index 0 and value number 0. The
documented input omits the target records, exits 0 and computes the same
modulus.

The input disagrees with the manual in the measured displacement: the
manual quotes -0.00025571, while the `inverse_target_data` record of the
input gives -5.55415e-05. The manual also lists a Young's modulus of 1.000
after iteration 9; the current program stops at 1.03528 after its ten
updates.

## Sources

- GNU manual, chapter 4, section 4.5 ("Example 5: Inverse modeling of
  indenter test").
- Source input `examp5.dat` from the 2014 GNU example set
  (`validation-suite/test-2014/test/examp5.dat`).
- Mesh size and field values from the documented run: `examp5.flavia.msh`,
  `examp5.flavia.res` and `examp5.dbs`.
