# Example 4: Two-dimensional convection and diffusion

Convection and diffusion of heat on a 1 by 1 square with distorted linear
quadrilaterals, a strong boundary layer and the iterative Bi-CG solver.

## Problem

The convection velocity and the conductivity are chosen so that a boundary
layer in the y-direction has an exact solution. The manual uses the node
values at (0.7, 0.6) to judge the spatial stabilization: the exact
solution is 1, the 4-noded quadrilateral solution is about 0.95, and a
triangular mesh would give about 1.001. The distributed input checks the
temperature at node 4, which is the node at (0.7, 0.6), against 0.95.

## Model

**Geometry and mesh.** A unit square with nine nodes and four `quad4`
elements. The interior node 4 is moved to (0.7, 0.6), so the four
quadrilaterals are distorted.

**Materials and physics.** One group of type `-condif` has density 1,
capacity 1, conductivity 0.01 and a flow velocity of (0, 10)
(`group_condif_flow 0 0. 10.`). The only unknown is `-temp`
(`condif_temperature`). `node_dof -ra -from 1 -to 9 -ra 1.` initializes
every node to temperature 1 as a first estimate.

**Loads and constraints.** `geometry_line 0` is the bottom edge y = 0 and
`geometry_line 1` is the top edge y = 1, both with tolerance 1.e-4.
`bounda_unknown 0 -geometry_line 0 -temp` with `bounda_time 0 0. 1.
1.e6 1.` fixes the bottom edge at temperature 1. `bounda_unknown 1
-geometry_line 1 -temp` with `bounda_time 1 0. 0. 1.e6 0.` fixes the top
edge at temperature 0.

## Input explained

The initialization part declares the temperature unknown. The nodes come
first in this input (`node 9` before `node 1`), followed by the four
elements. The two `geometry_line` records mark the bottom and top edges.
Two `bounda_unknown` / `bounda_time` pairs prescribe the temperatures;
`bounda_unknown` is the GNU name of [bounda_dof](../bounda_dof.md). The
`-ra -from 1 -to 9` range in `node_dof` sets the initial temperature of
all nine nodes; see [ranges](../ranges.md) for the range form.

`print_filter 0 -node_dof 4 -temp` selects the temperature at node 4 for
the printed output. `control_timestep 10 1. 3.` runs three steps of 1 to
t = 3, and `control_options_solver 10 -matrix_iterative_bicg` selects the
iterative Bi-CG matrix solver. The `control_print` records are commented
out. The target records at the end remain in the input and are checked at
the end of the calculation; see [check_target](../check_target.md) for the
target mechanism.

See [Input file](../input_file.md), [conventions](../conventions.md),
[group_condif_conductivity](../group_condif_conductivity.md) and
[control_timestep](../control_timestep.md).

## Complete input

The block below is the documented input; it is the original input and runs
as it is, including its target records.

```tochnog
( Example 4. See manual.)

echo -no
number_of_space_dimensions 2
condif_temperature
end_initia

node 9  0.0 0.0
node 1  0.5 0.0 
node 2  1.0 0.0
node 3  0.0 0.5
node 4  0.7 0.6 
node 5  1.0 0.5
node 6  0.0 1.0 
node 7  0.5 1.0 
node 8  1.0 1.0
element 1  -quad4 9 1 3 4
element 2  -quad4 1 2 4 5
element 3  -quad4 3 4 6 7
element 4  -quad4 4 5 7 8

geometry_line 0  0. 0. 1. 0.  1.e-4
geometry_line 1  0. 1. 1. 1.  1.e-4

bounda_unknown 0  -geometry_line 0 -temp
bounda_time    0  0. 1. 1.e6 1.
bounda_unknown 1  -geometry_line 1 -temp
bounda_time    1  0. 0. 1.e6 0.

group_type 0  -condif
group_condif_density 0  1.0
group_condif_capacity 0  1.0
group_condif_conductivity 0  0.01
group_condif_flow 0  0. 10.

node_dof -ra -from 1 -to 9 -ra 1.

print_filter 0  -node_dof 4 -temp

control_timestep              10  1. 3.
control_options_solver        10  -matrix_iterative_bicg
(
control_print                 10  -time_current -node_dof
control_print_history         10 -node_dof 4 -temp
)

target_item 0  -node_dof 4 -temp
target_value 0  0.95 0.05
end_data
```

![Temperature field of the convection-diffusion square at the final time](fig/example_04.svg)

## What to inspect in the output

The run writes `examp4.flavia.msh` with nine nodes and four `quad4`
elements, `examp4.flavia.res` with the temperature `temp` and the
coordinates at t = 3, and `examp4.dbs` with the final database. Node 4 at
(0.7, 0.6) has temperature 0.984569750056 at t = 3, against 0.95 in the
manual. The temperature field shows the boundary layer between the bottom
edge at 1 and the top edge at 0, convected in the y-direction.

## Current result

The reference run of the input exits 0, including its target check:

- target: `node_dof 4 -temp`,
- expected: 0.95, tolerance 0.05,
- actual: 0.984569750056.

The value is within the tolerance band, so the run completes without an
error entry in `tn.log`.

## Sources

- GNU manual, chapter 4, section 4.4 ("Example 4: Two-dimensional
  convection and diffusion").
- Source input `examp4.dat` from the 2014 GNU example set
  (`validation-suite/test-2014/test/examp4.dat`).
- Mesh and field values from the documented run: `examp4.flavia.msh`,
  `examp4.flavia.res` and `examp4.dbs`.
