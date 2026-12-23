# Example 18: Thermally induced stresses in plate

A plate heated along one edge and cooled by convection on the other
edges, with the resulting thermal stresses in plane stress.

## Problem

A plate of size 1 by 1 is initially stress free and in thermal equilibrium
with its environment: all initial temperatures are 0. The left edge is
then held at temperature 1, which heats the plate. The other edges convect
heat to an environment at temperature 0 with a convection coefficient of
1.e3, and the conductivity of the plate is 50. A mesh of 16 by 16 linear
elements is used. The plate cannot deform at its left edge but is free
otherwise; the Young's modulus is 206.e9, the Poisson ratio 0.3, the
thermal expansion coefficient is 8.4e-4, and plane stress is assumed. The
manual shows the stationary temperature and the von Mises stress.

## Model

**Geometry and mesh.** The unit square from 0 to 1 in x and y, starting
with one `quad4` element on four nodes. Four global `h_refinement` passes
(control indices 1 to 4) give 256 `quad4` elements and 289 nodes, the 16 by
16 mesh of the manual.

**Materials and physics.** One group is both `-materi` and `-condif`:
Young's modulus 206.e9, Poisson ratio 0.3, memory
`-updated_without_rotation`, linear expansion coefficient 8.4e-4, plane
stress (`group_materi_membrane -yes`) and conductivity 50. The
initialization part declares `condif_temperature`, `materi_velocity`,
`materi_strain_total` and `materi_stress`. `post_calcul -materi_stress
-sizedev` writes the von Mises stress as `sd_sig`.

**Loads and constraints.** `geometry_line 0` is the left edge x = 0,
`geometry_line 1` the bottom edge, `geometry_line 2` the right edge and
`geometry_line 3` the top edge. `geometry_set 1` groups the bottom, right
and top edges as the convection edges.
`condif_convection 1 1.e3 0.` sets the convection coefficient 1.e3 and the
environmental temperature 0, and `condif_convection_geometry 1
-geometry_set 1` applies it to the three edges. The left edge has
temperature prescribed from 0 to 1 over the first time unit and then held
at 1, and its velocities `-velx` and `-vely` are 0.

## Input explained

The initialization part declares the temperature and the three mechanical
fields. The element, material group and geometry lines follow. The
convection coefficient and its geometry are paired by their index.
`bounda_unknown` with index 0 prescribes the temperature of the left edge
and with index 1 its velocities; `bounda_unknown` is the GNU name of
[bounda_dof](../bounda_dof.md). The four `control_mesh_refine_globally ...
-h_refinement` records build the 16 by 16 mesh. `post_point 1 0.1 0.5`
monitors the stress at (0.1, 0.5), and `print_filter` is absent: the
commented `control_print` record selects the post calculation values.
`control_timestep 10 1. 1.0` takes one step to t = 1 with ten equilibrium
iterations (`control_timestep_iterations 10 10`).

See [Input file](../input_file.md), [bounda_dof](../bounda_dof.md),
[group_materi_expansion_linear](../group_materi_expansion_linear.md),
[group_materi_membrane](../group_materi_membrane.md),
[group_condif_conductivity](../group_condif_conductivity.md),
[post_point](../post_point.md) and [control_timestep](../control_timestep.md).

## Complete input

The block below is the documented input; it runs as it is. It is the
original input with only the two legacy target records omitted:

```
target_item 1  -post_point_dof_calcul 1 0
target_value 1  6.07489e+07  1.e6
```

Only the target check is omitted. The calculation is unchanged.

```tochnog
( Example 18. See manual. )

echo -no
number_of_space_dimensions 2
condif_temperature
materi_velocity
materi_strain_total
materi_stress
end_initia

node 0  0.0 0.0  
node 1  1.0 0.0
node 2  0.0 1.0
node 3  1.0 1.0  
element 0  -quad4 0 1 2 3

group_type 0  -materi -condif
group_materi_elasti_young 0  206.e9
group_materi_elasti_poisson 0  0.3
group_materi_memory 0  -updated_without_rotation
group_materi_expansion_linear 0  8.4e-4
group_materi_membrane 0  -yes
group_condif_conductivity 0  50.0

(left edge)
geometry_line 0  0.0 0.0 0.0 1.0 1.e-4

(bottom edge)
geometry_line 1  0.0 0.0 1.0 0.0 1.e-4

(right edge)
geometry_line 2  1.0 0.0 1.0 1.0 1.e-4

(top edge)
geometry_line 3  0.0 1.0 1.0 1.0 1.e-4

(convection edges)
geometry_set 1  -geometry_line 1 -geometry_line 2 -geometry_line 3

condif_convection 1  1.e3 0.
condif_convection_geometry 1  -geometry_set 1

bounda_unknown 0  -geometry_line 0 -temp
bounda_time    0  0. 0. 1. 1. 100. 1.
bounda_unknown 1  -geometry_line 0 -velx -vely
bounda_time    1  0. 0. 100. 0.

post_calcul -materi_stress -sizedev
post_point 1  0.1 0.5

control_mesh_refine_globally        1  -h_refinement
control_mesh_refine_globally        2  -h_refinement
control_mesh_refine_globally        3  -h_refinement
control_mesh_refine_globally        4  -h_refinement

control_timestep                   10  1. 1.0
control_timestep_iterations        10  10
(control_print                     10  -time_current -post_point_dof_calcul)

(Documentation run: the legacy target records are omitted; see Current result.)
end_data
```

![Temperature and von Mises stress of the thermally loaded plate](fig/example_18.svg)

## What to inspect in the output

The run writes `examp18.flavia.msh` with 289 nodes and 256 `quad4`
elements, `examp18.flavia.res` with `temp`, `materi_velocity`,
`materi_stress`, `materi_strain_t`, `sd_sig` and `mesh deform` at t = 1,
and the database `examp18.dbs`. The temperature falls from 1 at the left
edge to 0.0033 at the far corner. The stress reaches about 1.9e8 in
compression at the clamped left edge. At (0.1, 0.5) the database
`post_point_dof_calcul 1` holds 86118193.4838 for the von Mises stress.

## Current result

The reference run of the original input exits with status 1 because its
target is not met:

- target: `post_point_dof_calcul 1`, value number 0,
- expected: 6.07489e+07, tolerance 1.e6,
- actual: 8.61182e+07.

The value is recorded in `tn.log` as the actual value of data item
`post_point_dof_calcul` with index 1 and value number 0. The documented
input omits the target records, exits 0 and computes the same field. The
manual quotes no stress value for this point.

## Sources

- GNU manual, chapter 4, section 4.18 ("Example 18: Thermally induced
  stresses in plate").
- Source input `examp18.dat` from the 2014 GNU example set
  (`validation-suite/test-2014/test/examp18.dat`).
- Mesh size and field values from the documented run: `examp18.flavia.msh`,
  `examp18.flavia.res`, `examp18.dbs` and `tn.log`.
