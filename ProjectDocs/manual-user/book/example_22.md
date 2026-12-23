# Example 22: Constant volume cylindrical compression with Modified Cam Clay

Undrained triaxial compression of Weald clay on a single axisymmetric
element, with the Modified Cam Clay model.

## Problem

In soil mechanics, constant volume cylindrical compression represents the
undrained triaxial test. The manual describes a single `quad4` element
under axisymmetric conditions, small deformations, and the Weald clay
parameters of the Modified Cam Clay model. The initial effective stress is
isotropic with a mean stress of 207 kN/m2, the void ratio stays constant
during the compression because volume is held constant, and the initial
pre-consolidation mean pressure is given as a history variable. The manual
shows the stress-strain curve and the stress path against the analytical
solution. The distributed input checks the history variable `hisv1` (the
pre-consolidation pressure) against 264.5 at the end of the loading.

## Model

**Geometry and mesh.** A single `quad4` element from 0 to 1 in x and y on
four nodes. `group_axisymmetric 0 -yes` makes the element axisymmetric, so
x is the radial coordinate. `options_mesh -fixed_in_space
-fixed_in_space` keeps the mesh fixed.

**Materials and physics.** One group with memory
`-updated_without_rotation`, Cam Clay plasticity
`group_materi_plasti_camclay 0 0.882 0.031 0.088` and elastic shear
modulus `group_materi_elasti_camclay_g 0 3000.`. The three values of the
Cam Clay record are the parameters `M`, `kappa` and `lambda`; the group
record and the Cam Clay history are described in
[materi_plasti_camclay_history](../materi_plasti_camclay_history.md).
The initialization part declares `materi_velocity`, `materi_strain_total`,
`materi_strain_plasti`, `materi_stress` and `materi_history_variables 2`,
which creates the two history dofs `hisv0` (void ratio `e`) and `hisv1`
(pre-consolidation pressure `p0`).

**Loads and constraints.** `left_edge` is x = 0, `lower_edge` y = 0,
`upper_edge` y = 1 and `right_edge` x = 1, all with tolerance 1.e-5. The
left edge has `-velx` = 0 and the lower edge `-vely` = 0. The upper edge
is compressed with `-vely` = -1, and the right edge expands with `-velx` =
0.5; the velocity field 0.5, -1, 0.5 has zero volume rate, which gives the
constant volume condition.

**Initial state.** `node_dof -ra 1 2 3 4 -ra ...` gives every node the same
initial vector: stresses `sigxx`, `sigyy` and `sigzz` = -207, history
variable `hisv0` = 0.627 and `hisv1` = 207.0 (the comment in the input
marks these as `e`, `p0`).

## Input explained

The initialization part declares the fields and the two history
variables. The node coordinates and the element are given; `node_dof` sets
the isotropic initial stress and the two initial history variables.
`start_define ... end_define` names the four edges and the following
`geometry_line` records define them. Four `bounda_unknown` / `bounda_time`
pairs apply the constant velocity field; `bounda_unknown` is the GNU name
of [bounda_dof](../bounda_dof.md). The material group, the element
integration rule and the axisymmetry switch follow, then
`post_point 1 0.5 0.5`.

The records that drive the loading are `control_timestep 20 0.001 0.12`
and the two `control_print_data_versus_data` records, which are commented
out along with `control_print`. The two target records check `hisv1` at
the post point.

See [Input file](../input_file.md), [bounda_dof](../bounda_dof.md),
[materi_plasti_camclay_history](../materi_plasti_camclay_history.md),
[materi_strain_plasti_camclay](../materi_strain_plasti_camclay.md) and
[post_point](../post_point.md).

## Complete input

The original input of the 2014 set stops before output with the error
described under Current result. The block below is a shortened variant:
the time stepping record `control_timestep 20 0.001 0.12` and both target
records are removed, and all other records are unchanged. The two original
target records are:

```
target_item    0  -post_point_dof 1 -hisv1
target_value   0  264.5 10.
```

This shortened variant runs as it is and writes the mesh and the initial
state only.

```tochnog
(Exaple 22, see manual.
 Element test: undrained (constant volume) triaxial compression, strain control,
 elasto-plasticity: Modified Cam Clay,
 parameters of Weald clay after Carter, 1982.
 Test supplied by herle@linux.itam.cas.cz )

echo -no
number_of_space_dimensions 2
materi_velocity
materi_strain_total
materi_strain_plasti
materi_stress
materi_history_variables 2
end_initia

node 1  0 0
node 2  1 0
node 3  0 1
node 4  1 1

options_convection   -no
options_mesh         -fixed_in_space -fixed_in_space

element 1  -quad4 1 2 3 4

node_dof    -ra 1 2 3 4 -ra  0. 0.
                             0. 0. 0. 0. 0. 0.
                             0. 0. 0. 0. 0. 0.
                            -207. 0. 0. -207. 0. -207.
                             0.627  207.0  (e, p0)

start_define
  left_edge  geometry_line 0
end_define
start_define
  lower_edge geometry_line 1
end_define
start_define
  upper_edge geometry_line 2
end_define
start_define
  right_edge geometry_line 3
end_define

left_edge  0. 0. 0. 1.  1.e-5
lower_edge 0. 0. 1. 0.  1.e-5
upper_edge 0. 1. 1. 1.  1.e-5
right_edge 1. 0. 1. 1.  1.e-5

bounda_unknown 0  -left_edge  -velx
bounda_time    0  0. 0. 100. 0.
bounda_unknown 1  -lower_edge -vely
bounda_time    1  0. 0. 100. 0.
bounda_unknown 2  -upper_edge -vely
bounda_time    2  0. -1. 100. -1.
bounda_unknown 3  -right_edge  -velx
bounda_time    3  0. 0.5 100. 0.5

group_type                     0  -materi
group_materi_memory            0  -updated_without_rotation
group_materi_plasti_camclay    0  0.882  0.031  0.088
group_materi_elasti_camclay_g  0  3000.
group_integration_points       0  -minimal
group_axisymmetric             0 -yes

post_point 1  0.5 0.5

(initial state)
(
control_print_data_versus_data  19  -post_point_dof 1 -eptxx
                                    -post_point_dof 1 -eptyy
                                    -post_point_dof 1 -sigxx
                                    -post_point_dof 1 -sigyy
                                    -post_point_dof 1 -hisv0
                                    -post_point_dof 1 -hisv1
)

(
control_print                   20  -time_current
control_print_data_versus_data  20  -post_point_dof 1 -eptxx
                                    -post_point_dof 1 -eptyy
                                    -post_point_dof 1 -sigxx
                                    -post_point_dof 1 -sigyy
                                    -post_point_dof 1 -hisv0
                                    -post_point_dof 1 -hisv1
)

(Documentation run: time stepping and the legacy target records are omitted after the current constitutive error.)
end_data
```

![Mesh and initial stress state of the axisymmetric Modified Cam Clay element](fig/example_22.svg)

## What to inspect in the output

The shortened run exits 0 and writes `examp22.flavia.msh` with the four
nodes, the one `quad4` element and the post point, and `examp22.flavia.res`
at t = 0 with `materi_velocity`, `materi_strain_t`, `materi_strain_p`,
`materi_stress`, `hisv0`, `hisv1`, `mesh deform` and `coord`. The initial
state is isotropic: `sigxx`, `sigyy` and `sigzz` are -207 at all four
nodes, `hisv0` is 0.627 and `hisv1` is 207. No stress-strain curve or
stress path is produced because there is no time stepping.

## Current result

The original input stops before output with three lines in the run log
(`set_stress()` in `stress.cc`):

```
Error detected for camclay plasticity.
Be sure to  specify initial stresses in the NODE_DOF records.
Specify legal camclay data. (Or maybe your calculations diverged).
```

The function stops when the Poisson ratio derived from the Cam Clay bulk
modulus and shear modulus has magnitude 1. The documented input is the
shortened variant described above: it exits 0 and produces only the mesh
and the initial state. The target `hisv1` = 264.5 ± 10 is therefore not
checked by the documented run.

## Sources

- GNU manual, chapter 4, section 4.21 ("Example 22: Constant volume
  cylindrical compression with Modified Cam Clay").
- Source input `examp22.dat` from the 2014 GNU example set
  (`validation-suite/test-2014/test/examp22.dat`).
- Error message and initial state from the documented run: `run.log`,
  `examp22.flavia.msh` and `examp22.flavia.res`.
