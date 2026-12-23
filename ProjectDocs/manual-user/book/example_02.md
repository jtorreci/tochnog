# Example 2: Confined compression of fluid filled porous material

One-dimensional compression of a fluid-saturated porous bar by a force on
the solid phase, with a groundflow pressure unknown.

## Problem

A specimen of length 1 is compressed on its solid phase while the fluid
pressure diffuses through the bar. The manual derives the analytical
solution with non-dimensional variables and checks the pressure at a point
and a time. The manual quotes a non-dimensional pressure of 0.6 for its
exact solution; the distributed input checks `pres` = -0.63 at the post
point x = 0.4 at the final time.

## Model

**Geometry and mesh.** A one-dimensional bar from x = 0 to x = 1: `node 1
0`, `node 2 1` and `element 1 -bar2 1 2`. Six
`control_mesh_refine_globally ... -h_refinement` records (control indices
10 to 15) refine the bar to 64 `bar2` elements and 65 nodes.

**Materials and physics.** One element group is both `-materi` and
`-groundflow`. It has Young's modulus 10, groundflow permeability 0.1,
groundflow capacity 1 and memory `-updated_without_rotation`. The
initialization part adds `groundflow_pressure` next to `materi_velocity`,
`materi_strain_total` and `materi_stress`, so the unknown set holds
`-velx`, the strains, the stresses and `-pres`. `options_mesh
-fixed_in_space` and `options_convection -no` keep the mesh fixed and
switch convection off.

**Loads and constraints.** At x = 0 (`geometry_point 1`) the record
`bounda_force 0 ... -velx` with `bounda_time 0 0. 1. 1000. 1.` applies a
load of 1 to the solid velocity for the whole calculation. At x = 1
(`geometry_point 2`) `bounda_unknown 1 ... -velx` with `bounda_time 1 0.
0. 1000. 0.` fixes the solid velocity to 0, and `bounda_unknown 2 ...
-pres` with `bounda_time 2 0. -1. dtime 0. 1000. 0.` prescribes the
pressure: -1 at t = 0 and 0 from t = `dtime` = 0.1 onwards.

## Input explained

The initialization part selects the mechanical unknowns and the groundflow
pressure. The `start_define` block names `dtime` 0.1; the same name is
used in the pressure history and in `control_timestep`. The bar is a single
`bar2` element and `node_dof` gives both nodes initial values: the stresses
and strains zero and `pres` = -1 (the last value of the vector, index 13 of
the dof order). The bar ends are selected with `geometry_point` records at
x = 0 and x = 1 with tolerance 1.e-4.

`bounda_force` and `bounda_time` with index 0 apply the compressive load;
`bounda_unknown` and `bounda_time` with indices 1 and 2 set the velocity
and the pressure at the right end. `post_point 1 0.4` and `print_filter 0
-post_point_dof 1 -pres` select the pressure at x = 0.4. The six
`control_mesh_refine_globally ... -h_refinement` records refine the bar
globally, and `control_timestep 20 dtime 2.2` runs steps of 0.1 from t = 0
to t = 2.2. The `control_print` and `control_print_history` records are
commented out.

See [Input file](../input_file.md), [bounda_dof](../bounda_dof.md) (the GNU
name `bounda_unknown`), [group_groundflow_permeability](../group_groundflow_permeability.md),
[post_point](../post_point.md) and [control_timestep](../control_timestep.md).

## Complete input

The block below is the documented input; it runs as it is. It is the
original input with only the two legacy target records omitted:

```
target_item 0 -post_point_dof 1 -pres
target_value 0  -0.63 0.05
```

Only the target check is omitted. The calculation is unchanged.

```tochnog
(Example 2. See manual.)

echo -no
number_of_space_dimensions 1
materi_velocity
materi_strain_total
materi_stress
groundflow_pressure
end_initia

options_mesh -fixed_in_space
options_convection -no

start_define
  dtime 1.e-1
end_define

node 1  0.0
node 2  1.0
element 1  -bar2 1 2

node_dof -ra 1 2 -ra  0.
                      0. 0. 0. 0. 0. 0.
                      0. 0. 0. 0. 0. 0.
                      -1.

group_type 0  -materi -groundflow
group_materi_elasti_young  0  1.0e1
group_materi_memory 0  -updated_without_rotation
group_groundflow_permeability 0 1.0e-1
group_groundflow_capacity 0 1.0

geometry_point 1  0.0 1.e-4
geometry_point 2  1.0 1.e-4

bounda_force   0  -geometry_point 1 -velx
bounda_time    0  0. 1. 1000. 1.
bounda_unknown 1  -geometry_point 2 -velx
bounda_time    1  0. 0. 1000. 0.
bounda_unknown 2  -geometry_point 2 -pres
bounda_time    2  0. -1. dtime 0. 1000. 0.

post_point 1  0.4
print_filter 0 -post_point_dof 1 -pres

control_mesh_refine_globally 10  -h_refinement
control_mesh_refine_globally 11  -h_refinement
control_mesh_refine_globally 12  -h_refinement
control_mesh_refine_globally 13  -h_refinement
control_mesh_refine_globally 14  -h_refinement
control_mesh_refine_globally 15  -h_refinement

control_timestep             20  dtime 2.2
(
control_print                20  -time_current -post_point_dof
control_print_history        20  -post_point_dof 1 -pres
)

(Documentation run: the legacy target records are omitted; see Current result.)
end_data
```

![Refined bar and pressure at the post point of the confined compression](fig/example_02.svg)

## What to inspect in the output

The documented run exits 0. For a one-dimensional model the program writes
no GiD output: `print_gid_6()` in `print_g6.cc` returns immediately when
the number of space dimensions is 1. No `examp2.flavia.msh` or
`examp2.flavia.res` is written. The final state is in `examp2.dbs`, which
holds 65 nodes, 64 `bar2` elements and `post_point_dof 1` with `pres` =
-1.95155930107e-321 at x = 0.4. Enabling the commented `control_print` or
`control_print_history` records prints the pressure over time.

## Current result

The reference run of the original input exits with status 1 because its
target is not met:

- target: `post_point_dof 1 -pres` at the post point,
- expected: -0.63, tolerance 0.05,
- actual: -1.95156e-321.

The value is recorded in `tn.log` as the actual value of data item
`post_point_dof` with index 1 for `pres`. The documented input omits the
target records and exits 0.

The input does not agree with the manual text: the manual says the
numerical analysis uses 5 elements and a time step size of 0.01; the input
starts from one `bar2` element, refines it six times to 64 elements, and
uses `dtime` = 0.1 for both the pressure history and the time stepping.

## Sources

- GNU manual, chapter 4, section 4.2 ("Example 2: Confined compression of
  fluid filled porous material").
- Source input `examp2.dat` from the 2014 GNU example set
  (`validation-suite/test-2014/test/examp2.dat`).
- Element count and field values from the documented run: `examp2.dbs`
  and `tn.log`; the absence of GiD output is also described in
  [error_exit_output](../error_exit_output.md).
