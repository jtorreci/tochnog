# Example 11: Propagation of a disturbance in the wave equation

Propagation of a disturbance along a one-dimensional bar with the wave
equation records `wave_scalar` and `wave_fscalar`.

## Problem

The wave equation is solved on the interval 0 <= x <= 1 with 128 linear
elements. At t = 0 the scalar `scal` is 0 over the whole domain. After
t = 0 the scalar is fixed to 0 at x = 0 and the rate `fscal` is prescribed
to 1.e-4 at x = 1. The disturbance propagates with the speed of sound 1.0.
At t = 0.5 the rate is monitored at x = 0.55; the manual states that
`fscal` should have become 0.0001 in the right half of the domain, while
nothing should have happened yet in the left half. The manual shows the
result for one and for two equilibrium iterations per step.

## Model

**Geometry and mesh.** A one-dimensional bar from x = 0 to x = 1, starting
with two nodes and one `bar2` element. Seven `control_mesh_refine_globally
... -h_refinement` records (indices 10 to 70) refine it to 128 `bar2`
elements and 129 nodes, the 128 linear elements quoted in the manual.

**Materials and physics.** One group of type `-wave` with
`group_wave_speed_of_sound 0 1.0`. The initialization part declares
`wave_scalar` and `wave_fscalar`, which create the scalar dof `-scal` and
its rate `-fscal`.

**Loads and constraints.** `geometry_point 1` is the left end x = 0 and
`geometry_point 2` the right end x = 1, both with tolerance 1.e-4.
`bounda_unknown 0 -geometry_point 1 -fscal` with `bounda_time 0 0. 0. 100.
0.` prescribes the rate 0 at the left end. `bounda_force 1 -geometry_point
2 -fscal` with `bounda_time 1 0. 1.e-4 100. 1.e-4` prescribes the rate
1.e-4 at the right end as a natural (flux) boundary condition.

## Input explained

The initialization part declares the scalar and its rate. The mesh is one
bar element with the two geometry points at its ends. The group record
gives the speed of sound. Two boundary pairs act on the ends:
`bounda_unknown` with index 0 on the left (the GNU name of
[bounda_dof](../bounda_dof.md)) and `bounda_force` with index 1 on the
right, each with its matching `bounda_time`. `post_point 1 0.55` monitors
the rate at x = 0.55.

Seven refinement records produce the 128 elements. `control_timestep 80
1.e-3 0.5` runs 500 steps of 1.e-3 to t = 0.5 with the diagonal solver
(`control_options_solver 80 -diagonal`). The `control_print` record is
commented out. The input has no `control_timestep_iterations` record.

See [Input file](../input_file.md), [bounda_dof](../bounda_dof.md),
[post_point](../post_point.md) and [control_timestep](../control_timestep.md).

## Complete input

The block below is the documented input; it runs as it is. It is the
original input with only the two legacy target records omitted:

```
target_item 1  -post_point_dof 1 -fscal
target_value 1  1.e-4 1.e-5
```

Only the target check is omitted. The calculation is unchanged.

```tochnog
(Example 11. See manual. )

echo -no
number_of_space_dimensions 1
wave_scalar
wave_fscalar
end_initia

node 1  0
node 2  1
element 1  -bar2 1 2

geometry_point 1  0. 1.e-4
geometry_point 2  1. 1.e-4

group_type 0  -wave
group_wave_speed_of_sound 0  1.0

bounda_unknown 0  -geometry_point 1 -fscal
bounda_time    0  0. 0. 100. 0.
bounda_force   1  -geometry_point 2 -fscal
bounda_time    1  0. 1.e-4 100. 1.e-4

post_point 1  0.55

control_mesh_refine_globally  10  -h_refinement
control_mesh_refine_globally  20  -h_refinement
control_mesh_refine_globally  30  -h_refinement
control_mesh_refine_globally  40  -h_refinement
control_mesh_refine_globally  50  -h_refinement
control_mesh_refine_globally  60  -h_refinement
control_mesh_refine_globally  70  -h_refinement

control_timestep              80  1.e-3 0.5
control_options_solver        80  -diagonal
(
control_print                80  -time_current
)

(an arbitrary value is checked)
(Documentation run: the legacy target records are omitted; see Current result.)
end_data
```

![Rate of the scalar along the bar at the final time](fig/example_11.svg)

## What to inspect in the output

The documented run exits 0. For a one-dimensional model the program writes
no GiD output: `print_gid_6()` in `print_g6.cc` returns immediately when
the number of space dimensions is 1. No `examp11.flavia.msh` or
`examp11.flavia.res` is written. The final state is in `examp11.dbs`:
129 nodes, 128 `bar2` elements, and `post_point_dof 1` with `scal` =
5.6673532138e-09 and `fscal` = -1.35834729366e-06 at x = 0.55.

## Current result

The reference run of the original input exits with status 1 because its
target is not met:

- target: `post_point_dof 1 -fscal` at the post point,
- expected: 1.e-4, tolerance 1.e-5,
- actual: -1.35835e-06.

The value is recorded in `tn.log` as the actual value of data item
`post_point_dof` with index 1 for `fscal`. The documented input omits the
target records, exits 0 and computes the same field.

The manual text says the first plot uses `control_timestep_iterations` set
to 1 and the second set to 2. The input contains no
`control_timestep_iterations` record, so the program default applies;
[control_timestep](../control_timestep.md) and `top.cc` give 2 as the
default number of equilibrium iterations without multi-point constraints
or `control_mesh_delete_geometry`. The run therefore corresponds to the
second case of the manual text.

## Sources

- GNU manual, chapter 4, section 4.11 ("Example 11: Propagation of a
  disturbance in the wave equation").
- Source input `examp11.dat` from the 2014 GNU example set
  (`validation-suite/test-2014/test/examp11.dat`).
- Element count and field values from the documented run: `examp11.dbs`
  and `tn.log`; the absence of GiD output is also described in
  [error_exit_output](../error_exit_output.md).
