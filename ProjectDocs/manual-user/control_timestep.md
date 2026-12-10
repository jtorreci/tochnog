# control_timestep

## Description

`control_timestep index dtime_0 interval_0 [dtime_1 interval_1 ...]`
(manual Professional 6.379): the time steps of control index `index`.
Each pair runs time steps of size `dtime_i` until `interval_i` more time
has passed.

When `dtime_i` does not divide `interval_i`, full steps are taken and the
remainder is a last, smaller step: `control_timestep 0 0.3 1.` gives the
times 0.3 0.6 0.9 1. Only when less than 1 % of a step would remain is the
last full step stretched to the end of the interval
(`control_timestep 0 0.3325 1.` gives 0.3325 0.665 1). The same rule ends
an interval of automatic time stepping
([control_timestep_iterations_automatic](control_timestep_iterations_automatic.md)).

Equilibrium iterations per step: `control_timestep_iterations index n`
sets them. Without it the default is 2, or 3 when multi-point constraints
are active (`mpc_node_number`, `mpc_element_group`, `mpc_geometry`,
`mpc_linear_quadratic`; not with `mpc_apply -no`), as the Professional
02-08-2026 (C41, 2026-11-28). Before C41 the GNU used 2 also with mpc.
The default is also 3 when the control index has
`control_mesh_delete_geometry` (slow or `-direct -yes`, even when no
element lies in the geometry), as the Professional (C145, 2026-12-04).
The default is 4 when an element group has both `-materi` and
`-groundflow` in its `group_type` and `groundflow_pressure` is on (pure
groundflow and the static phreatic level keep 2), as the Professional
(C178, 2026-12-10). An explicit `control_timestep_iterations` is used as
given.

Start of the iterations: the first time step of a `control_timestep`
index (except the first index of the run, which keeps the input
velocities) starts its equilibrium iterations from zero velocities; the
following steps of the same index start from the velocities of the
previous step, as the Professional 02-08-2026 (C178). This only shows when
a step does not converge within its iterations, for example a contact
spring that starts or stops slipping. A `control_repeat` that jumps back
to the same `control_timestep` index counts as entering a new index: its
first step also starts from zero velocities, so a repeat of one index
gives the same results as the equivalent separate indices (C180,
2026-12-10, = Professional).

## Usage

```
control_timestep index dtime_0 interval_0 [dtime_1 interval_1 ...]
```

## Example

```
control_timestep 10  0.04 0.41
```

Eleven steps: 0.04 ... 0.40 and the remainder 0.40 -> 0.41.

Tests: `validation-suite/test-2026/control_timestep_last_step1`,
`control_timestep_last_step2`.

## Differences with the Professional version

- None for the default iterations (C41 closed 2026-11-28). Tests
  `mpc_default_iterations1` (default with an mpc tie, = Professional) and
  `mpc_default_iterations2` (explicit 2). With
  `control_mesh_delete_geometry`: test `delete_gravity_stiffless1` (C145).
  Coupled materi-groundflow: test `default_iterations_groundflow1` (C178).
- None for the start of the iterations (C178, 2026-12-10). Tests
  `contact_spring_friction_control_start1` (a new control index unloads a
  slipping spring: disy 2.3e-6, = Professional) and `_start2` (the same
  history inside one index keeps the friction cap: disy 3.5e-6). Before,
  the GNU started every step from the previous velocities.

- None for the last step (LAST-STEP-STRETCH closed 2026-11-26). Before,
  the GNU stretched the last step when less than half a step remained
  (`control_timestep 0 0.3 1.` gave 0.3 0.6 1).
