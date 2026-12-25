# control_timestep_iterations_automatic_minimum_maximum_wished

Sets the minimum, maximum and wished number of equilibrium iterations of the automatic time stepping of a
control index.

**Status:** complete

## Description

`control_timestep_iterations_automatic_minimum_maximum_wished` sets the three iteration counts that the
automatic time stepping uses at one control index:

- the **minimum** number of iterations of a step: the step takes at least this many;
- the **maximum** number of iterations of a step: the step stops here, is kept as it is, and the next step is
  made four times smaller;
- the **wished** number of iterations: the number a step should need. A step that needs fewer iterations makes
  the next step larger, in proportion to the distance between the iterations taken and the wished number.

The record is read together with
[control_timestep_iterations_automatic](control_timestep_iterations_automatic.md) at the same index. Without
the automatic record it is not read and the fixed iteration count applies. Without this record the three
counts are 2, 8 and 4.

The three values must satisfy `1 <= minimum < wished < maximum`. Any other combination stops the run with

```
Error detected for data item : control_timestep_iterations_automatic_minimum_maximum_wished
Error detected for record : <index>
```

For example, `0 2 8 2` (wished equal to minimum), `0 2 8 8` (wished equal to maximum), `0 1 2 1` (wished
equal to minimum) and `0 0 8 4` (minimum below 1) are rejected.

## Syntax

```
control_timestep_iterations_automatic_minimum_maximum_wished <index> <minimum> <maximum> <wished>
```

The three values are integers and are required; the record has a fixed length of three.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Control index; the index of the `control_timestep_iterations_automatic` record. |
| `minimum` | Minimum number of equilibrium iterations per step; at least 1. |
| `maximum` | Maximum number of equilibrium iterations per step; larger than `wished`. A step at this count is kept and the next step is divided by 4. |
| `wished` | Wished number of iterations per step; larger than `minimum` and smaller than `maximum`. |

## Example

```tochnog
(
One quad4 with automatic time stepping and a wished count of 6: each
step of 2 iterations grows the next step by the factor 1.5.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_stress
materi_strain_elasti
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_memory 0 -updated_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
geometry_line 1 0 0 1 0 0.01
geometry_line 2 0 0 0 1 0.01
geometry_line 3 0 1 1 1 0.01
bounda_dof 0 -geometry_line 1 -vely
bounda_dof 1 -geometry_line 2 -velx
bounda_dof 2 -geometry_line 3 -vely
bounda_time 2 0 0 1 0.02
post_point 0 0.5 0.5
check_combination -no
control_timestep 0 0.05 1.
control_timestep_iterations_automatic 0 1.e-4 1.e-6 0.5
control_timestep_iterations_automatic_minimum_maximum_wished 0 1 8 6
control_print_history 0 -post_point_dof 0 -velx
end_data
```

The time column of `post_point_dof_0_velx.his` shows the step ends 0.05, 0.125, 0.2375, 0.40625, 0.659375 and
1.0: the elastic steps need 2 iterations and grow by `1 + (6 - 2)/8 = 1.5`, below the maximum step of 0.5.

## Notes

- A step that reaches the maximum number of iterations is kept. The next step is divided by 4, but not below
  the minimal time step of `control_timestep_iterations_automatic`, and the step that reached the maximum, not
  the following reduced step, is not written to [control_print_history](control_print_history.md).
- When a step at the maximum already has the minimal time step, the run ends with "The minimal timestep is
  reached. The calculation is terminated." unless `control_timestep_iterations_automatic_stop` is `-no`; with
  `-no` the calculation goes on with the minimal time step.
- `control_timestep_adjust_minimum_iterations` is accepted and does not change the minimum; see
  [control_timestep_adjust_minimum_iterations](control_timestep_adjust_minimum_iterations.md).
- The record is read in `top()` in `top.cc`. The definition is
  `CONTROL_TIMESTEP_ITERATIONS_AUTOMATIC_MINIMUM_MAXIMUM_WISHED` in `db_records.cc`
  (`db_records_initialize()`).

## Differences with the Professional version

No known differences.

## See also

- [control_timestep_iterations_automatic](control_timestep_iterations_automatic.md)
- [control_timestep_adjust_minimum_iterations](control_timestep_adjust_minimum_iterations.md)
- [control_timestep](control_timestep.md)
- [control_print_history](control_print_history.md)

## History

- The default counts 2 8 4 follow the Professional (`F5 W1 U4`, 2026-11-02; the GNU had 2 20 4 hardcoded).
- The step-size law, the maximum-iteration and minimal-time-step rules and the input check follow the
  Professional (`C94`, 2026-11-26).
