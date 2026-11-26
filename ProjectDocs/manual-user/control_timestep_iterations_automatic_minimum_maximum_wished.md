# control_timestep_iterations_automatic_minimum_maximum_wished

## Description

`control_timestep_iterations_automatic_minimum_maximum_wished index
minimum_iterations maximum_iterations wished_iterations` (manual
Professional 6.387): the minimum, maximum and wished (preferred) number of
equilibrium iterations of the automatic time stepping
([control_timestep_iterations_automatic](control_timestep_iterations_automatic.md))
with the same index. Default 2 8 4. The maximum must be 2 or larger (and
not below the minimum); otherwise the input is rejected.

The minimum, wished and maximum must satisfy 1 <= minimum < wished <
maximum; otherwise the input is rejected.

After a step with n iterations the next time step is the last one times
1 + (wished - n)/8 (1.25 for n = 2, wished 4), bounded by the maximum time
step. A step that reaches the maximum number of iterations is kept, the
next one is divided by 4 (not below the minimal time step) and the reduced
step is not written to `control_print_history`. When such a step already
has the minimal time step, the calculation ends with "The minimal timestep
is reached. The calculation is terminated."
(`control_timestep_iterations_automatic_stop -yes`, the default) or goes on
with the minimal time step (`-no`).

## Usage

```
control_timestep_iterations_automatic_minimum_maximum_wished index min max wished
```

## Example

```
control_timestep                       0  0.05 1.
control_timestep_iterations_automatic  0  1.e-4 1.e-6 0.5
control_timestep_iterations_automatic_minimum_maximum_wished  0  2 5 4
```

Tests: `validation-suite/test-2026/control_timestep_iterations_automatic_default1`
(no record: at most 8 iterations per step) and
`control_timestep_iterations_automatic_minimum_maximum_wished1` (2 5 4: at
most 5).

## Differences with the Professional version

- Default 2 8 4 = Professional 02-08-2026 (the GNU had 2 20 4 hardcoded
  before F5 W1 U4, 2026-11-02).
- The step-size law, the maximum-iteration and minimal-time-step rules and
  the input check = Professional 02-08-2026 (C94, 2026-11-26; tests
  `control_timestep_iterations_automatic_growth1`, `_maximum1`,
  `_minimal1`, `_wished_error1`). With the same iteration counts the
  step times are identical; a plastic model can still need other counts
  in the two versions (AUDIT K15).
- The end of each time interval differs: the GNU stretches the last step
  when less than half a step remains, the Professional takes the full step
  and then the remainder (DIVERGENCES class B LAST-STEP-STRETCH).
- [control_timestep_adjust_minimum_iterations](control_timestep_adjust_minimum_iterations.md)
  is accepted; the GNU keeps the minimum (as with `-no`).
