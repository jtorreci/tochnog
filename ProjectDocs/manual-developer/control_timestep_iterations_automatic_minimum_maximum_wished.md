# control_timestep_iterations_automatic_minimum_maximum_wished — developer

- Record `CONTROL_TIMESTEP_ITERATIONS_AUTOMATIC_MINIMUM_MAXIMUM_WISHED`
  (INTEGER, 3 values, fixed length, CONTROL; `database.cc` after
  `CONTROL_TIMESTEP_ITERATIONS_AUTOMATIC_STOP`).
- `top()` (`top.cc`), automatic branch: `iteration_min`, `iteration_max`,
  `iteration_wished` default 2 8 4 (was 2 20 4 and the `ITERATION_WISHED`
  macro, removed); the record overrides them; `db_error` unless
  1 <= minimum < wished < maximum (Professional: 2 8 2, 2 8 8, 1 2 1,
  0 8 4 rejected). The step factor uses `iteration_wished`.
- `CONTROL_TIMESTEP_ADJUST_MINIMUM_ITERATIONS` (INTEGER, CONTROL) is
  registered and not consumed.

## Step-size law (C94, 2026-11-26)

`top()` (`top.cc`), after the equilibrium iterations of a step of the
automatic time stepping (rule measured on the Professional 02-08-2026; a
simulation of it with the Professional iteration counts reproduces its
166 step times of the 4x4 von Mises probe to 5e-14):
- n < maximum: the step is kept; next `dtime *= 1 + (wished - n)/8`,
  bounded by the maximum time step (third value of
  `control_timestep_iterations_automatic`);
- n = maximum: the step is kept too (no retry); next `dtime /= 4`, not
  below the minimal_timestep (second value of the 3-value record), and the
  reduced step is not written by `control_print_history`
  (`step_history_skip`, other prints unchanged: not measured);
- n = maximum with `dtime <= minimal_timestep`: with
  `control_timestep_iterations_automatic_stop -yes` (default, reset per
  index) "The minimal timestep is reached. The calculation is
  terminated." (`exit_tn( -YES )`, rc 0), with `-no` the next step is the
  minimal_timestep;
- with a minimal_timestep the relative floor `EPS_DTIME*dtime_initial`
  is not used (`dtime_floor` 0); the legacy 2-value record keeps it.
- input check: 1 <= minimum < wished < maximum (`db_error`).

## Pending

- (Closed 2026-12-09, C169) `control_timestep_adjust_minimum_iterations`
  has no effect in the Professional either: -yes / -no give the same steps
  and iterations (probe c169, 2 5 4 and 4 8 6).
- (Closed 2026-11-26, LAST-STEP-STRETCH) `top.cc` stretches the last step
  of an interval only when less than 1 % of a step remains (`tmp <
  0.01*dtime`, was 0.5): Professional measured between 0.999 % and
  1.001 %, independent of the interval scale.
