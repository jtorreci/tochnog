# number_steps (number_timesteps, number_timesteps_total, number_iterations)

## Files and functions

- `tochnog.h` / `tochnog-mod.h`: `NUMBER_STEPS`, `NUMBER_TIMESTEPS`,
  `NUMBER_TIMESTEPS_TOTAL` after `NUMBER_ITERATIONS`.
- `database.cc`: the three records INTEGER, length 1, `no_index`,
  `external` (printed in the `.dbs`, read back by a restart);
  `NUMBER_ITERATIONS` (existing, `version_all`) is now `external` too.
- `top.cc` `step_start()`: on the first step of a control index
  (`first_of_control`, also task NO) `NUMBER_TIMESTEPS` = 0 and, when
  absent, `NUMBER_TIMESTEPS_TOTAL` = 0.
- `top.cc` `step_close()`: for task YES (a time step) the three counters
  are incremented at the top, before the prints of the step.
- `NUMBER_ITERATIONS` keeps its meaning (the iteration counter of the
  equilibrium loop, 1-based; after the step it holds the last iteration
  number).

## Verification

Professional 02-08-2026 probes (C156, 2026-12-03): indices 0 (2 steps),
5 (no time step), 12 (3 steps) with `-separate_sequential` databases:
steps 1 2 2 3 4 5, timesteps 1 2 0 1 2 3; `control_timestep_iterations`
4 / 1 / default -> `number_iterations` 4 / 1 / 2; 10 + 5 steps with
`control_restart`: 15 / 5 / 15; no time step: `number_timesteps 0`,
`number_timesteps_total 0`, no `number_steps`. All equal in the GNU.
Tests `number_steps_counters1`, `number_steps_counters2` (build_safe
`pv_case`).

## Pending refactorings

- `number_steps` and `number_timesteps_total` hold the same value in every
  measured case; the Professional difference between them (if any) is not
  known.
