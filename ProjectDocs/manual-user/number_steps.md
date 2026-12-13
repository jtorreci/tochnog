# number_steps (number_timesteps, number_timesteps_total, number_iterations)

## Description

Step counters written to the database (`.dbs`), as the Professional
02-08-2026 does (its manual does not list them). They show how far a
calculation went: useful when a database or restart file is inspected,
and as `target_item` / print names.

| Record | Meaning |
|--------|---------|
| `number_steps` | All time steps done so far (written from the first time step). |
| `number_timesteps_total` | All time steps done so far (0 before the first one). |
| `number_timesteps` | Time steps of the current control index: 0 when an index is entered, also an index without `control_timestep`. |
| `number_iterations` | Equilibrium iterations of the last time step. |

The counters are updated at the end of every time step, before the
prints of that step, and they continue after a `control_restart`
(10 + 5 steps with a restart in between: `number_steps` 15,
`number_timesteps` 5).

## Usage

They are output records; they are not given in the input.

## Example

```
control_timestep 0  0.5 1.
control_print_database 5  -separate_sequential
control_timestep 12  0.25 0.75
```

At the end: `number_steps 5`, `number_timesteps_total 5`,
`number_timesteps 3`, `number_iterations 2`; the database printed at
index 5 has `number_timesteps 0` (tests `number_steps_counters1`,
`number_steps_counters2`).

## History

- C156 (2026-12-03): added, = Professional 02-08-2026. Before, the GNU
  wrote none of them.
