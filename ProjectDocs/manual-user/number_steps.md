# number_steps

Output records that count the time steps and the equilibrium iterations of a calculation.

**Status:** complete

## Description

The database holds four integer counters. They are output records: the program writes them, and they can be read from the `.dbs` database and named in print records. They are not values of the input.

| Record | Meaning |
|---|---|
| `number_steps` | Number of time steps done in the whole run. Incremented in `step_close()`; written from the first time step. |
| `number_timesteps_total` | Number of time steps done in the whole run; set to 0 when a control index is entered only if the record is not already active, so it is not reset at later indices. Incremented in `step_close()`. |
| `number_timesteps` | Number of time steps of the current control index; reset to 0 at every control entry, also an index without `control_timestep`. Incremented in `step_close()`. |
| `number_iterations` | Number of equilibrium iterations; written at every equilibrium iteration. |

The step counters are incremented in `step_close()` at the end of every time step, before the prints of that step; `number_iterations` is written at every equilibrium iteration, unlike the step counters. The totals `number_steps` and `number_timesteps_total` continue after a `control_restart`.

## Syntax

These records are not part of the input. In the `.dbs` database they appear as:

```
number_steps 1
number_timesteps 1
number_timesteps_total 1
number_iterations 2
```

The four records are defined in `db_records_initialize()` in `db_records.cc` as INTEGER records of one value with no index. `step_start()` in `top.cc` resets `number_timesteps` on entering a control index, initializes `number_timesteps_total` to 0 only when it is not already active, and writes `number_iterations` at every equilibrium iteration. `step_close()` in `top.cc` increments `number_steps`, `number_timesteps` and `number_timesteps_total`.

## Parameters

None.

## Example

```tochnog
(
Two time steps of a bar; the database of the run holds the step counters.
)
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0
node 2 1
element 1 -bar2 1 2
group_type 0 -materi
group_materi_elasti_young 0 1.
bounda_dof 10 1 -velx
bounda_dof 20 2 -velx
bounda_time 20 1.
control_timestep 0 0.5 1.
control_print_database 0 -yes
end_data
```

The `.dbs` file of the run holds `number_steps 2`, `number_timesteps 2`, `number_timesteps_total 2` and `number_iterations 2`.

## Output

The four counters are written to the `.dbs` database under their names `number_steps`, `number_timesteps`, `number_timesteps_total` and `number_iterations`.

## Differences with the Professional version

No known differences.

## See also

- [control_timestep](control_timestep.md)
- [control_print_database](control_print_database.md)
- [control_print_number_iterations](control_print_number_iterations.md)

## History

- The counters were added to the database, as in the Professional version (`C156`, 2026-12-03). Before, the program wrote none of them.
