# control_timestep_iterations_automatic

Turns on the automatic time stepping of a control index: the number of equilibrium iterations decides the size
of the next time step.

**Status:** complete

## Description

`control_timestep_iterations_automatic` switches the control index from a fixed number of equilibrium
iterations to automatic time stepping. After every time step the program looks at the number of iterations
that step needed and adjusts the size of the next step: a step that converges in few iterations makes the next
step larger, a step that reaches the maximum number of iterations makes the next step smaller. The iterations
of one step continue while the convergence ratio `post_node_rhside_ratio` is at least `ratio_criterium`, with
at least the minimum and at most the maximum number of iterations.

A control index uses the automatic stepping when three conditions hold: the index has a `control_timestep`
record, the record `timestep_iterations_automatic_apply` is not `-no`, and the index has a
`control_timestep_iterations_automatic` record. An automatic record at an index without `control_timestep` is
not read. When the automatic stepping is on, a `control_timestep_iterations` record at the same index is not
used.

The iteration counts of the automatic stepping are 2 as minimum, 8 as maximum and 4 as wished. The record
[control_timestep_iterations_automatic_minimum_maximum_wished](control_timestep_iterations_automatic_minimum_maximum_wished.md)
at the same index replaces those three numbers.

## Syntax

```
control_timestep_iterations_automatic <index> <ratio_criterium> <minimal_timestep> <maximum_timestep>
control_timestep_iterations_automatic <index> <ratio_criterium> <maximum_timestep>
```

The record is variable-length with three values at most. The length decides how the values are read:

- with three values, the values are `ratio_criterium`, `minimal_timestep`, `maximum_timestep`;
- with two values, the values are `ratio_criterium`, `maximum_timestep`, and the minimal time step is not given.

The values are double precision.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Control index; must have a `control_timestep` record. |
| `ratio_criterium` | Convergence criterion of the equilibrium iterations in the step. The iterations continue while `post_node_rhside_ratio` is at least this value. |
| `minimal_timestep` | Three-value form only: lower bound of the time step, in time units. No step is made smaller than this value, and a step at this size that still reaches the maximum number of iterations stops the calculation unless `control_timestep_iterations_automatic_stop` is `-no`. |
| `maximum_timestep` | Upper bound of the time step, in time units. The grown step is cut to this value. The last value of the three-value form, the second value of the two-value form. |

## Example

```tochnog
(
One quad4 with automatic time stepping: the step grows while two
iterations per step suffice.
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
control_print_history 0 -post_point_dof 0 -velx
end_data
```

The time column of `post_point_dof_0_velx.his` shows steps that grow from 0.05 by the factor 1.25 (0.0625,
0.078125, ...) and a last step of 0.00791 to end at 1.0: each elastic step needs the two minimum iterations,
and the growth factor is 1 + (4 - 2)/8. The maximum step of 0.5 is not reached in this span.

## Output

None. The record changes the time steps of the calculation; the steps appear in the files of
[control_print_history](control_print_history.md) and in `control_print_number_iterations` output.

## Notes

- Step-size law, after a step that needed `n` iterations:
  - `n` below the maximum: the step is kept and the next step is the last one times
    `1 + (wished - n)/8`, at most `maximum_timestep`. With 2 iterations and wished 4 the factor is 1.25.
  - `n` at the maximum: the step is kept, the next step is divided by 4 but not below `minimal_timestep`, and
    the step that reached the maximum, not the following reduced step, is left out of `control_print_history`
    (`top()` sets `step_history_skip` before `step_close()` in `top.cc`).
  - `n` at the maximum and the step already at `minimal_timestep`: with
    `control_timestep_iterations_automatic_stop -yes` (the default) the run ends with
    "The minimal timestep is reached. The calculation is terminated."; with `-no` the step size stays at
    `minimal_timestep`.
- Without `minimal_timestep` (two-value form, or the value 0.) a step smaller than 1.e-4 of the first step of
  the span is not taken (`EPS_DTIME` in `top.cc`), and the unfinished span ends the run with the warning
  "the minimal time step size is reached" unless `control_timestep_iterations_automatic_stop` is `-no`.
- The record must not swallow the next keyword. A short list ends at the next keyword token.
- The index of the record needs at least one unknown in the initialization part; the input check in `check()`
  in `check.cc` (`check_unknowns_are_specified()`) rejects the record otherwise.
- The record is read in `top()` in `top.cc`. The definition is `CONTROL_TIMESTEP_ITERATIONS_AUTOMATIC` in
  `db_records.cc` (`db_records_initialize()`), which requires `CONTROL_TIMESTEP` at the same index.

## Differences with the Professional version

No known differences.

## See also

- [control_timestep_iterations_automatic_minimum_maximum_wished](control_timestep_iterations_automatic_minimum_maximum_wished.md)
- [control_timestep](control_timestep.md)
- [control_timestep_until_data](control_timestep_until_data.md)
- [control_timestep_adjust_minimum_iterations](control_timestep_adjust_minimum_iterations.md)

## History

- The two-value form is the legacy GNU form; the three-value form adds the minimal time step in the middle
  (2026-11-26).
- Default iteration counts 2 8 4, as the Professional (`F5 W1 U4`, 2026-11-02).
- The step-size law and the minimal-time-step stop follow the Professional (`C94`, 2026-11-26).
