# control_timestep

Sets the time steps of one control index as pairs of a step size and a time span to cover.

**Status:** complete

## Description

`control_timestep` is the record that makes a calculation advance in time. It belongs to one control index and
holds one or more pairs: a step size and a time span. For each pair the program takes steps of that size until
the span is used up, then continues with the next pair. When the last pair is done, the control index is
finished and the next control index starts. Time is carried over from one control index to the next.

A pair whose step size does not divide its span ends with a shorter step: the program takes whole steps first
and then the remainder as a step of its own. When the remainder would be less than 1 % of the step just
taken, the program stretches that whole step instead, so that it ends exactly at the end of the span. Thus
`control_timestep 0 0.3 1.` ends its steps at 0.3, 0.6, 0.9 and 1., while `control_timestep 0 0.3325 1.` ends
them at 0.3325, 0.665 and 1. The automatic time stepping ends each span by the same rule; see
[control_timestep_iterations_automatic](control_timestep_iterations_automatic.md).

The number of equilibrium iterations per step is set by `control_timestep_iterations` or by an active
[control_timestep_iterations_automatic](control_timestep_iterations_automatic.md) record at the same index.
Without both, the program takes 2 iterations per step. It takes 3 when a multi-point constraint record is
active (`mpc_node_number`, `mpc_element_group`, `mpc_geometry`, `mpc_linear_quadratic`, unless `mpc_apply -no`
or `control_mpc_apply -no` switches them off), 3 when the index has `control_mesh_delete_geometry`, and 4 when
an element group has both `-materi` and `-groundflow` in its `group_type` and the unknown `groundflow_pressure`
is initialized.

Control indices run in increasing index order. An index that holds no control record is skipped, except the
highest control index of the input, which always runs. A control index without `control_timestep` takes no
time steps: it evaluates the post records once.

## Syntax

```
control_timestep <index> <step_size_0> <time_span_0> [<step_size_1> <time_span_1> ...]
```

`index` is the control index. The remaining values are read as pairs. An odd trailing value is not read.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Control index of the record. |
| `step_size_i` | Size of the time steps of pair `i`, in time units. A value of 0. or less takes no step in the pair. |
| `time_span_i` | Time span covered by pair `i`, in time units. The pair takes steps until the time has advanced by this amount. |

The values are double precision. The record is variable-length.

## Example

```tochnog
(
One quad4, compressed by a moving top edge, with time steps of 0.3
over a span of 1.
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
control_timestep 0 0.3 1.
control_print_history 0 -post_point_dof 0 -velx
end_data
```

The time column of `post_point_dof_0_velx.his` shows the step ends 0.3, 0.6, 0.9 and 1.0: a span of 1. with
steps of 0.3 closes with a step of 0.1, because the remainder is 33 % of a step and not less than 1 %.

## Notes

- The equilibrium iterations of the first step of a control index start from zero velocities in the starting
  guess. The later steps of the same index start from the converged velocities of the previous step. The first
  control index of the run keeps the velocities of the input. A `control_repeat` that re-enters the index
  counts as a new entry. The difference appears only when a step does not converge within its iterations, for
  example a contact spring that starts or stops slipping.
- The step size of a pair is multiplied by `control_timestep_multiplier` at every step when that record is
  present.
- A step smaller than 1.e-4 of the first step of the span is not taken (`EPS_DTIME` in `top.cc`). With a positive `minimal_timestep` in the three-value form of `control_timestep_iterations_automatic`, that explicit floor replaces and disables the relative `EPS_DTIME` floor.
- `control_bounda_relax` cannot share a control index with `control_timestep`. The run stops with
  "Error, CONTROL_BOUNDA_RELAX cannot be combined with CONTROL_TIMESTEP. Use another index."
- The record is read in `top()` in `top.cc`; a `control_timestep` at an index is also required by
  `calcul_force.cc`, `input.cc` (`input_check_required()`) and `data.cc` (`data()`), which scope the element
  type check, the `control_bounda_relax` check and the `control_reset_dof` reset to a control index that has
  time steps. The definition is `CONTROL_TIMESTEP` in `db_records.cc` (`db_records_initialize()`).

## Differences with the Professional version

No known differences.

## See also

- [control_timestep_iterations_automatic](control_timestep_iterations_automatic.md)
- [control_timestep_iterations_automatic_minimum_maximum_wished](control_timestep_iterations_automatic_minimum_maximum_wished.md)
- [control_timestep_adjust_minimum_iterations](control_timestep_adjust_minimum_iterations.md)
- [control_timestep_until_data](control_timestep_until_data.md)
- [control_print_history](control_print_history.md)

## History

- The default number of equilibrium iterations follows the Professional: 3 with an active multi-point
  constraint (`C41`), 3 with `control_mesh_delete_geometry` (`C145`), 4 for a coupled materi-groundflow group
  with `groundflow_pressure` (`C178`).
- The last step of a span is stretched only when less than 1 % of a step would remain (`LAST-STEP-STRETCH`,
  2026-11-26).
- The first step of a control index starts its iterations from zero velocities (`C178`, `C180`, 2026-12-10).
