# bounda_sine

Imposes the load of a boundary record as a sum of sine functions of time.

**Status:** complete

## Description

`bounda_sine` gives the value of a `bounda_dof`, `bounda_unknown` or `bounda_force` record of the same index as a sum of sine functions of time, instead of the time table of a `bounda_time` record. It is used to excite a model with one or more frequencies and to read the response, for example with `control_print_history`.

The record holds a time window and one or more frequency and amplitude pairs. Inside the window the prescribed value is

```
sum_i amplitude_i * sin(2*pi*frequency_i*t)
```

with `t` the time at the end of the step. A frequency of zero gives a constant value equal to its amplitude. Outside the window the dof is not prescribed by this record and is free again.

## Syntax

```
bounda_sine <index> <start_time> <end_time> <freq_0> <amp_0> [<freq_1> <amp_1> ...]
bounda_dof  <index> <node selection> <dof>
bounda_time ...
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Boundary index; it must be the index of the `bounda_dof`, `bounda_unknown` or `bounda_force` record to which the sine is applied. |
| `start_time` | Start of the window in which the sine is imposed. |
| `end_time` | End of the window; from the step after it the dof is free again. |
| `freq_i` | Frequency of the i-th term in cycles per unit time. |
| `amp_i` | Amplitude of the i-th term, in the units of the prescribed dof. |

At least one frequency and amplitude pair is needed. Pairs beyond the first are read from the record in order.

## Example

One `-bar2` element with node 1 held and the velocity of node 2 prescribed by `bounda_sine 1 0. 1. 0. 0.5 0.25 1.`: a constant term of 0.5 (frequency 0) plus a sine of frequency 0.25 and amplitude 1. The run ends at t = 1 with two steps of 0.5, so the velocity of node 2 is `0.5 + sin(2*pi*0.25*1) = 1.5`.

```tochnog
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
group_materi_elasti_young 0 100.
group_materi_elasti_poisson 0 0.
group_materi_memory 0 -total_linear
bounda_dof 0 1 -velx
bounda_time 0 0. 0. 10. 0.
bounda_dof 1 2 -velx
bounda_sine 1 0. 1. 0. 0.5 0.25 1.
control_timestep 0 0.5 1.
target_item 0 -node_dof 2 -velx
target_value 0 1.5 1.e-8
end_data
```

Look at `node_dof  2  1.5 1.35355339059 135.355339059 ...` in the `.dbs` file: the velocity is 1.5 at t = 1, and the following values are the displacement and the stress that follow from it.

## Notes

- `BOUNDA_SINE` is defined as a variable-length double precision record in `db_records.cc`. `bounda()` in `bounda.cc` reads the time window and frequency pairs and evaluates each term with `sine_term()` in `math.cc`.
- The window is tested with the time at the start of the step: the sine is imposed while `start_time <= t_start <= end_time`. The sine value itself is evaluated at the time at the end of the step, `t = t_start + time step`, and the phase is the absolute time: `sin(2*pi*frequency*t)`, not shifted to `start_time`. With `start_time` = 0 the first step therefore takes the sine at the end of the step and the sine is zero at t = 0.
- When the window excludes a step, the dof is not bounded at all in that step and the solution determines it, like a dof that is outside its `bounda_time` table.
- A frequency of 0 imposes a constant value equal to its amplitude, also when it is combined with other terms. Its contribution to the velocity of a prescribed displacement is 0.
- If a `bounda_time` record exists at the same index, the sine is used and the table is ignored; give one of them.
- The record affects a prescribed value (`bounda_dof` / `bounda_unknown`) and a nodal force (`bounda_force`) alike.
- The record needs a model with at least one unknown (`materi_velocity`, `condif_temperature`, `groundflow_pressure`, ...); without one the run stops with `Error: no unknowns (e.g. condif_temperature, ..) initialized`.

## Differences with the Professional version

No known differences.

## See also

- [bounda_dof](bounda_dof.md)
- [bounda_time_factor](bounda_time_factor.md)
- [control_print_history](control_print_history.md)

## History

- The GNU version used to read the record without `end_time` (`start_time freq amp ...`), which shifted every pair by one slot. The layout above is the current one; an input written for the old layout now contributes nothing.
