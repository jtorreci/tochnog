# timestep_predict_velocity

Asks for the velocities of the previous time step as the starting guess of the current step; the GNU accepts
the record and does not apply it.

**Status:** partial: the record is parsed and stored, but no routine reads it. It does not change a calculation.

## Description

`timestep_predict_velocity` is the switch that would let the equilibrium iterations of a time step start from
the velocities of the previous step instead of from zero, which is of interest when convection dominates and
the previous velocity is a good guess for the next one.

The record exists in the GNU database (`TIMESTEP_PREDICT_VELOCITY` in `db_records.cc`,
`db_records_initialize()`): the parser accepts it and stores the value, but no routine of the program reads
it. Both switches, `-yes` and `-no`, therefore give the same results, and the iterations of a step start as
they do without the record. The starting values of the equilibrium iterations are described under
[control_timestep](control_timestep.md).

## Syntax

```
timestep_predict_velocity <switch>
```

The record has no index: it is one global switch for the whole run.

## Parameters

| Parameter | Meaning |
|---|---|
| `switch` | `-yes` or `-no`. The GNU stores the value and ignores it. |

The record holds one integer value and takes no index.

## Example

```tochnog
(
One quad4 with automatic time stepping switched off by
timestep_iterations_automatic_apply -no, and timestep_predict_velocity -yes.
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
timestep_iterations_automatic_apply -no
timestep_predict_velocity -yes
control_print_history 0 -post_point_dof 0 -velx
end_data
```

The run exits 0. Because `timestep_iterations_automatic_apply` is `-no`, the automatic record is not read and
`post_point_dof_0_velx.his` has the twenty steps of 0.05 from 0.05 to 1.0; `timestep_predict_velocity -yes`
changes nothing on top of that.

## Notes

### `timestep_iterations_automatic_apply`

The companion record `timestep_iterations_automatic_apply` is read in `top()` in `top.cc`, at every control
index with a `control_timestep`. It is a global integer switch of one value without an index.

| Parameter | Meaning |
|---|---|
| `switch` | `-yes` (the default): the `control_timestep_iterations_automatic` records are used. `-no`: every such record is neglected, as if it were absent. |

With `-no` the index takes the fixed number of iterations of `control_timestep_iterations` when that record is
present, and the default iteration count of [control_timestep](control_timestep.md) otherwise. The record is
defined as `TIMESTEP_ITERATIONS_AUTOMATIC_APPLY` in `db_records.cc` (`db_records_initialize()`).

## Differences with the Professional version

No known differences. The velocity prediction is not implemented in the GNU: see **Status**.

## See also

- [control_timestep](control_timestep.md)
- [control_timestep_iterations_automatic](control_timestep_iterations_automatic.md)
- [control_print_history](control_print_history.md)
