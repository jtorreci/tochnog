# control_timestep_adjust_minimum_iterations

Switch for raising the minimum number of iterations of the automatic time stepping; the GNU accepts the record
and keeps the minimum.

**Status:** partial: the record is parsed and stored, but no routine reads it. Both switches behave the same.

## Description

`control_timestep_adjust_minimum_iterations` is the switch that lets the program raise the minimum number of
equilibrium iterations per step of the automatic time stepping when the step-size law alone does not bring the
step to convergence. The record exists in the GNU database (`CONTROL_TIMESTEP_ADJUST_MINIMUM_ITERATIONS` in
`db_records.cc`, `db_records_initialize()`): the parser accepts it and stores the value, but no routine reads
it. The minimum number of iterations therefore stays as it is set, by default 2 or by
[control_timestep_iterations_automatic_minimum_maximum_wished](control_timestep_iterations_automatic_minimum_maximum_wished.md),
whether the switch is `-yes` or `-no`. The record has no effect on a calculation.

The automatic time stepping itself, its step-size law and the minimal time step are described on
[control_timestep_iterations_automatic](control_timestep_iterations_automatic.md) and the record that bounds
its iteration counts.

## Syntax

```
control_timestep_adjust_minimum_iterations <index> <switch>
```

`index` is the control index of the automatic stepping to which the switch would apply. The same index as the
`control_timestep_iterations_automatic` record.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Control index. |
| `switch` | `-yes` or `-no`. The GNU stores the value and keeps the minimum number of iterations for either one. |

The record holds one integer value.

## Example

```tochnog
(
One quad4 with automatic time stepping and the adjust switch.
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
control_timestep_iterations_automatic_minimum_maximum_wished 0 2 8 4
control_timestep_adjust_minimum_iterations 0 -no
control_print_history 0 -post_point_dof 0 -velx
end_data
```

The run exits 0 and the step ends in `post_point_dof_0_velx.his` grow by the factor 1.25 of the step-size
law, exactly as without the adjust record.

## Differences with the Professional version

No known differences. The switch is not implemented in the GNU: see **Status**.

## See also

- [control_timestep_iterations_automatic](control_timestep_iterations_automatic.md)
- [control_timestep_iterations_automatic_minimum_maximum_wished](control_timestep_iterations_automatic_minimum_maximum_wished.md)
- [control_timestep](control_timestep.md)
