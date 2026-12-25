# control_restart

Restarts the calculation from the initial state at a control index.

**Status:** complete

## Description

`control_restart index -yes` puts the model back into its initial state during control index `index`:

- the mesh is the undeformed mesh: `node` is set back to `node_start_refined`, the coordinates of the current, possibly refined mesh;
- the nodal dofs `node_dof` are set back to `node_dof_start_refined`, their initial values;
- `time_current` is set back to its start value;
- for every active element the flag `element_dof_initialised` is cleared and the damage effective stress `element_intpnt_materi_stress_effective` is zeroed, so the integration-point state (stresses, strains, plastic strains and history variables kept in the integration points) is rebuilt from the reset nodal dofs.

Use it to calculate a path-dependent behaviour, such as plasticity or damage, completely from the start, typically on a mesh that an earlier pass has refined, or on a start state that the first phase of the run has prepared.

Element histories that are not integration-point dofs keep their values over the restart, for example the truss force `element_truss_force`, the spring force `element_spring_force` and the interface history records.

The restart is done by `restart()` in `restart.cc`, which `step_close()` in `top.cc` calls. Give the record a control index of its own, without time steps, between the phases of the calculation.

## Syntax

```
control_restart index switch
```

`control_restart` is an INTEGER record of one value, as `db_records_initialize()` in `db_records.cc` defines it.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Control index in which the restart is done. |
| `switch` | `-yes` restarts. `-no` does nothing. |

## Example

```tochnog
(
Run five steps, restart from the initial state, and run five more.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_elasti
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
geometry_line 1 0 0 1 0 0.01
geometry_line 2 0 0 0 1 0.01
geometry_line 3 0 1 1 1 0.01
bounda_dof 0 -geometry_line 1 -vely
bounda_dof 1 -geometry_line 2 -velx
bounda_dof 2 -geometry_line 3 -vely
bounda_time 2 0 0 1 0.02
control_timestep 10 0.05 0.05
control_restart 20 -yes
control_timestep 30 0.05 0.05
check_combination -no
end_data
```

Control index 20 has no time steps: the run takes the step of index 10, restarts in index 20, and then takes the step of index 30 from the initial state.

## Notes

- A restart does not touch element histories that lie outside the integration points, see the list in the description.
- The restart runs in `step_close()` in `top.cc`; when the control index of the record also has time steps, every step of that index ends with a restart.
- The run ends normally after the restart; a restart is not a stop.

## Differences with the Professional version

No known differences.

## See also

- [control_timestep](control_timestep.md)
- [number_steps](number_steps.md)
