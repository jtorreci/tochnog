# control_mesh_once_per_control

The one-shot mesh records act once per control index, on the first step of that index.

**Status:** complete

## Description

Several mesh records change the topology or the geometry of the model in a single operation: they create or duplicate nodes, duplicate elements or replace all coordinates. Such an operation must not be repeated on the later steps of the same control index.

The rule is: the records `control_mesh_macro`, `control_mesh_copy`, `control_mesh_move`, `control_mesh_switch` and `control_mesh_mirror` are applied once, on the first step of the control index that carries them, also when the same index carries a `control_timestep` with several steps. `control_mesh_map` follows the same rule and acts on the first step of its index only. Because of the rule a mesh record and the time stepping may share one index, as in the Professional examples:

- a `control_mesh_macro` next to a 20-step `control_timestep` generates the macro mesh once, not once per step;
- a `control_mesh_copy` and a `control_mesh_mirror` double the mesh once, not on every step;
- a `control_mesh_switch` swaps the axes once, so the coordinates do not return to their old order on the second step.

The operation is done again only when the control loop enters the index again, for example through a repeat of the calculation.

## Syntax

No record has the name `control_mesh_once_per_control`; the page describes how the one-shot records behave. A mesh record and a time stepping that share an index are written as two records with the same index:

```
control_mesh_macro 10 -rectangle 0 2 101
control_mesh_macro_parameters 10 0.05 0.5 0.1 1.
control_timestep 10 0.05 1.
```

## Parameters

| Record | Acts |
|---|---|
| `control_mesh_macro` | Once, on the first step of its control index. |
| `control_mesh_copy` | Once, on the first step of its control index. |
| `control_mesh_move` | Once, on the first step of its control index. |
| `control_mesh_switch` | Once, on the first step of its control index. |
| `control_mesh_mirror` | Once, on the first step of its control index. |
| `control_mesh_map` | Once, on the first step of its control index, and only with `-yes`. |

All of them take the control index as their first value, as their own pages show. A control index is entered when the control loop reaches it.

## Example

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_velocity_integrated
materi_strain_total
materi_stress
end_initia
geometry_line 10 0. 0. 1. 0. 1.e-4
group_type 0 -materi
group_materi_elasti_young 0 1.0e6
group_materi_density 0 1.0
bounda_dof 1 -geometry_line 10 -velx -vely
force_gravity 0. -10.
mesh_activate_gravity_time 10 0. 1.
control_mesh_macro 10 -rectangle 0 3 3
control_mesh_macro_parameters 10 0.5 0.5 1. 1.
control_timestep 10 0.05 0.1
end_data
```

The macro record and the two-step time stepping share control index 10. The run computes two steps on the same mesh of four `-quad4` elements and nine nodes; the macro is not generated a second time.

## Notes

- The control loop sets a first-step flag when it enters a control index (`step_start_control_entry` in `top.cc`), and `step_start()` copies it into a local flag and clears it before the one-shot operations run.
- `control_repeat` jumps back into the control loop, so the index is entered again and its one-shot operations run again.
- Not every mesh record follows this rule. `control_mesh_remove` is evaluated on every step of its control index, `merge()` runs in every step, and `control_mesh_extrude` runs once in the whole run, not once per control index.
- On one control index the one-shot operations run in a fixed order, independent of the order of the records in the input: `control_mesh_macro`, `control_mesh_copy`, `control_mesh_move`, `control_mesh_switch`, `control_mesh_mirror`. Later in the same step, and also once, `mesh_convert_quad8`, `mesh_convert_hex20`, `mesh_convert_tria6_tria3`, `extrude` and `mesh_map` run.

## Differences with the Professional version

- `control_mesh_move` follows the same once-per-index rule, but the GNU moves the node coordinates with it while the Professional only sets `node_start_refined`: [C46b](../DIVERGENCES-PROFESSIONAL.md#c46b), see [control_mesh_move](control_mesh_move.md).
- The order of the one-shot operations on one index equals the order measured on the Professional binary.

## See also

- [control_mesh_copy](control_mesh_copy.md)
- [control_mesh_mirror](control_mesh_mirror.md)
- [control_mesh_move](control_mesh_move.md)
- [control_mesh_switch](control_mesh_switch.md)
- [control_mesh_macro](control_mesh_macro.md)
- [control_mesh_map](control_mesh_map.md)

## History

F4 T7 (2026-10-10): the one-shot mesh records were made once per control index; before, they were re-applied on every time step of the index. F4 T8 (2026-10-10): the order of the records on one index and the application of `control_mesh_copy` and `control_mesh_mirror` after a time step were aligned with the Professional.
