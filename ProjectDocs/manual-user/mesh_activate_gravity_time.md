# mesh_activate_gravity_time

## Description

`mesh_activate_gravity_time` gradually activates the **gravity** for
elements between `time_start` and `time_end`, from the bottom to the top of
the mesh (typical for dam/dumping construction). The element activation
time is interpolated from the global window and the lowest coordinate of
the element. Between the element start and end activation times the gravity
ramps from 0 to its full value.

The elements to which the record applies are selected by:
- `mesh_activate_gravity_element` (element range),
- `mesh_activate_gravity_element_group` (element groups),
- `mesh_activate_gravity_geometry` (elements inside a geometry).
Without a selection record, all elements apply.

`mesh_activate_gravity_time_initial` sets a time of birth before which the
element is completely inactive. `mesh_activate_gravity_time_strain_settlement
-yes` marks the record as combined with `strain_settlement_parameters`.
`mesh_activate_gravity_method` selects `-method1` (element inactive before
activation) or `-method2` (element active with reduced stiffness via
`mesh_activate_gravity_stiffness_factor`). `control_mesh_activate_gravity_apply`
selects which records are applied.

## Uso

Place it in the data part:

```
mesh_activate_gravity_time 0  0.0 1.0
mesh_activate_gravity_element 0  -ra 1 5 -ra
```

## Parámetros

| Record | Parameters | Meaning |
|--------|------------|---------|
| `mesh_activate_gravity_time` | `time_start time_end` | Global activation window. |
| `mesh_activate_gravity_element` | element range | Elements to activate. |
| `mesh_activate_gravity_element_group` | groups | Element groups to activate. |
| `mesh_activate_gravity_geometry` | geometry | Elements inside the geometry. |
| `mesh_activate_gravity_time_initial` | `time_of_birth` | Element inactive before this time. |
| `mesh_activate_gravity_time_strain_settlement` | `-yes` | Combine with `strain_settlement_parameters`. |
| `mesh_activate_gravity_method` | `-method1`/`-method2` | Activation method. |
| `mesh_activate_gravity_stiffness_factor` | factor | Stiffness reduction for method 2 (default 1e-6). |
| `control_mesh_activate_gravity_apply` | indexes | Which `mesh_activate_gravity_*` records apply. |

## Related

- `strain_settlement_parameters` — the settlement creep model combined with
  this record (`mesh_activate_gravity_time_strain_settlement -yes`).
- `force_gravity` — the gravity vector that is gradually activated.

## Estado de implementación

- **Implementado**: `mesh_activate_gravity_time` (gradual gravity activation,
  `mesh_activate_gravity_factor` in mesh.cc, applied in materi.cc). The
  element selection (`_element`/`_element_group`/`_geometry`),
  `_time_initial`, the factor interpolation, and **`_method`** (method 1 and
  2) with **`_stiffness_factor`** are implemented. Method 2 keeps the element
  active with reduced stiffness before activation (the material tangent and
  stress increment are scaled by the stiffness factor in materi.cc); method 1
  takes it out of the calculation (C46d). Validated with `mesh_act_grav` and
  `mesh_act_grav2` (method 2), `mesh_activate_gravity_time1` (method 2) and
  `mesh_activate_gravity_method1` (method 1).

## F4 T8 (2026-10-10): aligned with the manual and the Professional

- The records are indexed: `mesh_activate_gravity_time index ...` applies
  to the elements selected by the `_element` / `_element_group` /
  `_geometry` record with the same index (none: all elements), and
  `_method`, `_stiffness_factor`, `_time_initial` are read at that index.
  Before, only index 0 was read (the Professional `mesh_activate1` uses
  index 10: the GNU applied full gravity from the first step).
- Bottom to top: the element start (end) time is interpolated from
  `time_start`/`time_end` and the lowest (highest) vertical coordinate of
  the element within the vertical range of all elements of the record.
- Default `-method2` (manual 6.810). Before its start time a method-2
  element has no gravity and its stiffness (material tangent and stress
  increment) is multiplied by the stiffness factor; between the start and
  end times it has full stiffness and ramping gravity.
- `-method1`: before its start time the element is out of the
  calculation (C46d, 2026-11-26, as the Professional): it adds no stiffness,
  load or stress; a node without any element in the calculation stays at
  rest (velocity and integrated velocity 0, its other dofs set to zero by
  `global_node_dof_empty -yes`) and is not driven by `bounda_dof`; the
  nodal stress averages only the elements in the calculation. Before, the
  GNU ignored `-method1` and gave the `-method2` results.

Professional `mesh_activate1` (202 nodes, 1000 steps): final `veliy`,
`vely` and `sigyy` = Professional to 3e-4 relative (vely top -9.9504e-6 vs
-9.95e-6; before F4 T8 vely 0) and its target passes. Test
`validation-suite/test-2026/mesh_activate_gravity_time1` (targets =
Professional values, t = 0.5 with the front half way).

## Differences with the Professional version

- The former partly-activated-element residual (DIVERGENCES C46d) is
  closed: the `mesh_activate_gravity_time1` column equals the
  Professional to 3e-12 in the nodal dofs.
- `-method1` (2026-12-06, = Professional): an element enters the
  calculation in the step whose end time is strictly after its start
  time, compared without tolerance. The end of a step is the accumulated
  time, and the last step of a `control_timestep` ends exactly at its end
  time, so round-off decides the case of a start time on a step end (0.01
  added 25 times passes 0.25: in; 0.25 against 0.25: out). Tests
  `test-2026/mesh_activate_gravity_method1_step_end1` / `_end2`.
- `-method1` with `control_mesh_macro`: since 2026-12-06 the macro mesh
  coordinates round as the Professional (METHOD1-MACRO-ROUNDING closed),
  so the activation step of an element whose start time is a step end is
  the same. Test `test-2026/mesh_activate_gravity_method1_macro1`.
- The nodal strains (`materi_strain_total`, `_elasti`, `_plasti` and the
  per-model plastic strains) of a node shared by a born element are the
  weighted average of the current point strains, as the stress
  (STRAIN-RECOVERY-BIRTH closed 2026-12-06, = Professional).
- With `materi_strain_total` the nodal stress is an incremental recovery
  in the GNU. Since 2026-12-06 an element that enters the calculation
  (`-method1`, `group_time`) enters it with its whole stress, so the node
  it shares with older elements gets the weighted average of the current
  point stresses, as the Professional (front node sigyy -2.5, before
  -2.625; test `mesh_activate_gravity_method1_strain_total1`). Other
  causes of a difference between the incremental recovery and the
  Professional's absolute recovery were removed later the same day: the
  GNU now uses the absolute recovery in every case (STRESS-RECOVERY-INCREMENTAL
  closed, see nodal_stress_recovery).
