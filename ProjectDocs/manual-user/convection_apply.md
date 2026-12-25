# convection_apply

Global switch that assembles or suppresses the convection of the material with respect to the mesh.

**Status:** Professional alias

## Description

`convection_apply` turns the convective transport terms of the transported fields on or off. With `-yes` the fields are convected with the material as it flows through the mesh; with `-no` the convective terms are left out and only the diffusion terms remain.

The switch governs the transport of the material with respect to the mesh only. The heat transport by a prescribed `group_condif_flow` and by the groundflow velocity (`groundflow_velocity`) is always applied, whatever the value of the record.

The record applies to all time steps. `control_convection_apply index switch` is the per-timestep form; it overrides the global switch for the time steps of its control index.

`convection_apply` is the input name of the GNU record `options_convection`, to which `db_number()` in `database.cc` maps it; `control_convection_apply` is mapped to `control_options_convection`. Both are read by `convection_apply_switch()` in `general.cc`. `general()` and the element routines of beams, trusses, springs and contact springs (`beam.cc`, `truss.cc`, `spring.cc`, `conspr.cc`) use the switch.

The convection is off when `materi_displacement` is initialised, for a node with `node_convection_apply -no`, and in a direction in which the mesh follows the material (`mesh -follow_material`). An analysis with `materi_velocity` on a mesh fixed in space (`mesh -fixed_in_space`) needs an explicit `convection_apply -yes`: the default is `-no`.

## Syntax

```
convection_apply switch
control_convection_apply index switch
```

`switch` is `-yes` or `-no`.

`options_convection` is an INTEGER record of one value without an index; `control_options_convection` is an INTEGER record of one value with an index and data class CONTROL; see `db_records_initialize()` in `db_records.cc`.

## Parameters

| Parameter | Meaning |
|---|---|
| `switch` | `-yes` assembles the material convection; `-no` suppresses it. Default `-no`. |
| `index` | Control index of the time steps (control form only). |

## Example

```tochnog
(
1D heat conduction with a uniform material velocity; the material is convected.
)
echo -no
number_of_space_dimensions 1
condif_temperature
materi_velocity
materi_strain_total
materi_stress
end_initia
mesh -fixed_in_space
inertia_apply -no
node 1  0
node 2  1
node 3  2
element 1  -bar2 1 2
element 2  -bar2 2 3
bounda_dof 0  1 -temp
bounda_time 0  0. 1. 100. 1.
bounda_dof 1  3 -temp
bounda_time 1  0. 0. 100. 0.
bounda_dof 2  -ra -from 1 -to 3 -ra -velx
bounda_time 2  0. 10. 100. 10.
group_type 0  -materi -condif
group_materi_density 0  1.
group_materi_viscosity 0  10.
group_materi_elasti_compressibility 0  1.
group_materi_memory 0  -updated_linear
group_condif_density 0  1.
group_condif_capacity 0  1.
group_condif_conductivity 0  0.1
control_timestep 0  1. 2.
convection_apply -yes
end_data
```

The heat is convected downstream: the middle node 2 reaches `temp` 1. Without the record the same model gives the pure diffusion value 0.5.

## Notes

- When neither record is set the switch is `-no`. An Eulerian analysis (`mesh -fixed_in_space` with `materi_velocity`) needs an explicit `convection_apply -yes`.
- On a mesh direction fixed in space, `-yes` stops the run with an error in an analysis with beams, trusses, springs or single-node contact springs (`materi_velocity_integrated`); the message reads `Error: set OPTIONS_CONVECTION to -NO in analysis with ...`.
- The GNU accepts both the Professional name `convection_apply` and the legacy name `options_convection` for the same record.
- The artificial diffusion that damps convection wiggles is set by `convection_stabilization` (the record `options_stabilization`): `-no` switches it off; the default and `-maximal` use the same Peclet-based artificial diffusion in `general()` in `general.cc`, and `-maximal` adds a clamp of a `condif_temperature` to its element extremes. It does not mean stronger diffusion.

## Differences with the Professional version

- The GNU convects from the first step of a run. The Professional skips the convection in the first step and in a step that follows a step much smaller than it; from then on the two agree. Id: `C212-FIRST-STEP-CONVECTION`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- An explicit `convection_apply -no` next to `materi_displacement` is accepted by the GNU; the Professional refuses the record. Id: `CONVNO`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- The GNU accepts the legacy name `options_convection`; the Professional rejects it. Id: `DIALECT`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- A channel flow with `convection_apply -yes`, `inertia_apply -no` and `group_materi_stokes -no` reaches a steady velocity in the GNU; the Professional drifts with the time. Id: `C72-V1`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- Neither program convects the integration-point stress state with `convection_apply`; the GNU record [convection_intpnt_apply](convection_intpnt_apply.md) does. Id: `C72`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- With `node_mesh` mixing `-follow_material` and `-fixed_in_space` nodes in one element and `convection_apply -yes`, the GNU has no material convection in the equations of a following node; the Professional gives a slightly different result. Id: `C163-NODE-MESH-MIXED`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [convection_intpnt_apply](convection_intpnt_apply.md)
- [mesh](mesh.md)
- [group_materi_stokes](group_materi_stokes.md)

## History

- The default switch was changed from `-yes` to `-no`, the Professional default.
