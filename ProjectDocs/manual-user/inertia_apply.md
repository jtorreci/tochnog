# inertia_apply

Global switch that includes or excludes the inertia terms of the principal dofs.

**Status:** Professional alias

## Description

`inertia_apply` includes or excludes the inertia terms of the principal dofs: the material mass for `materi_velocity`, the heat capacity for `condif_temperature` and the storage capacity for `groundflow_pressure`.

- `-yes`: the inertia terms are assembled; the analysis is dynamic, or the heat conduction or ground water flow is transient.
- `-no`: the inertia terms are skipped; the equations of the principal dofs become quasi-static or steady. This is the default.

`inertia_apply` is the input name of the GNU record `options_inertia`, to which `db_number()` in `database.cc` maps it; `control_inertia_apply` maps to `control_options_inertia`. `general()` in `general.cc` and `truss()` in `truss.cc` read the switch, and `parallel_new_dof_before()` in `dof.cc` reads it to decide whether the mass of `node_mass` enters the nodal equations; the gravity load of `node_mass` always acts.

The record applies to all time steps. `control_inertia_apply index switch [switch_1 ...]` is the per-timestep form and overrides the global record for the time steps of its control index.

## Syntax

```
inertia_apply switch
control_inertia_apply index switch [switch_1 ...]
```

`switch` is `-yes` or `-no`.

`options_inertia` is an INTEGER record of one value without an index; `control_options_inertia` is an INTEGER record of variable length with an index and data class CONTROL; see `db_records_initialize()` in `db_records.cc`.

## Parameters

| Parameter | Meaning |
|---|---|
| `switch` | `-yes` includes the inertia terms of the principal dofs; `-no` skips them. Default `-no`. |
| `index` | Control index of the time steps (control form only). |
| `switch_1 ...` | Further switches of the control form. They are accepted in the input; the GNU uses the first value for every principal dof. |

## Example

```tochnog
(
A density-loaded block: the inertia term of the velocity is included.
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
group_materi_density 0 2.
geometry_line 1 0 0 1 0 0.01
geometry_line 2 0 0 0 1 0.01
geometry_line 3 0 1 1 1 0.01
bounda_dof 0 -geometry_line 1 -vely
bounda_dof 1 -geometry_line 2 -velx
bounda_dof 2 -geometry_line 3 -vely
force_gravity 0. -10.
inertia_apply -yes
control_timestep 0 0.1 0.1
end_data
```

The block carries its own weight. With `inertia_apply -yes` the mass of the block is included in the momentum equation; without the record the same input solves the static equilibrium.

## Notes

- Without either record the switch is `-no`: a model with a density, a heat capacity or a storage capacity runs static or steady unless `inertia_apply -yes` or `control_inertia_apply -yes` is given.
- `options_inertia` needs at least one initialised unknown (input check in `check.cc`).
- The lumped mass or capacity of the principal dofs is the row sum of the integration rule of the element, except for the `-tet10` and `-tria6`, which use positive HRZ masses; see the differences below.

## Differences with the Professional version

- The lumped mass or capacity of the `-tet10` (5-point rule) uses positive HRZ masses in the GNU: V/36 at a corner and 4V/27 at a mid-edge node. The Professional sums the rows of its 5-point rule, which gives negative corner masses (-V/20 and V/5) and makes its solver fail on a sudden-gravity tet10 column. Static results are unaffected. Id: `TET10-HRZ`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- The lumped mass or capacity of the `-tria6` uses positive HRZ masses in the GNU for every integration rule: A/19 at a plane corner and 16A/57 at a mid-side node; in an axisymmetric analysis the r-weighted diagonal scaled to 2 pi A r_c. The Professional sums the rows: corner masses 0 in plane analysis and negative corners in axisymmetric analysis. Static results are unaffected. Id: `TRIA6-HRZ`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- A contact problem with `inertia_apply -yes` and `solver -diagonal` runs in the GNU; the Professional stops with a segmentation fault on the first step. Id: `CONTACT-INERTIA-DIAGONAL-CRASH`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- The GNU accepts both the Professional name `inertia_apply` and the legacy name `options_inertia` for the same record; the Professional rejects the legacy name. Id: `DIALECT`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [contact_target_geometry](contact_target_geometry.md)
- [integration_quadrature_and_stress_recovery](integration_quadrature_and_stress_recovery.md)

## History

- The default switch was changed from `-yes` to `-no`, the Professional default.
