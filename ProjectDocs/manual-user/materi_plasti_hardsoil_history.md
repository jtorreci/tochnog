# materi_plasti_hardsoil_history

Initialization record that adds the pressure history variable of the Hardening-Soil model, the largest absolute pressure reached so far, to the nodal dof records.

**Status:** complete

## Description

`materi_plasti_hardsoil_history` is an initialization record. It adds
one scalar dof, named `hshis`, to the `node_dof` records for the
Hardening-Soil model. The dof holds the largest absolute value of the
mean pressure that the material point has reached:

```
hshis = max over the steps of |p|,  p = -(sigxx + sigyy + sigzz)/3
```

The value decides which elastic branch of
`group_materi_elasti_hardsoil` is active. While the trial pressure of a
step stays at the history maximum the material is on first loading and
uses `E50`; when the pressure falls below the maximum the material is
unloading or reloading and uses `Eur`. A small band of 0.1 % of the
history keeps the switching stable against the scatter of the global
iterations.

The record has its own dof, separate from the one of
[materi_stress_pressure_history](materi_stress_pressure_history.md)
(`sph`), although both hold a running maximum of the absolute pressure.
The two records can be declared together; each dof is then updated and
reported separately. `group_materi_elasti_hardsoil` and
`group_materi_plasti_hardsoil` both require this record, and the data
check also asks for `materi_stress`.

## Syntax

```
materi_velocity
materi_displacement
materi_strain_total
materi_strain_plasti
materi_strain_plasti_hardsoil
materi_plasti_hardsoil_history
materi_stress
end_initia
```

The record takes no index and no value. Its dof is reset like any other
dof, usually to the initial in-situ absolute pressure:

```
control_reset_dof             1  -hshis
control_reset_value_constant  1  100.
```

## Parameters

| Parameter | Meaning |
|---|---|
| `hshis` | Largest absolute mean pressure reached at the material point (dof name). |

## Example

One axisymmetric quad4 of a medium dense Hardening-Soil material
(`group_materi_plasti_hardsoil` with `group_materi_elasti_hardsoil`)
under 100 kPa cell pressure, compressed axially for two steps of
0.0005:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_strain_total
materi_strain_plasti
materi_strain_plasti_hardsoil
materi_plasti_hardsoil_history
materi_stress
end_initia
node 1 0. 0.
node 2 1. 0.
node 3 0. 1.
node 4 1. 1.
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_axisymmetric 0 -yes
group_materi_memory 0 -total_linear
group_materi_plasti_hardsoil 0 0.61086 0. 0. 0.9
group_materi_elasti_hardsoil 0 30000. 100. 0.333 0. 90000. 100. 0.333
start_define
  lo geometry_line counter_a
end_define
lo 0. 0. 1. 0. 1.e-4
start_define
  inn geometry_line counter_a
end_define
inn 0. 0. 0. 1. 1.e-4
start_define
  up geometry_line counter_a
end_define
up 0. 1. 1. 1. 1.e-4
start_define
  out geometry_line counter_a
end_define
out 1. 0. 1. 1. 1.e-4
bounda_dof 1 -lo -vely
bounda_dof 2 -inn -velx
bounda_dof 3 -up -vely
bounda_time 3 -1.
force_edge_normal 1 -100.
force_edge_normal_geometry 1 -out
control_reset_dof 1 -hshis
control_reset_value_constant 1 100.
control_reset_dof 2 -sigxx -sigyy -sigzz
control_reset_value_constant 2 -100.
control_timestep 10 0.0005 0.001
target_item 0 -node_dof 4 -hshis
target_value 0 105.021 5.e-3
target_item 1 -node_dof 4 -sigyy
target_value 1 -115.064 5.e-3
end_data
```

`hshis` starts at the reset 100 and grows with the compression to
105.021, the largest absolute mean pressure of the run, while the axial
stress `sigyy` reaches -115.064.

## Notes

- The dof is an integration-point state: a hardsoil group increases it
  with the returned stress of each step; an element without
  `group_materi_elasti_hardsoil` leaves it unchanged. A node shared by
  a hardsoil element and an elastic element therefore reports the
  recovered mean of its elements.
- The nodal value shown in `node_dof` and used in plots is the
  recovered average of the integration-point values with the same
  weights as the strains; the constitutive update always uses the value
  of the integration point.
- Without this record the switch of `group_materi_elasti_hardsoil`
  cannot work, and the group data check stops the run.
- In a step that starts from the history maximum and is loaded on the
  virgin path, the switch needs both the trial pressure of the step and
  the pressure of the previous global iteration below the band before
  it takes `Eur`. This keeps plastic loading steps on `E50`.

## Differences with the Professional version

- In 3D with an intermediate principal stress near an isotropic start
  the flow of the hardening differs, so `hshis` differs a little
  (`C210-HARDSOIL-INTERMEDIATE`: GNU 219.590, Professional 220.321).
  See [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- With `m` > 0 the modulus of the Professional follows the axial stress
  instead of the confinement stress of its own manual, which changes
  the pressures and with them the history (`HARDSOIL-STIFF-BASE`).
- In plastic loading with `Eur` different from `E50` the Professional
  takes `Eur` inside loading steps because the pressure of a
  non-converged iterate dips below the history; the GNU keeps `E50` on
  the virgin path (`HARDSOIL-EUR-SWITCH-NOISE`).
- When the absolute pressure stays at its maximum (isochoric loading)
  the Professional switches to `Eur` on round-off; the GNU keeps `E50`
  with a relative tolerance of 1e-10 (`HARDSOIL-SWITCH-ROUNDOFF`).

## See also

- [group_materi_elasti_hardsoil](group_materi_elasti_hardsoil.md)
- [group_materi_plasti_hardsoil](group_materi_plasti_hardsoil.md)
- [materi_strain_plasti_hardsoil](materi_strain_plasti_hardsoil.md)
- [materi_stress_pressure_history](materi_stress_pressure_history.md)
- [control_reset_dof](control_reset_dof.md)

## History

- 2026-12-08: own dof `hshis` kept next to `sph` (BACKLOG `C171`);
  Professional name `hshis` (BACKLOG `C157`).
- 2026-12-18: integration-point state, raised in hardsoil groups only
  (`HSHIS-NON-HARDSOIL` resolved and removed).
- 2026-12-19: value from the returned stress and a band of 1e-3 in the
  switch (BACKLOG `C208`); shared nodes equal to the mean
  (`HSHIS-SHARED-NODE` resolved).
- 2026-12-20: `hshis` at a shared node after `control_restart` equal to
  the mean (BACKLOG `C211`).
- Tests: `test-2026/hardsoil_stress_pressure_history_both1`,
  `hardsoil_history_non_hardsoil1`, `hardsoil_isochoric_switch1`,
  `hardsoil_eur_switch_loading1`, `hardsoil_restart_shared_node1`,
  `mhardsoil_elast`, `mhardsoil_unload`.
