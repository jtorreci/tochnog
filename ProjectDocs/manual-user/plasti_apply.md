# plasti_apply

Global switch that ignores the plasticity data of the input.

**Status:** complete

## Description

`plasti_apply -no` neglects every plasticity record of the input for all timesteps, so the calculation is carried
out with the elastic law alone. It is the quick way to run a model without commenting out its yield surfaces,
cut-offs and plastic hardening records. The plastic strain accumulated in earlier steps is kept, so a later step
with plasticity on continues from the state already reached.

`control_plasti_apply` is the per-timestep form: the switch applies to the control index it carries. When both
records exist, the control record at the index of the running timestep overrules the global record. The per-group
switch is [group_plasti_apply](group_plasti_apply.md).

## Syntax

```
plasti_apply switch
control_plasti_apply index switch
```

## Parameters

| Parameter | Meaning |
|---|---|
| `switch` | `-yes` (default) applies the plasticity data, `-no` ignores it. |
| `index` | Control index of the timestep the switch applies to. |

`plasti_apply` takes no index.

## Example

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_plasti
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
group_materi_plasti_mohr_coul 0 0.5 1. 0.
geometry_line 1 0 0 1 0 0.01
geometry_line 2 0 0 0 1 0.01
geometry_line 3 0 1 1 1 0.01
bounda_dof 0 -geometry_line 1 -vely
bounda_dof 1 -geometry_line 2 -velx
bounda_dof 2 -geometry_line 3 -vely
bounda_time 2 0 -0.02 100 -0.02
control_timestep 0 0.1 1.
plasti_apply -no
target_item 0 -node_dof 4 -sigyy
target_value 0 -21.978 1.e-3
end_data
```

A square block of a Mohr-Coulomb material is pressed vertically at the top. With `plasti_apply -no` the target is
the elastic answer `sigyy = -21.978`; with the record removed, on the same model, the yield surface cuts the stress
down to `sigyy = -3.39353`.

## Notes

- With `-no` the yield test is not run at all: the elastic trial stress is the solution of the step. The plastic
  strain of earlier steps is not reset.
- The switch reaches more than the solid yield surfaces. It also switches off the direct cut-offs
  (`group_materi_plasti_mohr_coul_direct`, `_tension_direct`, `_compression_direct`), the incremental models
  (`group_materi_plasti_tskh`, `_aitskh`, `_camclay_incremental`), the hypoplastic laws (the stress and the
  hypoplastic history stay frozen), the truss plastic limit `group_truss_plasti`, the interface Mohr-Coulomb slip
  `group_interface_materi_plasti_mohr_coul_direct`, the beam plastic hinges `group_beam_force_moment_plasti`, the
  contact spring plasticity `group_contact_spring_plasti_*`, and the slide plastic caps of the slide family when no
  `control_slide_plasti_apply` record is present.
- The spring limit `group_spring_plasti` and the interface tension cut-off
  `group_interface_materi_plasti_tension_direct` are not switched off. The user
  stress routines `user_sigma()` and `stress_umat()` (umat laws) are not gated
  either; `group_materi_plasti_user` runs through `plasti_rule()` and is
  switched off with the other yield laws.
- A group with `group_plasti_apply -no` is elastic for that group; a group `-yes` does not overrule a global `-no`.
- `linear_calculation_apply -yes` rewrites the input to a linear calculation: it sets `plasti_apply -no`, deletes
  every `control_plasti_apply` record and removes the records of the groups `group_materi_plasti_*` and
  `group_interface_materi_plasti_*`.

## Differences with the Professional version

`group_truss_plasti` accepts one value here, a symmetric force limit in tension and compression, and two values
(compression, tension) as the Professional form. The Professional rejects the one-value form with
`Problem reading : group_truss_plasti`. This is the GNU input extension `TRUSS-PLASTI-ONE-VALUE` in
[DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md); `plasti_apply -no` also switches that truss limit
off.

The scope of the switch was measured against the Professional binary and aligns with it: the yield models, the
direct cut-offs, the incremental and hypoplastic laws, the truss, interface, beam, contact spring and slide
plasticity fall back to the elastic answer, and `group_spring_plasti` stays active in both programs.

## See also

- [control_plasti_apply](control_plasti_apply.md)
- [group_plasti_apply](group_plasti_apply.md)
- [linear_calculation_apply](linear_calculation_apply.md)
- [slide_plasti_friction](slide_plasti_friction.md)
