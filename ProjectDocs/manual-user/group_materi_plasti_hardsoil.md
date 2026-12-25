# group_materi_plasti_hardsoil

Plastic part of the Hardening-Soil model: hyperbolic shear hardening, Mohr-Coulomb failure and
mobilised dilatancy.

**Status:** complete

## Description

`group_materi_plasti_hardsoil` is the plastic law of the Hardening-Soil model. It works together
with [group_materi_elasti_hardsoil](group_materi_elasti_hardsoil.md), which supplies the
stress-dependent moduli `E50` and `Eur`. The model is intended for monotonic loading of soils where
stiffness and strength depend on the confining stress.

The code forms the shear stress `q` as the difference between the extreme principal stresses
(`hardsoil_q()` in `plasti.cc`), the same value as `sig1 - sig3` in the compression-positive
convention of the model. The hyperbolic yield function and the Mohr-Coulomb failure limit are

```
qa = qf / Rf
f  = max( q/E50 - (1 - q/qa) (2 q/Eur + gamma_p),  (q - qf)/E50 )
qf = 2 sin(phi) (-sig3 + c cot(phi)) / (1 - sin(phi))
```

Here `sig3` is the largest algebraic eigenvalue of the stress, which is the minor compressive
principal stress in the compression-positive convention, and `phi` and `c` are the friction angle
and cohesion of this record. The yield function is capped at `q = qf`, so the shear stress stops on
the Mohr-Coulomb failure surface. `E50` and `Eur` come from the elastic hardsoil record evaluated at
the current `sig3`; if the base `-sig3 + c cot(phi)` is not positive, the elastic law uses `Eref` and
the plastic law does not yield.

The hardening variable `gamma_p` is computed from the principal values of the hardsoil plastic strain
in [materi_strain_plasti_hardsoil](materi_strain_plasti_hardsoil.md) as
`gamma_p = |eps1 - eps2 - eps3|`, with `eps1` the most compressive principal strain, plus an optional
initial contribution from
[control_materi_plasti_hardsoil_gammap_initial](control_materi_plasti_hardsoil_gammap_initial.md).
The yield function reads the value at the start of the step, so it stays fixed during the return.

Plastic flow follows the Mohr-Coulomb potential with the mobilized dilatancy angle of Rowe:

```
sin(psi_m)  = (sin(phi_m) - sin(phi_cv)) / (1 - sin(phi_m) sin(phi_cv))
sin(phi_cv) = (sin(phi) - sin(psi)) / (1 - sin(phi) sin(psi))
sin(phi_m)  = q sin(phi) / (q sin(phi) + qf (1 - sin(phi)))
```

`sin(psi_m)` is set to zero when the expression is negative, which makes the flow isochoric below the
critical-state angle and for `psi = 0`. The plastic strain lies in the plane of the largest and
smallest principal stresses and is zero along the intermediate stress when the principal stresses
are distinct. `psi_m` and the flow direction use the stress at the start of the step.

## Syntax

```
group_materi_plasti_hardsoil index phi c psi Rf
```

The record has four floating-point values after the integer element-group index. The initialization
part must contain `materi_stress`, `materi_velocity`, `materi_strain_plasti_hardsoil` and
`materi_plasti_hardsoil_history`. The same group needs a
[group_materi_elasti_hardsoil](group_materi_elasti_hardsoil.md) record.

## Parameters

| Parameter | Meaning | Accepted values |
|---|---|---|
| `index` | Integer element-group index. | integer |
| `phi` | Maximum friction angle in radians. | `sin(phi) > 0` and `cos(phi) > 0` |
| `c` | Cohesion in stress units. | floating point |
| `psi` | Dilatancy angle at failure in radians; gives `phi_cv` of the mobilized dilatancy. | floating point |
| `Rf` | Failure ratio in `qa = qf / Rf` (typically 0.9). | `Rf > 0` |

The record has no default values. A non-positive sine or cosine of `phi`, or a non-positive `Rf`,
stops with `db_error()` for `group_materi_plasti_hardsoil`. Without an elastic hardsoil record in the
group the run stops with `Error: GROUP_MATERI_PLASTI_HARDSOIL needs
group_materi_elasti_hardsoil`. The raw moduli `E50 <= 0` or `Eur <= 0` and a non-positive
`sigmaref + c cot(phi)` in the elastic record are data errors.

## Example

One quad4 with zero total strain and initial stress `sigxx = -2`, `Eref_50 = 1000`,
`Eref_ur = 3000`, `m = 0`, `phi = 0.523599` radians, `c = 10`, `psi = 0` and `Rf = 0.9`. The
deviatoric stress relaxes in the first step with the mean stress kept; the target checks
`sigxx = -0.666765`.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_strain_total
materi_strain_plasti
materi_plasti_hardsoil_history
materi_stress
materi_strain_plasti_hardsoil
end_initia
node 1 0. 0.
node 2 1. 0.
node 3 0. 1.
node 4 1. 1.
element 1 -quad4 1 2 3 4
bounda_dof 0 -ra 1 3 -ra -velx
bounda_time 0 0. 0. 1. 0.
bounda_dof 1 -ra 2 4 -ra -velx
bounda_time 1 0. 0. 1. 0.
bounda_dof 2 -ra 1 2 -ra -vely
bounda_time 2 0. 0. 1. 0.
bounda_dof 3 -ra 3 4 -ra -vely
bounda_time 3 0. 0. 1. 0.
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_hardsoil 0 1000. 100. 0.3 0. 3000. 100. 0.3
group_materi_plasti_hardsoil 0 0.523599 10. 0. 0.9
control_reset_dof 0 -sigxx
control_reset_value_constant 0 -2.
global_element_dof_from_node_dof -yes
control_timestep 0 0.1 0.1
control_timestep_iterations 0 8
target_item 0 -node_dof 1 -sigxx
target_value 0 -0.666765 1.e-4
end_data
```

## Output

The plastic strain is stored in `materi_strain_plasti` and in the dedicated dof of
[materi_strain_plasti_hardsoil](materi_strain_plasti_hardsoil.md). The pressure history is the
`hshis` dof of
[materi_plasti_hardsoil_history](materi_plasti_hardsoil_history.md).

## Notes

- `db_records.cc` `db_records_initialize()` defines the four-value floating-point record.
  `check.cc` `check()` requires `materi_stress`, `materi_velocity`,
  `materi_strain_plasti_hardsoil` and `materi_plasti_hardsoil_history`. `materi_plasti_kappa` is not
  needed.
- `plasti.cc` `plasti_rule()` reads `phi`, `c`, `psi` and `Rf`, checks `sin(phi)`, `cos(phi)` and
  `Rf`, and requires `group_materi_elasti_hardsoil`. It computes `qf` with `hardsoil_failure()`,
  builds the hyperbolic and failure yield values, and uses `hardsoil_sin_psi_mobilized()` and
  `hardsoil_flow_dir()` for the plastic potential. `stress.cc` `set_stress()` reads the same record
  and the elastic hardsoil record, evaluates the power-law moduli and chooses `E50` or `Eur` from the
  history pressure.
- `stress.cc` `set_stress()` copies the step-start values of the hardsoil plastic strain and stress
  into `hist_unknowns`, so `gamma_p` and the mobilized dilatancy angle do not change during the
  return. The optional initial `gamma_p` from
  [control_materi_plasti_hardsoil_gammap_initial](control_materi_plasti_hardsoil_gammap_initial.md)
  is stored in `element_intpnt_materi_plasti_hardsoil_gammap_initial` and added to `gamma_p`.
- `hardsoil_failure()` applies the wall reduction on a boundary element: `phi` and `c` are multiplied
  by the constant `2/3` for `qf` only; it does not read a factor from
  `group_materi_plasti_bounda_factor`, and the moduli `E50`/`Eur` keep the input `phi` and `c`.
- `hardsoil_flow_dir()` shares the flow between principal directions whose principal stresses are
  within `EPS_HS_EDGE = 1e-2` of an extreme value. This avoids a lopsided field near equal stresses;
  in a triaxial state the two equal lateral stresses share the flow.
- With `Eur > 2 E50` and `gamma_p = 0`, `f > 0` for every `q > 0`, so a deviatoric stress without
  hardening relaxes in one step. Use small time steps for monotonic loading paths.
- Validation inputs include `hardsoil_kappa_iterations1`, `hardsoil_gammap_epph1`,
  `hardsoil_asymptote1`, `hardsoil_failure_dilatancy1`, `hardsoil_failure_plane_strain1`,
  `hardsoil_failure_eur1`, `hardsoil_failure_psi_large1`, `hardsoil_true_triaxial1` and the
  relaxation cases `mhardsoil_plast` and `mhardsoil_gp0_off` in `validation-suite/`.

## Differences with the Professional version

- [Hardening-soil stiffness base](../DIVERGENCES-PROFESSIONAL.md) (`HARDSOIL-STIFF-BASE`): this
  program evaluates `E50` and `Eur` at the minor principal stress `sig3 + c cot(phi)`, as the model
  defines it. The reference Professional binary behaves as if the base were the axial stress `sig1`
  when `m > 0`; both agree for `m = 0`.
- [Hardening-soil switch in plastic loading](../DIVERGENCES-PROFESSIONAL.md)
  (`HARDSOIL-EUR-SWITCH-NOISE`): this program keeps `E50` on a point that is on its virgin loading
  path at the start of the step and switches to `Eur` only after `|p|` has dropped by more than 0.1 %
  below the history. The reference Professional binary takes `Eur` during loading steps, which makes
  its result vary irregularly with the step size.
- [Hardening-soil switch when the pressure stays at its maximum](../DIVERGENCES-PROFESSIONAL.md)
  (`HARDSOIL-SWITCH-ROUNDOFF`): the pressure comparison uses a relative tolerance of `1e-10`, so
  isochoric loading stays on `E50`. The reference Professional binary switches to `Eur` on round-off.
- [Hardening-soil strength beyond the tensile apex](../DIVERGENCES-PROFESSIONAL.md)
  (`HARDSOIL-TENSION`): when the base `-sig3 + c cot(phi)` is not positive, this program uses
  `E = Eref` and the hardening-soil law does not yield; add a tension cut-off for such states. The
  reference Professional binary yields erratically or diverges there.
- [Hardening-soil flow from a nearly isotropic start in 3D](../DIVERGENCES-PROFESSIONAL.md)
  (`C210-HARDSOIL-INTERMEDIATE`): the flow of the hardening surface is undefined at `q = 0`; this
  program uses a symmetric tie band, while the reference Professional binary regularises it
  differently and differs by about 1 % in the intermediate stress during the first plastic steps.

## See also

- [group_materi_elasti_hardsoil](group_materi_elasti_hardsoil.md)
- [materi_plasti_hardsoil_history](materi_plasti_hardsoil_history.md)
- [materi_strain_plasti_hardsoil](materi_strain_plasti_hardsoil.md)
- [control_materi_plasti_hardsoil_gammap_initial](control_materi_plasti_hardsoil_gammap_initial.md)
- [group_materi_plasti_bounda](group_materi_plasti_bounda.md)
- [group_materi_elasti_k0](group_materi_elasti_k0.md)

## History

Earlier versions used `materi_plasti_kappa` as the hardening variable and the von Mises invariant for
`q`, and did not apply the failure cap or the mobilized dilatancy angle. The current form reads the
hardening from `materi_strain_plasti_hardsoil`, uses the extreme principal stresses, caps `q` at the
Mohr-Coulomb failure value and follows the Rowe dilatancy with `psi`.
