# group_materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils

Non-associated generalised Cam clay for bonded soils and soft rocks.

**Status:** complete

## Description

`group_materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils` adds the GNU implementation
of the Nova bonded-soil model to an element group. The model combines a Cam-clay stress memory with
a bond that can be destroyed by plastic strain, so it describes cemented soils and soft rocks that
lose strength as they yield. The surface and the plastic potential use the Lagioia, Puzrin and Potts
(1996) shape, each with its own parameters, which gives non-associated flow.

Stresses in the description are positive in compression. With the mean stress `p` and the
deviatoric stress `q = sqrt(3 J2)`, the model uses two history variables with stress dimension:
`p_s` is the stress memory of the unbonded soil and `p_m` is the bonding. The tensile strength is

```
p_t = k p_m
p*  = p + p_t
p_c = p_s + p_m + p_t
eta = q / p*
```

The yield surface and plastic potential are level sets of

```
ln(p* / p_c) + I(eta) = 0
I(eta) = integral from 0 to eta of e / Q(e) de
Q(e)   = (1 - mu) e^2 + mu (1 - alpha) M e + mu alpha M^2
```

The yield surface uses `(mu_f, alpha_f, M_f)` and the potential uses `(mu_g, alpha_g, M_g)`. The
plastic volumetric strain increment `deps_v^p` and the equivalent deviatoric plastic strain increment
`deps_s^p` evolve the history variables as

```
d p_s = rho_s p_s (deps_v^p + xi_s deps_s^p)
d p_m = -rho_m p_m (|deps_v^p| + xi_m deps_s^p)
```

Plastic compaction and shear harden the unbonded soil; plastic volume change and shear destroy the
bonding. Elasticity comes from the ordinary elastic records of the same group, for example
`group_materi_elasti_young` or
[group_materi_elasti_poisson](group_materi_elasti_poisson.md).

## Syntax

```
group_materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils index
  mu_f alpha_f M_f mu_g alpha_g M_g rho_s xi_s rho_m xi_m k
```

The record takes exactly eleven floating-point values after the integer element-group index.
The initialization part must contain `materi_stress`, `materi_strain_plasti` and
[materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history](materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history.md).
The history variables are `gencamhis0` (`p_s`, must start positive) and `gencamhis1` (`p_m`, must
start non-negative); set them with [control_reset_dof](control_reset_dof.md) or `node_dof`.

## Parameters

| Parameter | Meaning | Accepted values |
|---|---|---|
| `index` | Integer element-group index. | integer |
| `mu_f` | First shape parameter of the yield surface. | `mu_f > 0` |
| `alpha_f` | Second shape parameter of the yield surface. | `alpha_f >= 0` |
| `M_f` | Third shape parameter of the yield surface. | `M_f > 0` |
| `mu_g` | First shape parameter of the plastic potential. | `mu_g > 0` |
| `alpha_g` | Second shape parameter of the plastic potential. | `alpha_g >= 0` |
| `M_g` | Third shape parameter of the plastic potential. | `M_g > 0` |
| `rho_s` | Rate of hardening of `p_s` with plastic strain. | `rho_s >= 0` |
| `xi_s` | Weight of deviatoric plastic strain in the hardening of `p_s`. | floating point (not checked) |
| `rho_m` | Rate of debonding of `p_m` with plastic strain. | `rho_m >= 0` |
| `xi_m` | Weight of deviatoric plastic strain in the debonding of `p_m`. | floating point (not checked) |
| `k` | Ratio of tensile strength to bonding, `p_t = k p_m`. | `k >= 0` |

A length other than eleven or a value outside a checked range stops with `db_error()` for
`group_materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils` (message
`Error detected for data item ...`). The record has no default values.

## Example

One axisymmetric quad4 in isotropic compression with `E = 10000`, `poisson = 0.25`, initial
`p_s = 100`, `p_m = 50`, and parameters `mu_f 0.9`, `alpha_f 0.4`, `M_f 1.1`, `mu_g 0.9`,
`alpha_g 0.4`, `M_g 1.2`, `rho_s 10`, `xi_s 0`, `rho_m 5`, `xi_m 0`, `k 0.1`. The targets check the
hardened history values and the final stress after isotropic compression.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_strain_total
materi_strain_plasti
materi_stress
materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history
end_initia
node 1 0. 0.
node 2 1. 0.
node 3 0. 1.
node 4 1. 1.
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_axisymmetric 0 -yes
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 10000.
group_materi_elasti_poisson 0 0.25
group_materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils 0
  0.9 0.4 1.1  0.9 0.4 1.2  10. 0.  5. 0.  0.1
bounda_dof 0 -ra 1 3 -ra -velx
bounda_time 0 0. 0. 100. 0.
bounda_dof 1 -ra 2 4 -ra -velx
bounda_time 1 0. -0.2 100. -0.2
bounda_dof 2 -ra 1 2 -ra -vely
bounda_time 2 0. 0. 100. 0.
bounda_dof 3 -ra 3 4 -ra -vely
bounda_time 3 0. -0.2 100. -0.2
control_reset_dof 1 -sigxx -sigyy -sigzz
control_reset_value_constant 1 -100.
control_reset_dof 2 -gencamhis0
control_reset_value_constant 2 100.
control_reset_dof 3 -gencamhis1
control_reset_value_constant 3 50.
control_timestep 20 0.001 0.1
target_item 0 -node_dof 1 -gencamhis0
target_value 0 157.465183176 1.e-5
target_item 1 -node_dof 1 -gencamhis1
target_value 1 39.8453579793 1.e-5
target_item 2 -node_dof 1 -sigxx
target_value 2 -197.310540905 1.e-5
end_data
```

## Output

The two history variables are `gencamhis0` (`p_s`) and `gencamhis1` (`p_m`). The plastic strain is
stored in `materi_strain_plasti`; the optional record
`materi_strain_plasti_generalised_non_associate_cam_clay_for_bonded_soils` stores the plastic strain
of this model in its own dofs, see
[materi_strain_plasti_generalised_non_associate_cam_clay_for_bonded_soils](materi_strain_plasti_generalised_non_associate_cam_clay_for_bonded_soils.md).

## Notes

- `db_records.cc` `db_records_initialize()` defines eleven `DOUBLE_PRECISION` values with required
  class `GROUP_TYPE`. `plasti.cc` `plasti_rule()` reads them in the order shown, checks the length
  and the parameter ranges, and updates `new_hisv[0]` and `new_hisv[1]` from the plastic strain
  increment. The surface and potential are evaluated by `gencam_yield()`, `gencam_potential()`,
  `gencam_integral()` and `gencam_eta_of_x()` in the same file.
- `check.cc` `check()` requires `materi_stress`, `materi_strain_plasti` and the history
  initialization. Without the history initialization `plasti_rule()` stops with
  `Error: group_materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils needs initia
  'materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history'.` A non-positive
  `gencamhis0` or a negative `gencamhis1` stops with the message naming both initial values.
- `input.cc` `input()` registers the history dofs `gencamhis0` and `gencamhis1`; this history
  initialization cannot be combined with `materi_history_variables` or another
  `materi_plasti_*_history` record.
- The return mapping uses the flow direction of the elastic trial stress, so the flow rule is met to
  first order in the step. With a constant-volume shear test and `M_g = 1.2`, the stress ratio at the
  critical state was `1.125`, `1.186` and `1.195` for strain steps of `5e-4`, `1e-4` and `5e-5`; use
  small steps when the critical state matters.
- Under isotropic tension the element yields at `p = -p_t` with dilatant plastic flow, which softens
  both `p_s` and `p_m`.
- The literature basis is R. Nova, "Elastoplastic models for soils and soft rocks", 16th ICSMGE
  (2005), and M. Arroyo, R. Castellanza and R. Nova, "Compaction bands and oedometric testing in
  cemented soils", Soils and Foundations 45(2) (2005).
- Validation inputs in `validation-suite/test-2026/`: `materi_plasti_gencam_bonded_iso1`,
  `materi_plasti_gencam_bonded_tension1`, `materi_plasti_gencam_bonded_shear1`,
  `materi_plasti_gencam_bonded_drained1`, `materi_plasti_gencam_bonded_oedometer1` and the error
  cases `materi_plasti_gencam_bonded_error1` to `_error5`.
- Not implemented: separate compression and extension slopes `M_c` and `M_e` (a 13-value form) and
  the four-parameter hyperelasticity of Borja, Tamagnini and Amorosi (1997) used in the published
  parameter sets of Arroyo et al.

## Differences with the Professional version

- [Bonded-soil generalised Cam clay definition](../DIVERGENCES-PROFESSIONAL.md)
  (`GENCAM-BONDED-DEFINITION`): the reference Professional binary registers the three names but
  documents no parameter list and stopped on every one-element input tried in the probes. The
  eleven-value record, the surfaces and the hardening laws above are a GNU definition from the
  literature, not a convergence with the Professional.

## See also

- [materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history](materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history.md)
- [materi_strain_plasti_generalised_non_associate_cam_clay_for_bonded_soils](materi_strain_plasti_generalised_non_associate_cam_clay_for_bonded_soils.md)
- [group_materi_elasti_poisson](group_materi_elasti_poisson.md)
- [group_materi_elasti_young_power](group_materi_elasti_young_power.md)
- [control_reset_dof](control_reset_dof.md)

## History

The GNU definition from the bonded-soil literature was adopted in November 2026 under the owner
decision recorded for the model; the record and its history initialization follow that definition.
