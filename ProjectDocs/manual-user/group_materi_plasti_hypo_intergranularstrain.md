# group_materi_plasti_hypo_intergranularstrain

Intergranular strain parameters for the hypoplastic laws.

**Status:** complete

## Description

`group_materi_plasti_hypo_intergranularstrain` sets the small-strain intergranular strain parameters
for a hypoplastic element group. The record is an option of the hypoplastic laws, in particular
[group_materi_plasti_hypo_wolfersdorff](group_materi_plasti_hypo_wolfersdorff.md), the Niemunis visco
law [group_materi_plasti_hypo_niemunis_visco](group_materi_plasti_hypo_niemunis_visco.md) and the
Masin law [group_materi_plasti_hypo_masin](group_materi_plasti_hypo_masin.md). It adds a strain-like
state between the stress and the strain rate so that the stiffness increases below the intergranular
strain radius `R` and on a load reversal.

`group_materi_plasti_hypo_strain_intergranular` is the Professional spelling; `database.cc`
`db_number()` maps it to this canonical record. Both spellings take the same values.

The record has a variable length: five values are accepted and six are accepted. The first five are
used by the kernels: `R`, `m_R`, `m_T`, `beta_r` and `chi`. The optional sixth value `theta` is
accepted for input compatibility but has no separate slot; the intergranular stiffness uses `chi`
for the exponent of the `rho^theta` term as well.

## Syntax

```
group_materi_plasti_hypo_intergranularstrain index R m_R m_T beta_r chi [theta]
```

The record is a floating-point list after the integer element-group index with five or six values.
`db_records.cc` `db_records_initialize()` stores at most six values (`data_length` `6`,
`fixed_length` `0`). The initialization part must contain `materi_stress` and
`materi_strain_intergranular`.

## Parameters

| Parameter | Meaning | Accepted values |
|---|---|---|
| `index` | Integer element-group index. | integer |
| `R` | Radius of the intergranular strain surface, in strain units. | `R > 0` |
| `m_R` | Stiffness factor inside the surface and on a load reversal. | floating point |
| `m_T` | Stiffness factor on transverse loading. | floating point |
| `beta_r` | Exponent of the intergranular strain evolution. | floating point |
| `chi` | Exponent of the `rho` stiffness interpolation. | floating point |
| `theta` | Optional sixth value, accepted for compatibility. | floating point (not read by the kernels) |

Only `R > 0` is checked. A non-positive `R` stops with `Error: R in
GROUP_MATERI_PLASTI_HYPO_INTERGRANULARSTRAIN should be positive.` in `hypoplas.cc`
`hypoplasticity()`. Without the record the intergranular strain is not switched on; the other
parameters have no default values.

## Example

A von Wolffersdorff quad4 under an oedometric load with intergranular strain `R = 1e-4`,
`m_R = 5`, `m_T = 2`, `beta_r = 0.5`, `chi = 6` and `theta = 6`. Substepping is switched off so the
intergranular strain is integrated in one sub-increment, as the reference run; the target checks the
final vertical stress.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_strain_intergranular
materi_strain_total
materi_plasti_hypo_history
materi_stress
end_initia
materi_plasti_hypo_substepping -no
node 1 0. 0.
node 2 1. 0.
node 3 0. 1.
node 4 1. 1.
element 1 -quad4 1 2 3 4
geometry_line 0 0. 0. 0. 1. 1.e-5
geometry_line 1 0. 0. 1. 0. 1.e-5
geometry_line 2 0. 1. 1. 1. 1.e-5
geometry_line 3 1. 0. 1. 1. 1.e-5
force_edge_normal_geometry 0 -geometry_line 2
force_edge_normal 0 -200.
bounda_dof 0 -geometry_line 0 -velx
bounda_time 0 0.
bounda_dof 1 -geometry_line 3 -velx
bounda_time 1 0. -1. 0.01 -1. 0.010001 1. 0.012 1.
bounda_dof 2 -geometry_line 1 -vely
bounda_time 2 0.
bounda_dof 3 -geometry_line 2 -vely
bounda_time 3 0.
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_plasti_hypo_wolfersdorff 0
  33. 1000. 0.25 0.95 0.55 1.05 0.25 1.00
group_materi_plasti_hypo_intergranularstrain 0 1.e-4 5.0 2.0 0.50 6.0 6.0
post_point 1 0.05 0.05
control_reset_dof 1 -epixx
control_reset_value_constant 1 -0.0001
control_reset_dof 2 -hyhis0
control_reset_value_constant 2 0.645
control_reset_dof 3 -sigxx -sigyy -sigzz
control_reset_value_constant 3 -0.1
control_timestep 20 1.e-3 0.04
target_item 0 -node_dof 1 -sigyy
target_value 0 -8.358835318877e-02 1.e-6
target_item 1 -node_dof 1 -hyhis0
target_value 1 7.104447833193e-01 1.e-6
end_data
```

## Output

The intergranular strain is stored in the dof of `materi_strain_intergranular` (`epixx` to `epizz`).
With [materi_plasti_hypo_history](materi_plasti_hypo_history.md), the slot `hyhis7` receives
`rho = |delta| / R`, limited to `1` for the von Wolffersdorff law; the other post-processing slots
are described on [materi_plasti_hypo_history](materi_plasti_hypo_history.md).

## Notes

- `db_records.cc` `db_records_initialize()` defines the variable-length record with a maximum of six
  values and required class `GROUP_TYPE`. `check.cc` `check()` requires `materi_stress` and
  `materi_strain_intergranular`. `hypoplas.cc` `hypoplasticity()` reads the record and copies the
  first five values into its intergranular parameters; the sixth value is not copied.
- The von Wolffersdorff and low-angle kernels in `hypo.c` (`hypo_igs_step()`, `sigma_()`) use the
  parameters as described on
  [group_materi_plasti_hypo_wolfersdorff](group_materi_plasti_hypo_wolfersdorff.md). The Niemunis
  visco kernel uses them in `niemunis_visco_rate()` in `hypo.c`.
- For the Masin family, `masin_basic.c` `mb_rate_igs()` applies the intergranular stiffness to the
  basic five-parameter law when the record exists; for the clay route the separate record
  `group_materi_plasti_hypo_strain_intergranular_masin_clay` is used. Both are described on
  [group_materi_plasti_hypo_masin](group_materi_plasti_hypo_masin.md).
- The record also requires a hypoplastic material law and its history declaration: the
  von Wolffersdorff route needs at least four history variables (or
  [materi_plasti_hypo_history](materi_plasti_hypo_history.md)), the Masin routes need at least eight.
- The six-value form is used in the validation suite; the five-value form is accepted because `theta`
  has no dedicated slot. Tests include `hypo_step_doubling_masin_intergranular1`,
  `group_materi_plasti_hypo_masin_intergranular1`,
  `group_materi_plasti_hypo_niemunis_visco1` and the `hypo_wolff_igs_*` cases in
  `validation-suite/test-2026/`.
- The parameter `theta` is accepted without a separate effect. The stress path at a step much larger
  than `R` therefore depends on the time step as in the reference scheme; use steps not much larger
  than `R` when the small-strain stiffness matters.

## Differences with the Professional version

None known.

## See also

- [group_materi_plasti_hypo_wolfersdorff](group_materi_plasti_hypo_wolfersdorff.md)
- [group_materi_plasti_hypo_wolffersdorff_niemunis](group_materi_plasti_hypo_wolffersdorff_niemunis.md)
- [group_materi_plasti_hypo_niemunis_visco](group_materi_plasti_hypo_niemunis_visco.md)
- [group_materi_plasti_hypo_masin](group_materi_plasti_hypo_masin.md)
- [materi_plasti_hypo_history](materi_plasti_hypo_history.md)
- [materi_plasti_hypo_substepping](materi_plasti_hypo_substepping.md)

## History

The record was once documented with a separate 2014 corpus note about a strain-reversal difference.
That difference was reverted when the integration scheme was aligned with the reference binary; the
converged small-step case remains as a guard test.
