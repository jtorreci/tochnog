# group_materi_plasti_hypo_wolfersdorff

Hypoplasticity of von Wolffersdorff for granular materials with eight parameters.

**Status:** complete

## Description

`group_materi_plasti_hypo_wolfersdorff` selects the von Wolffersdorff hypoplastic law for
sands and gravels. It is a rate-type model: the stress rate follows from the current stress,
the void ratio and the strain rate through one nonlinear tensorial relation, with no yield
surface. The state of an integration point is the stress tensor and the void ratio.

The record name is written with one `f` in `wolfersdorff`. The spelling
`group_materi_plasti_hypo_wolffersdorff` with two `f`s is accepted as an alias in
`database.cc` `db_number()`.

The low-angle variant `group_materi_plasti_hypo_lowangles` uses the same kernel with the two
extra values `rval powxi`; the Niemunis extension is
[group_materi_plasti_hypo_wolffersdorff_niemunis](group_materi_plasti_hypo_wolffersdorff_niemunis.md).
The optional records `group_materi_plasti_hypo_cohesion`,
`group_materi_plasti_hypo_pressuredependentvoidratio`,
[group_materi_plasti_hypo_intergranularstrain](group_materi_plasti_hypo_intergranularstrain.md),
[group_materi_plasti_hypo_minimum_void_ratio](group_materi_plasti_hypo_minimum_void_ratio.md),
[group_materi_plasti_hypo_strain_isa](group_materi_plasti_hypo_strain_isa.md) and
[group_materi_plasti_hypo_void_ratio_linear](group_materi_plasti_hypo_void_ratio_linear.md)
add terms to the base law.

## Syntax

```
group_materi_plasti_hypo_wolfersdorff index phi_c h_s n e_c0 e_d0 e_i0 alpha beta
```

The record has eight floating-point values after the integer element-group index. The
initialization part must contain `materi_stress` and a history declaration: either
`materi_history_variables n` with `n >= 4`, or `materi_plasti_hypo_history`, which declares
eight history slots (`hyhis0` to `hyhis7`) without a number. A velocity formulation is needed;
the hypoplastic laws are not available in a total formulation and stop with
`Error: hypoplasticity not available for this group_materi_memory.`

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `phi_c` | Critical state friction angle in degrees; enters the kernel as `sin(phi_c)`. |
| `h_s` | Granular hardness, in the stress units of the input. |
| `n` | Exponent of the pressure dependence. |
| `e_c0` | Critical void ratio at zero pressure (the fourth value). |
| `e_d0` | Minimum void ratio at zero pressure (the fifth value). |
| `e_i0` | Maximum void ratio at zero pressure. |
| `alpha` | Pyknotropic exponent: `f_d = ((e - e_d)/(e_c - e_d))^alpha`. |
| `beta` | Barotropic exponent: `f_e = (e_c/e)^beta`. |

The fourth value is the critical void ratio `e_c0` and the fifth value is the minimum void
ratio `e_d0`. The kernel stops on an invalid state, for example a void ratio at or below zero,
a zero `e_c - e_d`, or a negative void ratio in the pressure-dependent initialization.

## Example

One quad4 in biaxial compression with the parameters of the Karlsruhe sand case, `-200` kPa
lateral stress, initial void ratio `0.6` and history declared with `materi_history_variables 4`.
The targets check `sigyy` and the void ratio `hisv0` at the post point.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_total
materi_history_variables 4
end_initia
node 1 0. 0.
node 2 1. 0.
node 3 0. 1.
node 4 1. 1.
element 1 -quad4 1 2 3 4
geometry_line 0 0. 0. 0. 1. 1.e-5
geometry_line 1 0. 0. 1. 0. 1.e-5
geometry_line 2 0. 1. 1. 1. 1.e-5
geometry_line 3 1. 0. 1. 1. 1.e-5
force_edge_normal_geometry 0 -geometry_line 3
force_edge_normal 0 -200.
bounda_dof 0 -geometry_line 0 -velx
bounda_time 0 0. 0. 1.e10 0.
bounda_dof 1 -geometry_line 1 -vely
bounda_time 1 0. 0. 1.e10 0.
bounda_dof 2 -geometry_line 2 -vely
bounda_time 2 0. -1. 1.e10 -1.
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_plasti_hypo_wolfersdorff 0 30. 5800.e3 0.28 0.84 0.53 1.00 0.13 1.05
post_point 1 0.05 0.05
control_reset_dof 1 -sigxx -sigyy -sigzz
control_reset_value_constant 1 -200.
control_reset_dof 2 -hisv0
control_reset_value_constant 2 0.6
control_timestep 20 0.001 0.04
target_item 0 -post_point_dof 1 -sigyy
target_value 0 -862.929 1.e-3
target_item 1 -post_point_dof 1 -hisv0
target_value 1 0.598063 1.e-6
end_data
```

## Output

The void ratio is updated in the first history slot, `hyhis0` with `materi_plasti_hypo_history`
or `hisv0` with `materi_history_variables 4`. With `materi_plasti_hypo_history` the kernel also
fills the post-processing slots `hyhis1` substep, `hyhis2` mobilized friction angle in degrees,
`hyhis3` tangent size `sqrt(Mijkl Mijkl)`, `hyhis6` density index `(ec - e)/(ec - ed)` and,
with intergranular strain, `hyhis7` the intergranular ratio `rho`. These slots are not read
back.

## Notes

- `db_records.cc` `db_records_initialize()` defines the record as eight `DOUBLE_PRECISION`
  values of class `MATERI` that require `GROUP_TYPE`; the low-angle variant has ten values.
  `check.cc` `check()` requires `materi_stress` and at least one history declaration.
- `hypoplas.cc` `hypoplasticity()` selects the kernel route and reads the eight values with
  `db_get_check()`. The constitutive evaluation is in `hypo.c` `sigma_()`; `hypo.c` `hypo_()`
  is the entry point. The void ratio is updated by the trace or determinant rule controlled by
  [group_materi_plasti_hypo_void_ratio_linear](group_materi_plasti_hypo_void_ratio_linear.md),
  which defaults to the linear form.
- Intergranular strain uses the initialization record `materi_strain_intergranular` and the
  record [group_materi_plasti_hypo_intergranularstrain](group_materi_plasti_hypo_intergranularstrain.md).
  Substepping follows the step-doubling scheme and can be switched with
  [materi_plasti_hypo_substepping](materi_plasti_hypo_substepping.md).
- `hypo.c` is a pure-C port of the original Fortran hypoplasticity kernel.
- Validation inputs: `hypo1.dat` (von Wolffersdorff), `hypo2.dat`, `hypo3.dat` and `hypo4.dat`
  (with intergranular strain) in `validation-suite/test-2014/`.

## Differences with the Professional version

- [Linear calculation using the von Wolffersdorff parameters](../DIVERGENCES-PROFESSIONAL.md):
  with `linear_calculation_apply -yes`, this program uses `h_s` (the second value) as Young's
  modulus and `poisson = 0.2`, as the manual states; the reference Professional binary takes
  the first value.

## See also

- [group_materi_plasti_hypo_void_ratio_linear](group_materi_plasti_hypo_void_ratio_linear.md)
- [group_materi_plasti_hypo_minimum_void_ratio](group_materi_plasti_hypo_minimum_void_ratio.md)
- [group_materi_plasti_hypo_wolffersdorff_niemunis](group_materi_plasti_hypo_wolffersdorff_niemunis.md)
- [group_materi_plasti_hypo_intergranularstrain](group_materi_plasti_hypo_intergranularstrain.md)
- [group_materi_plasti_hypo_masin](group_materi_plasti_hypo_masin.md)
- [materi_plasti_hypo_history](materi_plasti_hypo_history.md)
