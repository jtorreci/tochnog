# group_materi_plasti_hypo_wolffersdorff_niemunis

Niemunis extension of the von Wolffersdorff hypoplastic law for shear stiffness and void ratio
consistency.

**Status:** complete

## Description

`group_materi_plasti_hypo_wolffersdorff_niemunis` adds two modifications to the von
Wolffersdorff hypoplastic law:

- The linear stiffness receives a deviatoric term `b2 (I - 1/3 1 1)` with `b2` chosen so that
  the hydrostatic response has the Poisson ratio `nu`. The flow rule is kept, so the nonlinear
  part follows the modified stiffness.
- The density factor `f_d` is made consistent with the lower void ratio bound `e_d` with a
  smoothing exponent `z`.

The record belongs to the element group. It is read in `hypoplas.cc` `hypoplasticity()` into
the thread-local values `hypo_niemunis_on`, `hypo_niemunis_nu` and `hypo_niemunis_z`, and
`hypo.c` `sigma_()` applies it only on the von Wolffersdorff route (`ihypotype == 0`). It has
no effect with the low-angle variant or with the Masin laws.

`nu` must satisfy `-1 < nu < 0.5`. An out-of-range value stops the run with
`Error: nu in group_materi_plasti_hypo_wolffersdorff_niemunis should be larger than -1 and smaller than 0.5.`

## Syntax

```
group_materi_plasti_hypo_wolffersdorff_niemunis index nu z
```

The record has two floating-point values after the integer element-group index and must be
combined with [group_materi_plasti_hypo_wolfersdorff](group_materi_plasti_hypo_wolfersdorff.md).
The initialization requirements are those of the base law: `materi_stress` and a history
declaration (`materi_history_variables n` with `n >= 4`, or `materi_plasti_hypo_history`).

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `nu` | Poisson ratio at the hydrostatic axis; must be larger than `-1` and smaller than `0.5`. Typical values are `0.2` and `0.3`. |
| `z` | Smoothing exponent of the `f_d` interpolation; typical value `5`. |

## Example

One quad4 in biaxial compression with the von Wolffersdorff parameters and the Niemunis
extension with `nu = 0.2` and `z = 5`. The targets check the final vertical stress and the void
ratio `hyhis0` at the post point.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_total
materi_plasti_hypo_history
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
group_materi_plasti_hypo_wolffersdorff_niemunis 0 0.2 5.
post_point 1 0.05 0.05
control_reset_dof 1 -sigxx -sigyy -sigzz
control_reset_value_constant 1 -200.
control_reset_dof 2 -hyhis0
control_reset_value_constant 2 0.6
control_timestep 20 0.001 0.04
target_item 0 -post_point_dof 1 -sigyy
target_value 0 -835.385 1.e-3
target_item 1 -post_point_dof 1 -hyhis0
target_value 1 0.604051 1.e-6
end_data
```

## Output

The stress and the void ratio history slots are those of the base law; the void ratio is
`hyhis0` with `materi_plasti_hypo_history` or `hisv0` with `materi_history_variables 4`.

## Notes

- `db_records.cc` `db_records_initialize()` defines the record as two `DOUBLE_PRECISION` values
  of class `MATERI` that require `GROUP_TYPE`. `check.cc` `check()` requires `materi_stress`
  and at least one of `materi_history_variables` and `materi_plasti_hypo_history`.
- `hypoplas.cc` `hypoplasticity()` reads both values with `db_get_if_exists()` and checks the
  range of `nu` before calling the kernel. `hypo.c` `sigma_()` adds the `b2` term to the linear
  stiffness and to the nonlinear part, and interpolates `f_d` with `z`.
- The extension acts only on the von Wolffersdorff local law (`ihypotype == 0`); the low-angle
  route and the Masin laws ignore it.
- Validation inputs: `group_materi_plasti_hypo_wolffersdorff_niemunis1.dat` to
  `group_materi_plasti_hypo_wolffersdorff_niemunis3.dat` and
  `group_materi_plasti_hypo_wolffersdorff_niemunis_error1.dat` in
  `validation-suite/test-2026/`.

## Differences with the Professional version

- [Out-of-range Poisson ratio in the Niemunis extension](../DIVERGENCES-PROFESSIONAL.md): this
  program stops with an error when `nu` is `0.5` or larger (or `-1` or smaller); the reference
  Professional binary runs and diverges (for example `sigyy` about `-5.5e19` and a PARDISO
  error).

## See also

- [group_materi_plasti_hypo_wolfersdorff](group_materi_plasti_hypo_wolfersdorff.md)
- [group_materi_plasti_hypo_void_ratio_linear](group_materi_plasti_hypo_void_ratio_linear.md)
- [group_materi_plasti_hypo_minimum_void_ratio](group_materi_plasti_hypo_minimum_void_ratio.md)
- [materi_plasti_hypo_history](materi_plasti_hypo_history.md)
