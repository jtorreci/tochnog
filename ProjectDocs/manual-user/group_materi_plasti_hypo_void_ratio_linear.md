# group_materi_plasti_hypo_void_ratio_linear

Selects the linear or the exact update of the void ratio in the hypoplastic laws.

**Status:** complete

## Description

`group_materi_plasti_hypo_void_ratio_linear` controls how the void ratio `e` follows the
deformation in the hypoplasticity laws. With the default `-yes` the update is linear in the
trace of the strain increment:

```
e_new = e_old + (1 + e_old) (d_eps_xx + d_eps_yy + d_eps_zz)
```

With `-no` the update uses the determinant of `I + d_eps`:

```
e_new = (1 + e_old) det(I + d_eps) - 1
```

The linear form is the usual calibration assumption of the hypoplastic models and is the
default. Use `-no` when the volumetric strain of a step is large enough that the trace
approximation should be replaced by the determinant.

`hypoplas.cc` `hypoplasticity()` reads the record with `db_get_if_exists()` and stores its
effect in the thread-local `hypo_void_ratio_exact`; `hypo.c` `sigma_()` applies the update.
The Masin kernels that are called directly, without `hypo_()`, update the void ratio in their
own code and do not read this record.

## Syntax

```
group_materi_plasti_hypo_void_ratio_linear index -yes|-no
```

The record is an integer switch after the integer element-group index.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `-yes` | Linear void ratio update from the trace of the strain increment; default. |
| `-no` | Exact void ratio update from the determinant of `I + d_eps`. |

The record has no floating-point values and no other options. Without the record the default
is `-yes`.

## Example

One quad4 in biaxial compression with the von Wolffersdorff law and the exact update `-no`.
The targets check the final vertical stress and the void ratio `hyhis0` at the post point.
With the default `-yes` the same run ends at `sigyy = -862.929` and `hyhis0 = 0.598063`.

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
group_materi_plasti_hypo_void_ratio_linear 0 -no
post_point 1 0.05 0.05
control_reset_dof 1 -sigxx -sigyy -sigzz
control_reset_value_constant 1 -200.
control_reset_dof 2 -hyhis0
control_reset_value_constant 2 0.6
control_timestep 20 0.001 0.04
target_item 0 -post_point_dof 1 -sigyy
target_value 0 -863.015 1.e-3
target_item 1 -post_point_dof 1 -hyhis0
target_value 1 0.598004 1.e-6
end_data
```

## Output

The updated void ratio is the first history slot: `hyhis0` with `materi_plasti_hypo_history`,
or `hisv0` with `materi_history_variables`.

## Notes

- `db_records.cc` `db_records_initialize()` defines the record as one integer value of class
  `MATERI` that requires `GROUP_TYPE`. `hypoplas.cc` `hypoplasticity()` reads it and sets
  `hypo_void_ratio_exact` to true when the switch is `-no`.
- `hypo.c` `sigma_()` computes the new void ratio from the void ratio at the start of the time
  step and the strain increment of the step (in the default step-doubling scheme the same for
  every substep). The clamp of
  [group_materi_plasti_hypo_minimum_void_ratio](group_materi_plasti_hypo_minimum_void_ratio.md)
  is applied after the update.
- With [materi_plasti_hypo_substepping_order](materi_plasti_hypo_substepping_order.md)
  `-second`, when step doubling is active and the intergranular-strain ISA extension is not,
  the kernel uses `e = (1 + e_old) exp(tr(d_eps)) - 1` for each substep and this record has no
  effect.
- The switch applies to every law integrated through `hypo_()`: the von Wolffersdorff and
  low-angle laws, the Niemunis viscoplastic law and the Masin routes that run through
  `hypo_()`. The Masin kernels called directly, without `hypo_()`, keep their own void ratio
  update and do not read this record.
- Validation inputs: `group_materi_plasti_hypo_void_ratio_linear1.dat` and
  `group_materi_plasti_hypo_void_ratio_linear2.dat` in `validation-suite/test-2026/`.

## Differences with the Professional version

None known.

## See also

- [group_materi_plasti_hypo_wolfersdorff](group_materi_plasti_hypo_wolfersdorff.md)
- [group_materi_plasti_hypo_minimum_void_ratio](group_materi_plasti_hypo_minimum_void_ratio.md)
- [group_materi_plasti_hypo_wolffersdorff_niemunis](group_materi_plasti_hypo_wolffersdorff_niemunis.md)
- [materi_plasti_hypo_substepping_order](materi_plasti_hypo_substepping_order.md)

## History

The record was previously an alias of the pressure dependent void ratio correction; it is now
an independent switch on the void ratio update.
