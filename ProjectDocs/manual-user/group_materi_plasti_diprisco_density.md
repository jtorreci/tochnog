# group_materi_plasti_diprisco_density

di Prisco plasticity with parameters interpolated between a loose and a dense soil state.

**Status:** complete

## Description

`group_materi_plasti_diprisco_density` is the di Prisco plasticity law with two parameter sets, one
for a loose soil and one for a dense soil. The ten parameters of the law are interpolated linearly
with the current void ratio `e`:

```
w = (el - e) / (el - ed)          clamped to [0, 1]
value = (1 - w) * value_loose + w * value_dense
```

A void ratio `e >= el` therefore uses the loose set and `e <= ed` the dense set. The void ratio is
history variable 12 (dof name `dipriscohis11`). It is read at the start of the step and evolves
with the incremental total strain of the step:

```
e_new = e + (1 + e) * trace(inc_ept)
```

The law behaves as `group_materi_plasti_diprisco` with the interpolated parameter set.

## Syntax

```
group_materi_plasti_diprisco_density index gl bfl bpl cpl tpl tcl tel xcl xel bf0l
                                          gd bfd bpd cpd tpd tcd ted xcd xed bf0d el ed
```

The record has 22 floating-point values after the element-group index. The initialization part
must contain `materi_stress`, `materi_strain_plasti` and a history
declaration with at least 12 variables (`materi_plasti_diprisco_history 12` or
`materi_history_variables 12`). The initial state is given with `control_reset_dof`: the history
tensor and the two parameters of the law, an initial compressive stress, and the current void ratio
in variable 12.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| first ten values | Loose soil di Prisco data: `gamma`, `beta_hat_f`, `bp`, `cp`, `tp`, `theta_hat_c`, `theta_hat_e`, `xi_c`, `xi_e`, `beta_f0`. `bp` must be positive. |
| next ten values | Dense soil di Prisco data, in the same order. |
| `el` | Void ratio of the loose soil. |
| `ed` | Void ratio of the dense soil; `el` must be larger than `ed`. |

The record has 22 floating-point values and no default values.

## Example

A single axisymmetric quad4 in an isochoric triaxial compression with the Lade elasticity, initial
stress `-100`, the loose parameters `3.62 0.5 0.0049 18. 10. 0.253 0.1184 -0.2585 -0.1178 1.1` and
the dense parameters `4.5 0.6 0.004 25. 12. 0.3 0.15 -0.3 -0.15 1.2` with `el = 0.9`, `ed = 0.6`.
The current void ratio is `0.75`, halfway between the two, so `w = 0.5` and the law runs with the
average of the two parameter sets. The targets check `sigxx`, `sigyy` and the unchanged
`dipriscohis11 = 0.75` at the top node.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_strain_total
materi_strain_plasti
materi_stress
materi_plasti_diprisco_history 12
end_initia
node 1  0. 0.
node 2  1. 0.
node 3  0. 1.
node 4  1. 1.
element 1  -quad4 1 2 3 4
group_type                   0  -materi
group_axisymmetric           0  -yes
group_materi_memory          0  -total_linear
group_materi_elasti_lade     0  1028. 0.25 0.28
group_materi_plasti_diprisco_density 0 3.62 0.5 0.0049 18. 10. 0.253 0.1184 -0.2585 -0.1178 1.1 4.5 0.6 0.004 25. 12. 0.3 0.15 -0.3 -0.15 1.2 0.9 0.6
bounda_dof 0  -ra 1 3 -ra -velx
bounda_time    0  0. 0. 100. 0.
bounda_dof 1  -ra 1 2 -ra -vely
bounda_time    1  0. 0. 100. 0.
bounda_dof 2  -ra 3 4 -ra -vely
bounda_time    2  0. -1. 100. -1.
bounda_dof 3  -ra 2 4 -ra -velx
bounda_time    3  0. +0.5 100. +0.5
control_reset_dof               1  -sigxx -sigyy -sigzz
control_reset_value_constant    1  -100.
control_reset_dof               2  -dipriscohis0 -dipriscohis4 -dipriscohis8
control_reset_value_constant    2  0.57735
control_reset_dof               3  -dipriscohis9
control_reset_value_constant    3  0.0001
control_reset_dof               4  -dipriscohis10
control_reset_value_constant    4  -173.205
control_reset_dof               5  -dipriscohis11
control_reset_value_constant    5  0.75
control_timestep               20  0.00001 0.004
control_timestep_iterations    20  3
target_item 0 -node_dof 4 -sigxx
target_value 0 -24.2821662 1.e-6
target_item 1 -node_dof 4 -sigyy
target_value 1 -65.2947699 1.e-6
target_item 2 -node_dof 4 -dipriscohis11
target_value 2 0.75 1.e-6
end_data
```

## Notes

- `db_records.cc` `db_records_initialize()` defines the 22-value floating-point record;
  `check.cc` `check()` requires `materi_stress`, `materi_strain_plasti` and one of
  `materi_history_variables` or `materi_plasti_diprisco_history`.
- `plasti.cc` `plasti_rule()` reads the record and stops the run with
  `Error in group_materi_plasti_diprisco_density. The el should be larger than the ed.` when
  `el <= ed`, and with
  `Error: group_materi_plasti_diprisco_density needs materi_plasti_diprisco_history 12.` when fewer
  than 12 history variables are declared. It then interpolates the ten parameters and writes the
  new void ratio into history variable 12.
- The history tensor `dipriscohis0` to `dipriscohis8` must be initialized; a zero tensor stops with
  `Error, illegal history variables for GROUP_MATERI_PLASTI_DIPRISCO`. The two other parameters of
  the law are `dipriscohis9` (beta) and `dipriscohis10` (`-rc`).
- The record `group_materi_plasti_diprisco_rt` adds the tension parameter `rt` of the law.
- `control_reset_dof` sets the initial history values; see
  [materi_plasti_diprisco_history](materi_plasti_diprisco_history.md) for the dof names and
  [control_reset_dof](control_reset_dof.md) for the reset mechanism.

## Differences with the Professional version

- [Interpolation of the loose and dense parameter sets](../DIVERGENCES-PROFESSIONAL.md): this
  program follows the manual and interpolates the ten parameters with the current void ratio of
  history variable 12. The reference Professional binary uses the first (loose) set only, whatever
  the void ratio is, and stores history variable 12 unchanged.
- [Meaning of history variable 12](../DIVERGENCES-PROFESSIONAL.md): the manual calls variable 12 the
  relative density, but requires `el > ed`, so `el` and `ed` are void ratios. This program reads
  variable 12 as the current void ratio.

## See also

- [materi_plasti_diprisco_history](materi_plasti_diprisco_history.md)
- [control_reset_dof](control_reset_dof.md)
- [group_materi_elasti_lade](group_materi_elasti_lade.md)
