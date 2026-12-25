# group_materi_plasti_hypo_niemunis_visco

Niemunis visco-hypoplasticity with intergranular strain, and its initial OCR records.

**Status:** complete

## Description

`group_materi_plasti_hypo_niemunis_visco` selects the Niemunis (2003) visco-hypoplastic model with
intergranular strains. It describes time-dependent soil behaviour such as creep, relaxation and rate
dependence, mainly for clays. The stress rate is the sum of a hypoplastic rate with the
intergranular stiffness and a viscous strain rate:

```
dT = M : D - L : Dvis
L  = fb [ F^2 I + a^2 That That + b2 (I - 1/3 1 1) ]
fb = -tr(T) / ((1 + a^2/3) kappa)
Dvis = Dr mhat (1/OCR)^(1/Iv)
OCR  = pe / pe+
pe   = pe0 ((1 + ee0) / (1 + e))^(1/lambda)
```

`That = T / tr(T)`, `F` is the Lode-dependent von Wolffersdorff factor and
`a = sqrt(3) (3 - sin(phi)) / (2 sqrt(2) sin(phi))`. The shear term uses
`b2 = (1 + a^2/3)(1 - 2 nu)/(1 + nu) - 1`; a negative `b2` is rejected. `pe+` is the Rendulic cap
invariant with flattening factor `betaR` and `eta = q/(M p)`, where `M = 6 F sin(phi)/(3 - sin(phi))`.
The void ratio follows the volumetric strain and is stored in the first history slot (`hyhis0`).

The intergranular stiffness uses the record
[group_materi_plasti_hypo_intergranularstrain](group_materi_plasti_hypo_intergranularstrain.md) with
`R`, `m_R`, `m_T`, `beta_r` and `chi`; the optional sixth value has no separate effect.

The companion records are `group_materi_plasti_hypo_niemunis_visco_ocr`, which gives an initial
overconsolidation ratio, and `control_materi_plasti_hypo_niemunis_visco_ocr_apply`, which switches
the OCR initialization on for a control index. The OCR record is applied once in the first time step
of a control index with `-yes`, using `pe = OCR pe+` of the current stress and

```
e0 = (1 + ee0) (pe / pe0)^(-lambda) - 1
```

## Syntax

```
group_materi_plasti_hypo_niemunis_visco index phi nu Dr Iv ee0 pe0 lambda betaR kappa

group_materi_plasti_hypo_niemunis_visco_ocr index OCR
control_materi_plasti_hypo_niemunis_visco_ocr_apply index -yes|-no
```

The main record has nine floating-point values after the integer element-group index. The OCR record
has one floating-point value. The control record is an integer indexed by the control step; its
default is `-no`. The initialization part must contain `materi_stress`, `materi_strain_intergranular`
and a history declaration (`materi_plasti_hypo_history` or `materi_history_variables` with at least
four variables; `materi_plasti_hypo_history` gives the eight named slots).

## Parameters

| Parameter | Meaning | Accepted values |
|---|---|---|
| `index` | Integer element-group index. | integer |
| `phi` | Critical friction angle in degrees. | `0 < phi < 90` |
| `nu` | Poisson ratio of the shear stiffness term `b2`. | `nu > -1` and `b2 >= 0` |
| `Dr` | Reference creep rate. | `Dr >= 0` |
| `Iv` | Viscosity index. | `Iv > 0` |
| `ee0` | Void ratio of a reference point on the isotache. | floating point (not checked) |
| `pe0` | Pressure of the reference point on the isotache. | `pe0 > 0` |
| `lambda` | Compression index in `ln(1+e)` versus `ln(p)`. | `lambda > 0` |
| `betaR` | Flattening factor of the Rendulic cap. | `betaR > 0` |
| `kappa` | Swelling index in `ln(1+e)` versus `ln(p)`. | `kappa > 0` |
| `OCR` | Initial overconsolidation ratio in the `_ocr` record. | `OCR > 0` when applied |
| `-yes` / `-no` | Per-control switch of the OCR initialization. | default `-no` |

A value outside the checked ranges stops with `db_error()` for
`group_materi_plasti_hypo_niemunis_visco`. A negative `b2` stops with `Error: phi and nu in
group_materi_plasti_hypo_niemunis_visco give a negative b2 =
(1+a^2/3)(1-2nu)/(1+nu)-1.` Without `materi_strain_intergranular` the check stops with
`materi_strain_intergranular should be initialized.` A non-positive OCR stops with `db_error()` for
the OCR record.

## Example

A 2D quad4 with all four edges fixed in a relaxation test. The material has `phi = 30` degrees,
`nu = 0.2`, `Dr = 100`, `Iv = 0.05`, `ee0 = 1.5`, `pe0 = 0.1`, `lambda = 0.1`, `betaR = 0.95` and
`kappa = 0.02`, intergranular strain `R = 1e-4`, initial void ratio `1.48` and isotropic stress
`-0.1`. The target checks the relaxed `sigxx`.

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
node 1 0. 0.
node 2 1. 0.
node 3 0. 1.
node 4 1. 1.
element 1 -quad4 1 2 3 4
geometry_line 0 0. 0. 0. 1. 1.e-5
geometry_line 1 0. 0. 1. 0. 1.e-5
geometry_line 2 0. 1. 1. 1. 1.e-5
geometry_line 3 1. 0. 1. 1. 1.e-5
bounda_dof 0 -geometry_line 0 -velx
bounda_time 0 0.
bounda_dof 1 -geometry_line 3 -velx
bounda_time 1 0.
bounda_dof 2 -geometry_line 1 -vely
bounda_time 2 0.
bounda_dof 3 -geometry_line 2 -vely
bounda_time 3 0.
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_plasti_hypo_intergranularstrain 0 1.e-4 5.0 2.0 0.50 6.0 6.0
group_materi_plasti_hypo_niemunis_visco 0
  30.0 0.2 100. 0.05 1.5 0.1 0.1 0.95 0.02
post_point 1 0.5 0.5
control_reset_dof 1 -epixx -epiyy -epizz
control_reset_value_constant 1 -5.77e-5
control_reset_dof 2 -hyhis0
control_reset_value_constant 2 1.48
control_reset_dof 3 -sigxx -sigyy -sigzz
control_reset_value_constant 3 -0.1
control_timestep 20 1.e-6 1.e-3
target_item 0 -post_point_dof 1 -sigxx
target_value 0 -0.0836217511 1.e-8
target_item 1 -post_point_dof 1 -hyhis0
target_value 1 1.48 1.e-10
end_data
```

## Output

With `materi_plasti_hypo_history` the history slots are `hyhis0` void ratio, `hyhis1` substep size,
`hyhis2` mobilized friction angle, `hyhis3` size of the stiffness `M`, `hyhis4` unused structure
slot, `hyhis5` OCR, `hyhis6` density index and `hyhis7` intergranular `rho` (limited to 1 for this
route by the post-processing code). `hyhis3` is the size `sqrt(M :: M)` of the stiffness written with
the unsymmetrised identity `delta_ik delta_jl`, matching the reference binary; it is an output
measure only and does not change the stress update, which uses `M : D`.

## Notes

- `db_records.cc` `db_records_initialize()` defines the nine-value main record, the one-value OCR
  record and the integer control record. `check.cc` `check()` requires `materi_stress`, a history
  declaration and `materi_strain_intergranular`. `hypoplas.cc` `hypoplasticity()` checks the
  parameter ranges and the sign of `b2`, selects this law, and passes the values to `hypo.c`
  `niemunis_visco_rate()`.
- `hypo.c` `niemunis_visco_shape()` computes the normalized stress, the Lode factor `F`, `M`,
  `eta` and `pe+`; `niemunis_visco_peplus()` is called by `hypoplasticity()` for the OCR
  initialization. `niemunis_visco_rate()` updates the stress, the tangent, the OCR and the stiffness
  size.
- The OCR initialization is in `hypoplas.cc` `hypoplasticity()`: when `step_first_of_control` is
  true and the control switch at the current control index is `-yes`, it reads the group OCR record,
  checks `OCR > 0`, computes `pe+` of the current stress and writes `new_hisv[0]`. Without `-yes` the
  OCR record is ignored. Use [control_reset_dof](control_reset_dof.md) to set `hyhis0` directly when
  the OCR record is not used.
- The model uses `materi_strain_intergranular` and the intergranular record; the intergranular
  stiffness is active for both loading directions with `m_T` and `m_R`.
- The reference value in the example is for the `materi_plasti_hypo_history` layout; the legacy
  `materi_history_variables` layout puts the void ratio in `hisv6` and stores the same state in the
  kernel mapping.
- The stress results agree with the reference Professional binary within about `5e-5` relative,
  which comes from the explicit integration details; the initial void ratio from the OCR is
  identical. In the first step of a control index with `-yes`, the reference Professional binary
  keeps the initial void ratio while this program already applies the strain of that step (about
  `1e-5` after 1000 steps in the OCR test).
- Validation inputs in `validation-suite/test-2026/`: `group_materi_plasti_hypo_niemunis_visco1` to
  `_visco4`, `_ocr1` to `_ocr3`, `_error1`, `_error2`, `_stiffness1`, `_stiffness2` and
  `hypo_niemunis_history_slots1`; the relaxation case `other/hypo6` is the basis of the first
  example.

## Differences with the Professional version

- [Negative b2 in the shear stiffness term](../DIVERGENCES-PROFESSIONAL.md)
  (`NIEMUNIS-VISCO-B2`): this program stops with an error when `phi` and `nu` give `b2 < 0`, as the
  model's equation requires a non-negative right-hand side. The reference Professional binary runs
  with the negative `b2`; for `phi = 30` degrees the limit is about `nu = 0.338`.

## See also

- [group_materi_plasti_hypo_intergranularstrain](group_materi_plasti_hypo_intergranularstrain.md)
- [group_materi_plasti_hypo_wolffersdorff_niemunis](group_materi_plasti_hypo_wolffersdorff_niemunis.md)
- [materi_plasti_hypo_history](materi_plasti_hypo_history.md)
- [group_materi_memory](group_materi_memory_default.md)
- [control_reset_dof](control_reset_dof.md)

## History

The law was implemented with the intergranular stiffness and the OCR initialization; later revisions
aligned its `hyhis` history slots and its stiffness-size measure with the reference binary.
