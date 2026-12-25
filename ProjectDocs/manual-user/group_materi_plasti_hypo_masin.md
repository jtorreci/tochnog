# group_materi_plasti_hypo_masin

Clay hypoplasticity of Masin (basic five-parameter law and HCEA clay law) with optional structure,
OCR, anisotropy, intergranular strain and viscosity records.

**Status:** complete

## Description

`group_materi_plasti_hypo_masin` selects the five-parameter Masin (2005) clay hypoplasticity law.
`group_materi_plasti_hypo_masin_clay` selects the Masin (2014) HCEA clay law, which adds stiffness
anisotropy and the optional records listed below. The two routes use different kernels:
`masin_basic.c` for the basic law and `masin.c` for the clay law. Both are rate-type laws: the stress
rate follows from the current stress, void ratio, strain rate and the optional internal state, with
no yield surface.

The basic law takes `phi_c`, `lambda*`, `kappa*`, `N` and `r`. The clay law takes the same first four
values and a Poisson-like parameter `nu_pp` instead of `r`. The laws are formulated in kPa; keep the
other units of the input consistent with kPa.

The void ratio is a history variable (`hyhis0` with `materi_plasti_hypo_history`, or `hisv6` with the
legacy `materi_history_variables` layout). With `materi_plasti_hypo_history` the eight slots are
`hyhis0` void ratio, `hyhis1` substep size, `hyhis2` mobilized friction angle in degrees, `hyhis3`
stiffness measure `sqrt(Mijkl Mijkl)`, `hyhis4` structure `s`, `hyhis5` OCR, `hyhis6` density index
(zero for the Masin laws) and `hyhis7` intergranular `rho`. Only `hyhis0` and `hyhis4` are read back
as states; the other slots are post-processing values. With the legacy layout, `hisv[0..5]` hold the
intergranular strain, `hisv[6]` is the void ratio and `hisv[7]` is the sensitivity.

The optional structure (sensitivity) model multiplies the barotropy factor and the `c1` term by
`Si = (s - k(s - s_f))/s`, uses `kappa* Si` in the exponent `alpha` and divides the pyknotropy
bracket by `s`. The sensitivity decreases with accumulated strain; a basic model without structure
uses `s = 1` (or `s < 1`, which the kernels treat as inactive).

## Syntax

```
materi_plasti_hypo_history

group_materi_plasti_hypo_masin index phi_c lambda_star kappa_star N r
group_materi_plasti_hypo_masin_clay index phi_c lambda_star kappa_star N nu_pp

group_materi_plasti_hypo_masin_structure index k A s_f
group_materi_plasti_hypo_masin_ocr index OCR
control_materi_plasti_hypo_masin_ocr_apply index -yes|-no

group_materi_plasti_hypo_masin_clay_structure index k A s_f
group_materi_plasti_hypo_masin_clay_ocr index OCR
control_materi_plasti_hypo_masin_clay_ocr_apply index -yes|-no

group_materi_plasti_hypo_masin_clay_advanced_parameters index alpha_G alpha_f ay oc
group_materi_plasti_hypo_masin_clay_avanced_direction index diri

group_materi_plasti_hypo_masin_clay_visco index Dr Iv
group_materi_plasti_hypo_masin_clay_visco_jm index ocparam beta_deg ksi gama_deg Dref

group_materi_plasti_hypo_strain_intergranular_masin_clay index
  R A_g n_g m_rat beta_r chi theta
```

All group records take floating-point values after the group index except the direction record, which
is integer. `group_materi_plasti_hypo_masin_clay_advanced_direction` is accepted as an alias of the
canonical spelling with `avanced` in `database.cc` `db_number()`. The initialization part must
contain `materi_stress` and a history declaration: `materi_plasti_hypo_history` (eight slots) or
`materi_history_variables n` with `n >= 8`. A velocity formulation and `materi_strain_total` are
needed by the element routines, and `group_materi_memory -total` is rejected with
`Error: hypoplasticity not available for this group_materi_memory.` A history count below eight stops
with `Error: materi_history_variables should be at least 8 for GROUP_MATERI_PLASTI_HYPO_MASIN(_CLAY).`

## Parameters

| Record | Values | Meaning |
|---|---|---|
| `group_materi_plasti_hypo_masin` | `phi_c lambda_star kappa_star N r` | Basic Masin (2005) law: critical state friction angle in degrees, normal compression slope, swelling slope, void ratio at 1 kPa and shape parameter `r`. |
| `group_materi_plasti_hypo_masin_clay` | `phi_c lambda_star kappa_star N nu_pp` | HCEA clay law: same first four values and Poisson-like parameter `nu_pp`. |
| `_masin_structure` / `_clay_structure` | `k A s_f` | Structure degradation rate `k`, weight of volumetric versus shear damage `A`, and final sensitivity `s_f` (usually 1). The kernels update `s` only while `A < 1`. |
| `_masin_ocr` / `_clay_ocr` | `OCR` | Initial overconsolidation ratio used to derive the initial void ratio when the void ratio slot is zero and the OCR switch is active. Default: no OCR record. |
| `_masin_ocr_apply` / `_clay_ocr_apply` | `-yes` / `-no` | Per-control switch; the OCR record is applied by default and `-no` at the current control index turns it off. |
| `_clay_advanced_parameters` | `alpha_G alpha_f ay oc` | Anisotropy of stiffness `alpha_G` (default 1), peak-friction exponent `alpha_f`, shape parameter `ay` (kernel default 0.30), critical-state ratio `oc` (kernel default 2.0). See the note on the current mapping below. |
| `_clay_avanced_direction` | `diri` | Vertical direction: `0` = x, `1` = y, `2` = z. Without the record the default is z in 3D. |
| `_clay_visco` | `Dr Iv` | Niemunis creep law: reference creep rate `Dr` and viscosity index `Iv`. |
| `_clay_visco_jm` | `ocparam beta_deg ksi gama_deg Dref` | Jerman-Masin visco law: critical-state parameter `ocparam`, shear-band angle `beta_deg` in degrees, visco exponent `ksi`, flow-direction angle `gama_deg` in degrees (`0` = automatic) and reference strain rate `Dref`. |
| `_strain_intergranular_masin_clay` | `R A_g n_g m_rat beta_r chi theta` | Intergranular strain for the clay law: radius `R`, stiffness factor `A_g` (positive switches it on), exponent `n_g`, ratio `m_rat = m_T/m_R`, `beta_r`, `chi` and the last value `theta` (accepted, not used separately). The record has fixed length seven, so all seven values must be given. |
| `group_materi_plasti_hypo_intergranularstrain` | `R m_R m_T beta_r chi [theta]` | Intergranular strain for the basic law, see [group_materi_plasti_hypo_intergranularstrain](group_materi_plasti_hypo_intergranularstrain.md). |

Defaults applied by `hypoplas.cc` when optional records are absent: `alpha_G = 1`, structure inactive
(`s_f = 1`), `A_g = 0` (intergranular strain off), vertical direction z (`diri = 2`), `ay = 0.30`
and `oc = 2.0` in `masin.c`. The masks `_clay_ocr_apply` and `_masin_ocr_apply` default to active;
`-no` at the control index disables the OCR record for that index. The OCR record is used by the
clay kernel `masin_umat()` in `masin.c`, which derives the initial void ratio when the void-ratio
slot is zero. The basic kernel `masin_basic.c` and `hypo.c` `masin_basic_ln()` read the void ratio
directly from the history slot, so supply the initial void ratio for the basic route in `hyhis0`
(or `hisv6` under the legacy layout).

## Example

An axisymmetric quad4 in drained compression with the basic Masin law, `phi_c = 21.9`,
`lambda* = 0.14`, `kappa* = 0.0075`, `N = 1.56`, `r = 0.3`, the structure record `k = 0.4`, `A = 0.1`,
`s_f = 1`, initial void ratio `1.03` and initial sensitivity `2`. The target checks the final vertical
stress and the void ratio.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_velocity_integrated
materi_strain_total
materi_strain_plasti
materi_stress
materi_plasti_hypo_history
end_initia
node 1 0. 0.
node 2 1. 0.
node 3 0. 1.
node 4 1. 1.
element 1 -quad4 1 2 3 4
geometry_line 1 0. 0. 1. 0. 1.e-5
geometry_line 2 0. 0. 0. 1. 1.e-5
geometry_line 3 1. 0. 1. 1. 1.e-5
geometry_line 4 0. 1. 1. 1. 1.e-5
bounda_dof 1 -geometry_line 1 -vely
bounda_time 1 0. 0. 100. 0.
bounda_dof 2 -geometry_line 2 -velx
bounda_time 2 0. 0. 100. 0.
bounda_dof 4 -geometry_line 4 -vely
bounda_time 4 0. -1. 1.e10 -1.
force_edge_normal_geometry 0 -geometry_line 3
force_edge_normal 0 -100.
group_type 0 -materi
group_axisymmetric 0 -yes
group_materi_memory 0 -updated_linear
group_materi_plasti_hypo_masin 0 21.9 0.14 0.0075 1.56 0.3
group_materi_plasti_hypo_masin_structure 0 0.4 0.1 1.
post_point 0 0.5 0.5
control_reset_dof 1 -sigxx -sigyy -sigzz
control_reset_value_constant 1 -100.
control_reset_dof 2 -hyhis0
control_reset_value_constant 2 1.03
control_reset_dof 3 -hyhis4
control_reset_value_constant 3 2.
control_timestep 20 5.e-4 0.02
target_item 0 -node_dof 1 -sigyy
target_value 0 -3.030878667719e+02 1.e-7
target_item 1 -node_dof 1 -hyhis0
target_value 1 1.029896837816e+00 1.e-10
end_data
```

## Output

The main outputs are the stress, the void ratio history slot and the post-processing history slots
described above. With `materi_plasti_hypo_history`, `hyhis1` is the substep actually used, `hyhis2`
the mobilized friction angle, `hyhis3` the stiffness size, `hyhis4` the structure `s`, `hyhis5` the
OCR from the current stress and `hyhis7` the intergranular `rho`. Intergranular strain uses the dof
of `materi_strain_intergranular` when that initialization is present. The optional
`materi_strain_plasti` and per-model strain records are not needed for the stress update.

## Notes

- `db_records.cc` `db_records_initialize()` defines the group records and their lengths: five values
  for both main laws, three for each structure record, one for each OCR record, four for
  `_clay_advanced_parameters`, one integer for `_clay_avanced_direction`, two for `_clay_visco`, five
  for `_clay_visco_jm` and seven for `_strain_intergranular_masin_clay`. `hypoplas.cc`
  `hypoplasticity()` reads them and copies the values into the kernel parameter arrays.
- The implementation mapping of `_clay_advanced_parameters` is not one value per kernel slot in the
  current code. `hypoplas.cc` reads the four values consecutively into `mprops[6..9]`. `masin.c`
  reads `alpha_G` from `parms[6]` and the structure parameters `k`, `A`, `s_f` from `parms[7..9]`;
  it reads `alpha_f`, `ay` and `oc` from `parms[20]`, `parms[22]` and `parms[23]`, which this record
  does not fill. Thus only `alpha_G` behaves as named here; `alpha_f` stays automatic, `ay` uses the
  kernel default 0.30 and `oc` the default 2.0, and a `_clay_structure` record, read after it,
  overwrites the stored `k`, `A`, `s_f` slots. Do not rely on the second to fourth values of this
  record until the mapping is corrected.
- The integration path is selected in `hypoplas.cc` `hypoplasticity()`. With
  `materi_plasti_hypo_history`, an initialized positive void ratio and no legacy layout, the basic
  law and the HCEA clay law are integrated through `hypo.c` (`masin_basic_ln()` and
  `masin_clay_rate()`) with step doubling, per-step void ratio and once-per-step intergranular
  strain. The legacy layout, the Jerman-Masin visco law and the clay visco law with clay
  intergranular strain keep the kernels in `masin_basic.c`, `masin.c` and `masin_visco.c`. A
  history count below eight is rejected by `hypoplasticity()`.
- `_clay_visco` uses `masin_niemunis_visco_umat()` in `masin_visco.c`, which computes the creep rate
  from `Dr`, `Iv`, the reference isotache and the current OCR. `_clay_visco_jm` uses
  `masin_visco_umat()` in the same file with the Jerman-Masin loading-direction formulation.
- `hypoplas.cc` does not range-check the visco parameters; the kernels decide whether the viscoplastic
  correction is active (`masin_visco.c` `masin_niemunis_visco_umat()` and `masin_visco_umat()`).
- In `masin_basic.c` `mb_rate()`, the basic structure model is active when the structure record is
  present and `s >= 1`; `mb_rate_igs()` adds the intergranular strain when the basic record is
  present. `masin.c` `masin_umat()` uses `props[21]` to derive the initial void ratio from an OCR
  when the void ratio slot is below 0.001. The OCR applications in `hypoplasticity()` write
  `ocr + 10` into that slot when the control switch is active.
- Validation inputs in `validation-suite/test-2026/` include `hypo_step_doubling_masin1` (basic with
  structure), `hypo_step_doubling_masin_clay1`, `hypo_step_doubling_masin_structure1`,
  `hypo_masin_history_slots1`, `group_materi_plasti_hypo_masin_intergranular1`,
  `hypo_step_doubling_masin_visco1`, `group_materi_plasti_hypo_masin_clay_stiffness1` and
  `hypo_step_doubling_masin_no1`; the corpus tests `hypomasin1` to `hypomasin5` cover the basic,
  clay anisotropic, intergranular and visco variants.

## Differences with the Professional version

- [Jerman-Masin visco record](../DIVERGENCES-PROFESSIONAL.md) (`MASIN-CLAY-VISCO-JM`): the record
  `group_materi_plasti_hypo_masin_clay_visco_jm` is a GNU extension unknown to the reference
  Professional binary; it is integrated by `masin_visco.c` `masin_visco_umat()` and not by the
  common step-doubling path.
- [Second-order hypoplastic substepping](../DIVERGENCES-PROFESSIONAL.md) (`HYPO-SUBSTEPPING-ORDER`):
  `materi_plasti_hypo_substepping_order -second` is a GNU extension that adds Richardson
  extrapolation, an exact per-substep void ratio and a mid-step intergranular state. The default
  `-first` follows the Professional step doubling.
- Otherwise no measured difference is recorded for the Masin stress update, the history slots or the
  step-doubling integration. The separate differences of the intergranular and ISA extensions are
  listed on [group_materi_plasti_hypo_intergranularstrain](group_materi_plasti_hypo_intergranularstrain.md)
  and [group_materi_plasti_hypo_strain_isa](group_materi_plasti_hypo_strain_isa.md).

## See also

- [group_materi_plasti_hypo_intergranularstrain](group_materi_plasti_hypo_intergranularstrain.md)
- [group_materi_plasti_hypo_strain_isa](group_materi_plasti_hypo_strain_isa.md)
- [group_materi_plasti_hypo_minimum_void_ratio](group_materi_plasti_hypo_minimum_void_ratio.md)
- [materi_plasti_hypo_history](materi_plasti_hypo_history.md)
- [materi_plasti_hypo_substepping](materi_plasti_hypo_substepping.md)
- [materi_plasti_hypo_substepping_order](materi_plasti_hypo_substepping_order.md)
- [group_materi_memory](group_materi_memory_default.md)

## History

The Masin laws were first added with separate basic and HCEA kernels. Later revisions moved the
integration of both laws to the `hypo_` step-doubling scheme, aligned the structure update and
post-processing slots, and added the visco and clay intergranular records.
