# group_materi_plasti_hypo_strain_isa (2 parameters)

## Description

`group_materi_plasti_hypo_strain_isa` switches on the ISA (intergranular
strain anisotropy) extension of the intergranular strain for the von
Wolffersdorff hypoplastic law (Fuentes & Triantafyllidis 2015, Poblete et
al. 2016). The intergranular strain `h` gets an elastic locus of size `R`
around the back strain `c`:

- inside the locus the response is elastic, with stiffness `m_R L`;
- on the locus, a loading strain moves `h` and `c` (kinematic hardening),
  and the stiffness is `m (L + rho^chi N n)` with
  `m = m_R + (1 - m_R) y_h` and `y_h = rho^chi <n:d>`;
- the accumulated strain `eacc` raises the exponent
  `chi = chi_0 + eacc (chi_max - chi_0)` under cyclic loading.

The other parameters come from
`group_materi_plasti_hypo_strain_intergranular`:

| Intergranular parameter | ISA meaning |
|---|---|
| R | size of the elastic locus (diameter in strain space) |
| m_R | stiffness factor inside the locus |
| m_T | not used by ISA |
| beta_r | hardening factor b_h of the back strain |
| chi | minimum exponent chi_0 |
| theta | not used by ISA |

## Usage

```
group_materi_plasti_hypo_strain_isa  <index>  chi_max  Ca
```

| Param | Meaning |
|---|---|
| chi_max | maximum exponent of rho, reached for eacc = 1 |
| Ca | accumulation rate factor of eacc |

The initialization part needs the state records:

```
materi_strain_intergranular   (h: epixx ... epizz)
materi_strain_isa_c           (c: episa_cxx ... episa_czz)
materi_strain_isa_eacc        (eacc: episa_eacc)
materi_plasti_hypo_history
```

Example (`validation-suite/test-2026/group_materi_plasti_hypo_strain_isa1.dat`):

```
group_materi_plasti_hypo_strain_intergranular 0
                        1.4e-4 5.0 2.0 0.2 7. 6.
group_materi_plasti_hypo_strain_isa 0  20. 0.017

control_reset_dof             3  -epixx -epiyy -epizz
control_reset_value_constant  3  -8.0829e-5
control_reset_dof             4  -episa_cxx -episa_cyy -episa_czz
control_reset_value_constant  4  -4.04145e-5
```

An isotropically consolidated start has `h = -R/sqrt3` on the diagonal and
`c = h/2`, so `h` lies on the elastic locus.

History slot `hyhis7` holds `rho` of the last plastic ISA state (0 while
elastic), as in the Professional.

## Notes

- Only for `group_materi_plasti_hypo_wolffersdorff`. With another
  hypoplastic law, or without `materi_strain_intergranular`,
  `materi_strain_isa_c` and `materi_strain_isa_eacc`, the calculation stops
  with an error instead of ignoring the extension.
- The cyclic mobility extension (Fuentes et al. 2020, factor `c_z`) is not
  part of this record (the Professional record has two values) and is not
  available.
- `incremental_driver` does not calculate hypoplasticity; an input with
  this record still gives its syntax-only result.
- Before 2026-11-30 the GNU read the record and ignored it.

## Differences with the Professional version

- **eacc rate** (class D, DIVERGENCES ISA-EACC-RATE).
  The GNU uses the published rate `Ca/R (1 - y_h - eacc) |d|`; the
  Professional 02-08-2026 accumulates about ten times faster. In its
  `hypo10` test the lateral strain is 0.2 % lower than the Professional
  (the stresses agree within 4e-5) and the target is missed by 2e-10.
- **Re-yield after a reversal** (class D, DIVERGENCES ISA-REYIELD).
  Since 2026-12-13 the GNU integrates the ISA state with the Professional
  scheme (once per time step, c put back on the surface), so the re-yield
  differs only through the eacc rate. With the Professional's ten eacc
  updates per step the GNU equals its `hypo10` test to 1e-10.
- Without substepping (`materi_plasti_hypo_substepping -no`) the GNU
  integrates the ISA state once and the stress in one substep of the whole
  timestep, as the Professional (which then also does one eacc update):
  `hypo10` with `-no` agrees to 1e-10 in stress (test
  `hypo_step_doubling_isa_no1`, 2026-12-13). A cyclic case agrees to 2e-7;
  the residual is a near-isotropic stiffness rule shared by every
  von Wolffersdorff route (DIVERGENCES HYPO-COS3-ISOTROPIC).
- With the Professional eacc rate the GNU reproduces the Professional on
  monotonic loading (lateral strain within 0.1 %) and on unloading. Index:
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
