# group_materi_hyper_besseling

Hyperelastic material models evaluated from a strain-energy function.

**Status:** complete

## Description

`group_materi_hyper_besseling` is one of the hyperelastic material records of this program. They
all share one code path: an energy function `W` of the right Cauchy-Green tensor `C` is evaluated and
the stress is obtained by central differences of `W` with respect to `C`. The models can be combined
in one group: the energies of all active hyperelastic records of the group are added, and the
resulting stress is added to the stress of the other elastic records of the group.

The measure `C` is built from the elastic strain `epe`:

- with `group_materi_memory -total_piola`: `C = I + 2*epe`;
- with `group_materi_memory -total` or `-total_linear`, or with `materi_strain_elasti` in the group:
  `C = (I + epe)^T (I + epe)`;
- otherwise the hyperelastic records produce no stress.

With `I1`, `I2` and `I3` the invariants of `C`, `J = sqrt(I3)` the volume ratio, `J1 = I1/I3^(1/3)`
and `J2 = I2/I3^(2/3)` the isochoric invariants, the implemented models are:

| Record | Parameters | Energy contribution `W` |
|---|---|---|
| `group_materi_hyper_besseling` | `K_1 K_2 alpha` | `K_1*(J1-3)^alpha + K_2*(J2-3)` |
| `group_materi_hyper_blatz_ko` | `G beta` | `(G/2)*(I1-3 + (2/beta)*(J^-beta - 1))` |
| `group_materi_hyper_mooney_rivlin` | `K_1 K_2` | `K_1*(J1-3) + K_2*(J2-3)` |
| `group_materi_hyper_neohookean` | `K_1` | `K_1*(J1-3)` |
| `group_materi_hyper_reducedpolynomial` | `K_1 K_2 ...` | `sum_i K_i*(J1-3)^i`, `i` from `1` |
| `group_materi_hyper_volumetric_linear` | `K` | `(K/2)*(J-1)^2` |
| `group_materi_hyper_volumetric_murnaghan` | `K beta` | `(K/beta)*((J^-beta/(beta-1) + 1)*J)` |
| `group_materi_hyper_volumetric_ogden` | `K beta` | `(K/beta)*((J^-beta - 1)/beta + ln J)` |
| `group_materi_hyper_volumetric_polynomial` | `K_0 K_1 ...` | `sum_i (K_i/2)*(J-1)^(2*(i+1))`, `i` from `0` |
| `group_materi_hyper_volumetric_simotaylor` | `K` | `(K/2)*((J-1)^2 + (ln J)^2)` |

The summed energy is truncated at zero: a negative `W` is set to `0`.

## Syntax

```
group_materi_hyper_besseling index K_1 K_2 alpha
group_materi_hyper_blatz_ko index G beta
group_materi_hyper_mooney_rivlin index K_1 K_2
group_materi_hyper_neohookean index K_1
group_materi_hyper_reducedpolynomial index K_1 K_2 ...
group_materi_hyper_volumetric_linear index K
group_materi_hyper_volumetric_murnaghan index K beta
group_materi_hyper_volumetric_ogden index K beta
group_materi_hyper_volumetric_polynomial index K_0 K_1 ...
group_materi_hyper_volumetric_simotaylor index K
group_materi_hyper_stiffness index -yes|-no
```

Each record takes one element-group index followed by its floating-point values. The two polynomial
records take a list of any length; the other records have a fixed number of values. The 2026 manual
names `group_materi_hyper_reduced_polynomial` and `group_materi_hyper_volumetric_simo_taylor` are
accepted as aliases of `group_materi_hyper_reducedpolynomial` and
`group_materi_hyper_volumetric_simotaylor`.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `K_1, K_2, K_i` | Stiffness coefficients of the selected model. |
| `alpha` | Exponent of the Besseling isochoric term. |
| `G` | Shear modulus of the Blatz-Ko model; must not be zero. |
| `beta` | Blatz-Ko parameter `2*nu/(1-2*nu)`, not zero; or the exponent of a volumetric law: Murnaghan needs `beta` other than `1`, Ogden needs `beta` other than `0`. |
| `K` | Bulk modulus of a volumetric law. |
| `group_materi_hyper_stiffness` | `-yes` (default) also builds the consistent tangent from central differences of the stress; `-no` keeps the elastic tangent. |

The records have no default values; only the models present in the group contribute to `W`.

## Example

A single plane-strain quad4 stretched to twice its length in x, with the Besseling record
`K_1 = 1`, `K_2 = 1` and `alpha = 2`, and `group_materi_memory -total`. The post point can be
used to inspect the resulting hyperelastic stress.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_total
materi_strain_elasti
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
bounda_dof 0 1 3 -disx
bounda_time 0 0.
bounda_dof 1 2 4 -disx
bounda_time 1 0. 0. 1. 1.
bounda_dof 2 1 2 -disy
bounda_time 2 0.
bounda_dof 3 3 4 -disy
bounda_time 3 0.
group_type 0 -materi
group_materi_hyper_besseling 0 1.0 1.0 2.0
group_materi_memory 0 -total
control_timestep 0 1. 1.
post_point 1 0.5 0.5
end_data
```

## Notes

- `db_records.cc` `db_records_initialize()` defines the records and their lengths;
  `database.cc` `db_number()` resolves the two 2026 manual aliases. `check.cc` `check()` requires
  `materi_strain_total`, `materi_strain_elasti` and `materi_stress` for
  `group_materi_hyper_besseling`, `group_materi_hyper_mooney_rivlin`,
  `group_materi_hyper_volumetric_linear`, `group_materi_hyper_volumetric_murnaghan`,
  `group_materi_hyper_volumetric_ogden` and `group_materi_hyper_volumetric_simotaylor`.
- `group_materi_memory -total`, `-total_linear` and `-total_piola` require `materi_velocity`,
  `materi_displacement` and `materi_stress` in the initialization part; a group with
  `group_materi_elasti_young` also requires `materi_velocity`.
- `hyperela.cc` `hyperelasticity()` is called from `stress.cc` `set_stress()`. It fills the stress
  with `hyper_stress()` and, when `group_materi_hyper_stiffness` is `-yes`, the consistent tangent
  with `hyper_Cmat()`.
- `hyperela.cc` `hyper_stress()` builds `C`, then obtains every stress component from
  `2*(W_right - W_left)/(2*variation)` with `variation = DELTA*array_size(epe)`, `DELTA = 1.e-2`
  and a lower limit of `1.e-3`. `hyper_law()` sums the active energy terms with the invariants from
  `miscel.cc` `matrix_invariants()` and truncates `W` at zero.
- `hyperela.cc` `hyper_Cmat()` builds the tangent by central differences of the stress with the same
  step and clamps the diagonal entries to be non-negative.
- Invalid parameters stop the run: `beta = 0` or `G = 0` for Blatz-Ko, `beta = 1` for Murnaghan and
  `beta = 0` for Ogden are reported as data errors, and a zero volume ratio `J` stops with
  `Error detected in hyperelasticity.` A large element distortion is the usual cause.

## Differences with the Professional version

None known.

## See also

- [group_materi_memory_total_linear](group_materi_memory_total_linear.md)
- [group_materi_elasti_borja_tamagnini](group_materi_elasti_borja_tamagnini.md)

## History

This page previously documented the family with the reduced-polynomial record spelled
`group_materi_hyper_reduced_polynomial`; the record name of this program is
`group_materi_hyper_reducedpolynomial` and the underscored spelling is now only an alias.
