# group_materi_expansion_linear

Linear thermal expansion of a material group.

**Status:** complete

## Description

`group_materi_expansion_linear` gives a `-materi` element group a linear thermal expansion
coefficient for a model that has the temperature unknown `condif_temperature` in its initialization
part. A temperature change of `dT` adds the expansion strain `alpha * dT` to the element; in the
elastic strain the thermal part enters with a minus sign, `-alpha * dT`, so that a stress-free
element expands by `alpha * dT` and a restrained element carries stress.

The record is read only when `condif_temperature` is present. It is useful for restrained thermal
deformation, thermal cracking and coupled thermo-mechanical analyses.

## Syntax

```
group_materi_expansion_linear index alpha
```

One record per element group with one floating-point value.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `alpha` | Linear thermal expansion coefficient, in inverse temperature. |

The record has no default value. When the record is absent the coefficient is `0` and temperature
changes produce no thermal strain.

## Example

A single plane-strain quad4 with all displacements fixed, `E = 1000`, `poisson = 0`, `alpha = 1` and
the temperature raised from `0` to `0.5` in two steps of `0.5`. At the post point the check reads
`sigxx = -500` and `sigzz = -500`, which is `-E * alpha * dT`. Without the record the same input
gives zero stress.

```tochnog
echo -no
number_of_space_dimensions 2
condif_temperature
materi_velocity
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
bounda_dof 0 1 2 3 4 -velx
bounda_time 0 0.
bounda_dof 1 1 2 3 4 -vely
bounda_time 1 0.
bounda_dof 2 1 2 3 4 -temp
bounda_time 2 0. 0. 1. 0.5
group_type 0 -materi
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.
group_materi_expansion_linear 0 1.
group_materi_memory 0 -updated_linear
control_timestep 0 0.5 1.
post_point 1 0.5 0.5
target_item 1 -post_point_dof 1 -sigxx
target_value 1 -500. 0.01
target_item 2 -post_point_dof 1 -sigzz
target_value 2 -500. 0.01
end_data
```

## Notes

- `db_records.cc` `db_records_initialize()` defines the one-value record. `check.cc` `check()`
  requires `condif_temperature` and `materi_velocity` in the initialization part.
- `stress.cc` `set_stress()` reads the record inside its temperature branch. For every diagonal
  component it sets `inc_temperature_strain = -alpha * (T_new - T_old)` and
  `new_temperature_strain = -alpha * T_new`, and adds them to `inc_epe` and `new_epe` before the
  stress update. The incremental driver laws (`tskh`, `aitskh`, `camclay_incremental`) take their
  own path and do not add these terms.
- `materi.cc` `materi()` reads the same record and adds the coupling of the temperature unknown to
  the momentum equations with `alpha` and the material tangent `ddsdde`.
- The minus sign on the temperature strain belongs to the sign convention of the strain tensor; the
  resulting expansion is positive for a positive `alpha` and a rising temperature.

## Differences with the Professional version

None known.

## See also

- [group_materi_expansion_volume](group_materi_expansion_volume.md)
