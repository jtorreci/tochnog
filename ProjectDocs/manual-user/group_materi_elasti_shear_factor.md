# group_materi_elasti_shear_factor

Scaling factor for the shear part of the elastic stiffness.

**Status:** complete

## Description

`group_materi_elasti_shear_factor` multiplies the shear stiffness that follows from a Young modulus
and a Poisson ratio by a factor. It is a simple way to study the effect of a low shear stiffness in
a calculation: a factor below 1 softens the material in shear, a factor of 0 removes its shear
stiffness, and a factor above 1 stiffens it.

The normal-stiffness entries of the elastic matrix are not changed. Only the entries that connect
a shear strain to a shear stress are multiplied: in three dimensions the terms with both index
pairs different (`C_ijkl` with `i != j` and `k != l`), which include the three Voigt shear entries
and their symmetric partners, and in a 2D model the in-plane shear entry.

## Syntax

```
group_materi_elasti_shear_factor index factor
```

One record per element group with one floating-point value.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `factor` | Multiplication factor for the shear stiffness entries; `1` is no change. |

The record has no default value; without it the factor is 1.

## Example

Pure shear of one element with `E = 1000` and `poisson = 0` (`G = 500`) and `factor = 2`. The check
reads `sigxy = 50` and `eptxy = 0.025` at the post point. Without the record the same input gives
`sigxy = 33.33`, and a factor of 0 gives `sigxy = 0`.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_velocity_integrated
materi_strain_total
materi_stress
end_initia
bounda_time 0 0 0 100 0
bounda_time 1 0 -1 100 -1
bounda_time 2 0 1 100 1
bounda_unknown 0 -ra 1 4 -ra -vely
bounda_unknown 1 -ra 1 2 -ra -velx
bounda_unknown 2 -ra 3 4 -ra -velx
control_timestep 0 0.05 0.05
control_timestep_iterations 0 8
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_density 0 0
group_materi_memory 0 -updated_without_rotation
group_materi_elasti_young 0 1000
group_materi_elasti_poisson 0 0
group_materi_elasti_shear_factor 0 2
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
post_point 1 0.5 0.5
target_item 1 -post_point_dof 1 -sigxy
target_value 1 50 5
target_item 2 -post_point_dof 1 -eptxy
target_value 2 0.025 0.002
end_data
```

## Notes

- `db_records.cc` `db_records_initialize()` defines the one-value record. `check.cc` `check()`
  requires `materi_stress` and `materi_velocity`.
- `stress.cc` `set_stress()` applies the factor to both `C` and `Cmem` after the Young and Poisson
  branches (constant Young, polynomial Young, Young power, Hardening-Soil, pressure-dependent
  Poisson). It runs before the pressure-history factor and before the strain-dependent, volumetric,
  Cam-Clay, Lade, TSKH, small-strain and `group_materi_elasti_c` contributions, so those are not
  scaled.
- The response of the post-point stress dof is not linear in the factor: the stress dof is a solved
  unknown of the coupled stress formulation, so `factor = 2` raises `sigxy` from 33.33 to 50 (a
  ratio of 1.5) instead of doubling it, and `eptxy` moves from 0.03216 to 0.025. The direction of
  the effect and the exact zero at `factor = 0` are the physics.

## Differences with the Professional version

None known.

## See also

- [group_materi_elasti_poisson](group_materi_elasti_poisson.md)
- [group_materi_elasti_poisson_power](group_materi_elasti_poisson_power.md)
- [group_materi_elasti_stress_pressure_history_factor](group_materi_elasti_stress_pressure_history_factor.md)
