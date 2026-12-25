# group_materi_elasti_young_power

Young modulus as a bounded power law of the pressure.

**Status:** complete

## Description

`group_materi_elasti_young_power` sets the Young modulus of an element group to a power law of the
pressure, with a lower and an upper bound:

```
E = E0 + E1 * (p / p1)^alpha,   E2 <= E <= E3
```

The pressure is `p = -(sigxx + sigyy + sigzz)/3`, positive in compression, so a compressive state
with `alpha = 1` raises the modulus. The pressure is taken from the stress at the start of the step.
The bounds are applied after the law: a value below `E2` becomes `E2` and a value above `E3` becomes
`E3`.

The power law replaces the constant modulus of `group_materi_elasti_young` in the group. The Poisson
ratio comes from [group_materi_elasti_poisson](group_materi_elasti_poisson.md), or from the `k0`
ratio when [group_materi_elasti_k0](group_materi_elasti_k0.md) is active.

A laterally confined compression is the typical use: the modulus grows with the mean stress, so the
lateral stress grows faster than in a linear material.

## Syntax

```
group_materi_elasti_young_power index E0 E1 E2 E3 p1 alpha
```

One record per element group with six floating-point values. `p1` must be larger than zero; a
non-positive `p1` stops the run with a data error.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `E0` | Modulus at zero pressure. |
| `E1` | Coefficient of the pressure term. |
| `E2` | Lower bound of the modulus. |
| `E3` | Upper bound of the modulus. |
| `p1` | Reference pressure, larger than zero. |
| `alpha` | Exponent of the pressure term. |

The record has no default values. The power `alpha` is applied to `p/p1` without an absolute value,
so a non-integer `alpha` with a tensile pressure `p < 0` gives a not-a-number modulus.

## Example

A laterally confined plane-strain element with `E0 = 1000`, `E1 = 500`, `E2 = 800`, `E3 = 3000`,
`p1 = 1`, `alpha = 1` and `poisson = 0.3`, compressed by `0.001` in 100 steps. At the post point the
check reads `sigxx = -0.7139` and `sigyy = -1.6657`. With the bounds replaced by `3000 3000`, where
the lower bound sets `E = 3000`, the stresses are `sigxx = -1.7308` and `sigyy = -4.0385`; with
`800 800`, where the upper bound sets `E = 800`, they are `sigxx = -0.4615` and `sigyy = -1.0769`.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_velocity_integrated
materi_strain_total
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
bounda_dof 0 1 2 3 4 -velx
bounda_time 0 0.
bounda_dof 1 1 2 -vely
bounda_time 1 0.
bounda_dof 2 3 4 -vely
bounda_time 2 0. -0.002 100. -0.002
group_type 0 -materi
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
group_materi_elasti_young_power 0 1000 500 800 3000 1 1
group_materi_memory 0 -updated_without_rotation
control_timestep 0 0.005 0.5
post_point 1 0.5 0.5
target_item 1 -post_point_dof 1 -sigxx
target_value 1 -0.713886 0.02
target_item 2 -post_point_dof 1 -sigyy
target_value 2 -1.66573 0.05
end_data
```

## Notes

- `db_records.cc` `db_records_initialize()` defines the six-value record. `check.cc` `check()`
  requires `materi_stress`, `materi_velocity` and `materi_strain_total` in the initialization part.
- `stress.cc` `set_stress()` reads the record after the constant-Young and pressure-Poisson
  branches. It clears `C` and `Cmem`, reads `group_materi_elasti_poisson` and replaces it by
  `k0/(1+k0)` when [group_materi_elasti_k0](group_materi_elasti_k0.md) is active, evaluates the
  modulus, applies the bounds and rebuilds `C` and `Cmem` with `elasti.cc` `C_matrix()`. A group with
  this record therefore keeps no stiffness from `group_materi_elasti_young`.
- [materi_elasti_young_power_apply](materi_elasti_young_power_apply.md) `-no` (registered as
  `control_materi_elasti_young_power_apply`) ignores the pressure term and applies the constant `E0`.
  With it the example gives `sigxx = -0.5769` and `sigyy = -1.3462`.
- With [linear_calculation_apply](linear_calculation_apply.md) `-yes`, `general.cc`
  `linear_calculation_apply_transform()` replaces the record by a constant
  `group_materi_elasti_young` with `E0`.

## Differences with the Professional version

- [The power law replaces the constant Young modulus](../DIVERGENCES-PROFESSIONAL.md): when a group
  has both `group_materi_elasti_young` and `group_materi_elasti_young_power`, this program uses the
  power-law modulus alone. With the lower bound at `3000` and `young = 1000` the example gives
  `sigyy = -4.0385`; the Professional adds both stiffnesses (stiffness `4000`, `sigyy = -5.3846`),
  although its own history variable reports `3000`. Without the `group_materi_elasti_young` record
  both programs agree. To reproduce a Professional input with both records, add the `young` value to
  `E0`, `E2` and `E3`.

## See also

- [group_materi_elasti_poisson](group_materi_elasti_poisson.md)
- [group_materi_elasti_k0](group_materi_elasti_k0.md)
- [group_materi_elasti_young_user](group_materi_elasti_young_user.md)
- [materi_elasti_young_power_apply](materi_elasti_young_power_apply.md)

## History

An earlier version of this record used three values, `young = young0 * |p/p0|^alpha`; the
six-value form with the two bounds replaced it. An earlier version also let the power law add to
the constant `group_materi_elasti_young` stiffness; the power law now replaces it.
