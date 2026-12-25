# group_materi_expansion_volume

Temperature-dependent material density through a volumetric expansion coefficient.

**Status:** complete

## Description

`group_materi_expansion_volume` reduces the material density of a `-materi` element group with the
temperature of the model:

```
rho = rho0 * (1 - beta * T)
```

`rho0` is the density of `group_materi_density` and `T` is the temperature dof of
`condif_temperature`. The reduced density is used for the gravity body force and for the momentum
inertia (the lumped mass and the convective part) of the group. The record is read only when
`condif_temperature` is present in the initialization part; it does not add a strain to the
constitutive law, which is the task of
[group_materi_expansion_linear](group_materi_expansion_linear.md).

## Syntax

```
group_materi_expansion_volume index beta
```

One record per element group with one floating-point value.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `beta` | Volumetric expansion coefficient, in inverse temperature. |

The record has no default value. When the record is absent the coefficient is `0` and the density
stays `rho0`.

## Example

A single plane-strain quad4, fixed at the bottom edge, with `rho0 = 1`, `beta = 1`, `E = 1000`,
`poisson = 0`, the temperature held at `0.5` and a downward gravity load. The density is
`1 * (1 - 1 * 0.5) = 0.5`, so the vertical stress at the post point is `sigyy = -0.25`; with
`beta = 0` the same input gives `sigyy = -0.5`.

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
bounda_dof 0 1 3 -velx
bounda_time 0 0.
bounda_dof 1 1 2 -vely
bounda_time 1 0.
bounda_dof 2 1 2 3 4 -temp
bounda_time 2 0.5
force_gravity 0. -1.
group_type 0 -materi
group_materi_density 0 1.
group_materi_expansion_volume 0 1.
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.
group_materi_memory 0 -updated_linear
control_timestep 0 1. 1.
post_point 1 0.5 0.5
target_item 1 -post_point_dof 1 -sigyy
target_value 1 -0.25 0.01
end_data
```

## Notes

- `db_records.cc` `db_records_initialize()` defines the one-value record. `check.cc` `check()`
  requires `condif_temperature` and `materi_velocity` in the initialization part.
- `materi.cc` `materi()` applies `dens = (1 - beta*T) * dens` after `get_materi_density()`, before
  the gravity force is assembled.
- `general.cc` `general()` applies the same reduction in its `-materi` branch, so the lumped mass
  of `materi_velocity` and the convective part use `rho0*(1 - beta*T)` as well. With gravity and
  inertia both scaled, a free-falling body has the same acceleration at any density.
- The temperature is the interpolated value at the integration point. There is no clamp for
  `beta*T >= 1`; a density of zero or below is not rejected.

## Differences with the Professional version

None known.

## See also

- [group_materi_expansion_linear](group_materi_expansion_linear.md)

## History

Earlier versions used the unreduced density for the momentum inertia and only the gravity force
followed `rho0*(1 - beta*T)`.
