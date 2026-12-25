# group_materi_elasti_poisson_power

Pressure-dependent Poisson ratio following a power law.

**Status:** complete

## Description

`group_materi_elasti_poisson_power` makes the Poisson ratio of a material group a power law of the
pressure. With `p = -(sig11 + sig22 + sig33)/3`, positive in compression, the ratio is

```
nu = nu0 + nu1 * |p/p1|^alpha,   with  nu <= nu2
```

The pressure is taken from the stress at the start of the step. The record replaces the constant
ratio of [group_materi_elasti_poisson](group_materi_elasti_poisson.md); the Young modulus is the one
built by the group's Young record, normally `group_materi_elasti_young` or
[group_materi_elasti_young_power](group_materi_elasti_young_power.md). In a laterally confined
compression the lateral to axial stress ratio is `nu/(1-nu)` at the current ratio, so the law
controls how the lateral stress grows with the pressure.

## Syntax

```
group_materi_elasti_poisson_power index nu0 nu1 nu2 p1 alpha
```

One record per element group with five floating-point values. `p1` must be positive; a
non-positive `p1` stops the run with a data error.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `nu0` | Poisson ratio at zero pressure. |
| `nu1` | Pressure coefficient of the power law. |
| `nu2` | Upper limit; the evaluated ratio is capped at `nu2`. |
| `p1` | Reference pressure, larger than zero. |
| `alpha` | Exponent of the power law. |

The record has no default values. There is no lower limit on the evaluated ratio in the code.

## Example

A laterally confined plane-strain element with `E = 1000` and a constant `poisson = 0.3` that the
power law replaces: `nu0 = 0.2`, `nu1 = 0.1`, `nu2 = 0.5`, `p1 = 1` and `alpha = 1`, compressed by
0.0012 in 100 steps. The check reads `sigxx = -0.4389` and `sigyy = -1.4101` at the post point. The
self-consistent fixed point of the law (`nu = 0.4`, `p = 2`) would give `sigxx = -1.7143` and
`sigyy = -2.5714`; the incremental code stays below it because each step uses the stress of the
previous step.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_stress
end_initia
bounda_time 0 0 0 100 0
bounda_time 1 0 0 100 0
bounda_time 2 0 0 100 0
bounda_time 3 0 -0.0024 100 -0.0024
bounda_unknown 0 -ra 1 3 -ra -velx
bounda_unknown 1 -ra 2 4 -ra -velx
bounda_unknown 2 -ra 1 2 -ra -vely
bounda_unknown 3 -ra 3 4 -ra -vely
control_timestep 0 0.005 0.5
control_timestep_iterations 0 8
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_memory 0 -updated_without_rotation
group_materi_elasti_young 0 1000
group_materi_elasti_poisson 0 0.3
group_materi_elasti_poisson_power 0 0.2 0.1 0.5 1 1
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
post_point 1 0.5 0.5
target_item 1 -post_point_dof 1 -sigxx
target_value 1 -0.4389 0.005
target_item 2 -post_point_dof 1 -sigyy
target_value 2 -1.4101 0.005
end_data
```

## Notes

- `db_records.cc` `db_records_initialize()` defines the five-value record. `check.cc` `check()`
  requires `materi_stress` and `materi_velocity`.
- `stress.cc` `set_stress()` reads the record after the Young branches. It reads the current Young
  modulus (`young`), takes `p` from the stress at the start of the step, evaluates the ratio, clears
  `C` and `Cmem` and rebuilds them with `elasti.cc` `C_matrix()` for that Young modulus and ratio.
  A group without a Young record therefore gets a zero matrix.
- The constant `group_materi_elasti_poisson` record is read first and then replaced by the power
  law; its value does not enter the matrix.
- With `group_materi_elasti_young_power` the modulus is the power-law modulus of that record.

## Differences with the Professional version

None known.

## See also

- [group_materi_elasti_poisson](group_materi_elasti_poisson.md)
- [group_materi_elasti_young_power](group_materi_elasti_young_power.md)
- [group_materi_elasti_shear_factor](group_materi_elasti_shear_factor.md)

## History

Earlier versions added the power-law matrix to the constant-Poisson matrix, so the stiffness was
about twice the current value (the oedometer of the example gave `sigxx -1.4389` and
`sigyy -3.2924`). The power law now replaces the constant Poisson ratio.
