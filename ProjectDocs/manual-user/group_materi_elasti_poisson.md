# group_materi_elasti_poisson

Constant Poisson ratio of the isotropic linear elastic law.

**Status:** complete

## Description

`group_materi_elasti_poisson` gives the constant Poisson ratio of a material group. It is read by
the isotropic linear elastic law built from a Young modulus, normally `group_materi_elasti_young`
or [group_materi_elasti_young_power](group_materi_elasti_young_power.md), and is used together with
it.

For a nearly incompressible material use a value slightly below 0.5, for example 0.4999. When the
record is absent the Poisson ratio keeps its local default of 0 in `stress.cc` `set_stress()`. A
record for a group that no element uses is ignored.

## Syntax

```
group_materi_elasti_poisson index poisson
```

One record per element group with one floating-point value.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `poisson` | Dimensionless Poisson ratio. |

The record has no default value. A value of exactly 0.5, exactly 1 or exactly -1 stops the run in
the input check for a group that an element uses:

```
Error, illegal poisson ratio detected.
group_materi_elasti_poisson index : <index>
```

Other values are accepted, also outside the usual range `-1 < poisson < 0.5`; for example 0 and 0.6
run as they do in the Professional.

## Example

A laterally confined plane-strain element with `E = 1000` and `poisson = 0.3` is compressed by
0.001 in ten steps. The check reads `sigxx = -0.5769` and `sigyy = -1.3462` at the post point.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_stress
end_initia
bounda_time 0 0 0 100 0
bounda_time 1 0 0 100 0
bounda_time 2 0 0 100 0
bounda_time 3 0 -0.002 100 -0.002
bounda_unknown 0 -ra 1 3 -ra -velx
bounda_unknown 1 -ra 2 4 -ra -velx
bounda_unknown 2 -ra 1 2 -ra -vely
bounda_unknown 3 -ra 3 4 -ra -vely
control_timestep 0 0.05 0.5
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_memory 0 -updated_without_rotation
group_materi_elasti_young 0 1000
group_materi_elasti_poisson 0 0.3
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
post_point 1 0.5 0.5
target_item 1 -post_point_dof 1 -sigxx
target_value 1 -0.5769 0.02
target_item 2 -post_point_dof 1 -sigyy
target_value 2 -1.3462 0.02
end_data
```

## Notes

- `db_records.cc` `db_records_initialize()` defines the one-value record. `check.cc` `check()`
  requires `materi_stress` and `materi_velocity`.
- `check.cc` `check_elasti_poisson()` performs the input check on the exact values 0.5, 1 and -1.
  It looks only at the value of the record: a used group still stops on one of these values when
  another record or a control switch would replace the ratio, for example
  [group_materi_elasti_poisson_power](group_materi_elasti_poisson_power.md) or
  [group_materi_elasti_k0](group_materi_elasti_k0.md).
- `stress.cc` `set_stress()` reads the value; `elasti.cc` `C_matrix()` builds the isotropic matrix
  from the Young modulus and the Poisson ratio. With `group_materi_membrane -yes`, `C_matrix()`
  builds the plane-stress matrix from the same two values.
- A Poisson ratio of -1 would divide the shear modulus `E / (2 (1 + nu))` by zero, so there is no
  elastic stiffness for it.

## Differences with the Professional version

- [Poisson ratio minus one](../DIVERGENCES-PROFESSIONAL.md): this program stops with
  `Error, illegal poisson ratio detected.` for `poisson = -1`, as it does for 0.5 and 1. The
  Professional runs on with zero stresses. The stops for 0.5 and 1 are the same in both programs.

## See also

- [group_materi_elasti_poisson_power](group_materi_elasti_poisson_power.md)
- [group_materi_elasti_young_power](group_materi_elasti_young_power.md)
- [group_materi_elasti_k0](group_materi_elasti_k0.md)
- [group_materi_membrane](group_materi_membrane.md)

## History

Earlier versions accepted 0.5, 1 and -1 and ran on, producing `nan` stresses; these three values now
stop the run in the input check, and the stops for 0.5 and 1 follow the Professional.
