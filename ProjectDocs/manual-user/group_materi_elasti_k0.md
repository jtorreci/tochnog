# group_materi_elasti_k0

Coefficient of earth pressure at rest: Poisson ratio consistent with a given K0, activated by a
control switch.

**Status:** complete

## Description

`group_materi_elasti_k0` gives the at-rest earth pressure coefficient `K0` of a material group. When
`control_materi_elasti_k0` is set to `-yes` for the control index of the current step, the Poisson
ratio used in the elastic law is replaced by the value consistent with `K0`:

```
nu = K0 / (1 + K0)
```

This follows from `K0 = nu / (1 - nu)`. In a laterally confined column or an oedometer the resulting
lateral to axial stress ratio is `sigma_lateral / sigma_axial = K0`. The combination is convenient
to generate an initial at-rest stress state under gravity; to return to the normal Poisson ratio in
the following steps, drop the control switch or set it to `-no` for the later control index.

The override affects the Poisson ratio of the group's elastic law when it is built:

- `group_materi_elasti_young` (also with `group_materi_elasti_young_user`),
- [group_materi_elasti_young_power](group_materi_elasti_young_power.md),
- [group_materi_elasti_hardsoil](group_materi_elasti_hardsoil.md), where the K0 ratio replaces both
  `nu50` and `nuur`.

With `group_materi_elasti_young` and `group_materi_elasti_young_power` the K0 ratio also applies
when no [group_materi_elasti_poisson](group_materi_elasti_poisson.md) record exists. Other branches
that read the Poisson record, such as `group_materi_elasti_young_polynomial`, do not apply the K0
ratio. If `K0` is larger than 0.95, the value 0.95 is used.

## Syntax

```
group_materi_elasti_k0 index K0
control_materi_elasti_k0 control_index -yes
```

`group_materi_elasti_k0` has one floating-point value per element group.
`control_materi_elasti_k0` is a control switch with index `control_index` and the value `-yes` or
`-no`; it is read at the control index of the current step, so it belongs to the same index as the
matching `control_timestep`.

## Parameters

| Record | Parameter | Meaning |
|---|---|---|
| `group_materi_elasti_k0` | `index` | Integer element-group index. |
| `group_materi_elasti_k0` | `K0` | Coefficient of earth pressure at rest; the Poisson ratio becomes `K0/(1+K0)`, with `K0` capped at `0.95`. |
| `control_materi_elasti_k0` | `control_index` | Control index of the step (same index as `control_timestep`). |
| `control_materi_elasti_k0` | switch | `-yes` activates the K0 ratio; `-no` or an absent record leaves the normal Poisson ratio. |

## Example

A laterally confined element with `E = 1000`, `poisson = 0.3`, `K0 = 0.5` and the switch set to
`-yes` at control index 0. The K0 ratio is `nu = 0.5/1.5 = 1/3`, and the check reads `sigxx = -0.75`
and `sigyy = -1.5` at the post point. Without the switch the same input gives `sigxx = -0.5769` and
`sigyy = -1.3462`.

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
control_materi_elasti_k0 0 -yes
control_timestep 0 0.05 0.5
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_memory 0 -updated_without_rotation
group_materi_elasti_young 0 1000
group_materi_elasti_poisson 0 0.3
group_materi_elasti_k0 0 0.5
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
post_point 1 0.5 0.5
target_item 1 -post_point_dof 1 -sigxx
target_value 1 -0.75 0.02
target_item 2 -post_point_dof 1 -sigyy
target_value 2 -1.5 0.02
end_data
```

## Notes

- `db_records.cc` `db_records_initialize()` defines `group_materi_elasti_k0` (floating point, one
  value) and `control_materi_elasti_k0` (integer control switch, one value). `check.cc` `check()`
  requires `materi_stress` and `materi_velocity` for `group_materi_elasti_k0`.
- `stress.cc` `set_stress()` reads the control index with `db_get_if_exists` on `ICONTROL`, then the
  switch `CONTROL_MATERI_ELASTI_K0` at that index; when the switch is `-yes` and the group has a
  `group_materi_elasti_k0` record, the ratio is applied in the Young, Young-power and Hardening-Soil
  branches. The value of `group_materi_elasti_k0` is capped at 0.95.
- `elasti.cc` `C_matrix()` builds the elastic matrix from the resulting Young modulus and Poisson
  ratio.
- The record needs no other elastic record to exist, but it has no effect unless one of the branches
  listed above builds the matrix.

## Differences with the Professional version

None known.

## See also

- [group_materi_elasti_poisson](group_materi_elasti_poisson.md)
- [group_materi_elasti_young_power](group_materi_elasti_young_power.md)
- [group_materi_elasti_hardsoil](group_materi_elasti_hardsoil.md)
- [control_timestep](control_timestep.md)

## History

Earlier versions honored `control_materi_elasti_k0` only at control index 0, so a switch at another
index was silently ignored. The control is now read at the control index of the step, and the K0
ratio also applies when `group_materi_elasti_poisson` is absent and with
`group_materi_elasti_hardsoil`.
