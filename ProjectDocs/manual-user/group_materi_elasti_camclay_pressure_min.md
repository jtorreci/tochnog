# group_materi_elasti_camclay_pressure_min

Lower limit of the pressure used in the Cam-Clay bulk modulus.

**Status:** complete

## Description

`group_materi_elasti_camclay_pressure_min` sets a minimum value for the pressure that enters the
bulk modulus of the Cam-Clay elastic law,

```
K = (1 + e) * p / kappa
```

with `e` the void ratio and `kappa` the Cam-Clay swelling index. When the current pressure is below
`pressure_min`, the calculation of `K` uses `pressure_min` instead. The clamp is useful when the
pressure approaches zero or becomes tensile: without it, `K` tends to zero as the pressure falls and
turns negative in tension, which makes the elastic matrix nearly singular.

The record is a modifier of the Cam-Clay elastic records `group_materi_elasti_camclay_g` and
`group_materi_elasti_camclay_poisson`. It does not change the stress state; only the bulk modulus
uses the clamped value.

## Syntax

```
group_materi_elasti_camclay_pressure_min index pressure_min
```

`index` is the element-group index and `pressure_min` is one floating-point value.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `pressure_min` | Minimum pressure used in `K = (1+e) p/kappa`, in the same pressure units as the model. |

## Example

A confined compression of one element with Cam-Clay elasticity (`G = 1000`), `kappa = 0.02`,
initial void ratio `e = 0.5`, initial pressure `p = 0.001` and `pressure_min = 10`. The clamped bulk
modulus is `K = 1.5 * 10 / 0.02 = 750`. The check reads `sigxx = -0.0093333` and
`sigyy = -0.2093333` at the post point.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_strain_total
materi_strain_plasti
materi_stress
materi_plasti_camclay_history
end_initia
bounda_time 0 0 0 100 0
bounda_time 1 0 0 100 0
bounda_time 2 0 -0.002 100 -0.002
bounda_time 3 0 0 100 0
bounda_unknown 0 -ra 1 3 -ra -velx
bounda_unknown 1 -ra 1 2 -ra -vely
bounda_unknown 2 -ra 3 4 -ra -vely
bounda_unknown 3 -ra 2 4 -ra -velx
control_timestep 4 0.05 0.05
control_timestep_iterations 4 8
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_memory 0 -updated_without_rotation
group_materi_elasti_camclay_g 0 1000
group_materi_elasti_camclay_pressure_min 0 10
group_materi_plasti_camclay 0 0.8 0.02 0.2
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
post_point 1 0.5 0.5
control_reset_dof 1 -sigxx -sigyy -sigzz
control_reset_value_constant 1 -0.001
control_reset_dof 2 -cchis0
control_reset_value_constant 2 0.5
control_reset_dof 3 -cchis1
control_reset_value_constant 3 100.
target_item 1 -post_point_dof 1 -sigxx
target_value 1 -0.0093333 0.002
target_item 2 -post_point_dof 1 -sigyy
target_value 2 -0.2093333 0.02
end_data
```

## Notes

- `db_records.cc` `db_records_initialize()` defines the one-value record. `check.cc` `check()`
  requires `materi_stress` and at least one of `materi_history_variables` and
  [materi_plasti_camclay_history](materi_plasti_camclay_history.md).
- `stress.cc` `set_stress()` applies the clamp in the Cam-Clay elastic block, which runs when
  `group_materi_elasti_camclay_g` or `group_materi_elasti_camclay_poisson` exists in the group. The
  block reads `kappa` from `group_materi_plasti_camclay` (or from
  [group_materi_plasti_camclay_incremental](group_materi_plasti_camclay_incremental.md) when the
  former is absent) and the void ratio from the history variable `cchis0`.
- The record has no effect in a group without a Cam-Clay elastic record.
- The initial void ratio and preconsolidation pressure can be set with
  [control_reset_dof](control_reset_dof.md) and `control_reset_value_constant` on `cchis0` and
  `cchis1`, as in the example.

## Differences with the Professional version

None known.

## See also

- [materi_plasti_camclay_history](materi_plasti_camclay_history.md)
- [group_materi_plasti_camclay_incremental](group_materi_plasti_camclay_incremental.md)
- [control_reset_dof](control_reset_dof.md)
