# materi_elasti_young_power_apply

Switch that turns the pressure dependence of `group_materi_elasti_young_power` off.

**Status:** complete

## Description

`materi_elasti_young_power_apply` is the switch of the pressure-dependent
Young modulus law `group_materi_elasti_young_power`. With `-no` the modulus is
the constant `E0` of that record in every time step: the pressure term
`E1 * (p/p1)^alpha` and the limits `E2` and `E3` are not used. With `-yes`, or
when the record is absent, the law is evaluated as usual. The switch is
convenient for checking a model with a linear modulus while the
`group_materi_elasti_young_power` record stays in the input file.

The manual name `materi_elasti_young_power_apply` is an alias of the record
`control_materi_elasti_young_power_apply`; both names write the same record
and the database prints the `control_` name. The record is indexed, and the
index is required: the unindexed form is an input error (`Illegal index`).

## Syntax

```
materi_elasti_young_power_apply index -yes|-no
control_materi_elasti_young_power_apply index -yes|-no
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | The `control_timestep` index whose time steps the switch applies to. Required. |
| `-yes` | The power law is evaluated. This is the default also when the record is absent. |
| `-no` | The modulus is the constant `E0` of the `group_materi_elasti_young_power` record. |

## Example

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_strain_total
materi_stress
end_initia
node 1  0
node 2  1
element 1  -bar2 1 2
group_type 0  -materi
group_materi_memory 0  -total_linear
group_materi_elasti_young_power 0  2.0 500. 0. 1.e9 1. 1.
control_timestep 0  0.1 1.
materi_elasti_young_power_apply 0 -no
bounda_dof 0  1 -velx
bounda_time 0  0.
bounda_dof 1  2 -velx
bounda_time 1  1.e-3
target_item 0 -node_dof 2 -sigxx
target_value 0 2.e-3 1.e-8
end_data
```

The bar is stretched to a strain of 1e-3 in ten steps. With the switch off
the modulus is `E0 = 2` and `sigxx` is `2 * 1e-3 = 2.e-3`. Look at the
`-sigxx` target; the same input with `-yes` reaches 1.85648e-3, because the
compressive pressure of the previous step lowers the modulus.

## Notes

- The law it switches is `E = E0 + E1 * (p/p1)^alpha` limited to
  `E2 <= E <= E3`, with the pressure `p = -(sigxx + sigyy + sigzz)/3`
  (positive in compression). The modulus is taken from the stress of the
  previous iteration, so a step that converges in one iteration uses the
  modulus of the pressure at the start of the step; the pressure effect shows
  from the second time step on.
- The gate is read at the index of the current time step only
  (`control_materi_gate_off()` in `general.cc`): a record of another index
  leaves the law active in this step.
- The input check `p1 > 0` runs also with the switch off: a
  `group_materi_elasti_young_power` record with `p1 <= 0` is an input error
  either way.
- Only the power law is switched: `group_materi_elasti_young_polynomial` and
  the other modulus laws are not affected.

## Differences with the Professional version

No known differences.

## See also

- [group_materi_elasti_young_power](group_materi_elasti_young_power.md)
