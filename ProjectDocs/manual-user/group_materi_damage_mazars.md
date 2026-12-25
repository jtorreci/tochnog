# group_materi_damage_mazars

Defines the six parameters of the isotropic Mazars damage law.

**Status:** complete

## Description

The Mazars law represents loss of stiffness in concrete-like materials. Positive principal elastic strains
drive an equivalent strain. Below `eps0` the material remains elastic; above it, separate exponential laws
evaluate tensile and compressive damage and combine them with the weighting exponent `beta`.

Damage is stored as material history and cannot decrease. The stress is scaled by `1 - d`, where `d = 0` is
the undamaged state and `d = 1` is complete loss of stiffness. Enable `materi_damage` to retain this state and
`materi_strain_elasti`, `materi_strain_total` and `materi_stress` when the corresponding output is required.

## Syntax

```
group_materi_damage_mazars group eps0 at bt ac bc beta
```

Angles are not involved; all six values are floating-point model parameters in a consistent unit system.

## Parameters

| Parameter | Meaning |
|---|---|
| `group` | Integer material element-group index. |
| `eps0` | Dimensionless damage-threshold strain. Values below it produce no new damage. |
| `at` | Dimensionless tensile damage coefficient. |
| `bt` | Tensile exponential rate, in inverse strain units. |
| `ac` | Dimensionless compressive damage coefficient. |
| `bc` | Compressive exponential rate, in inverse strain units. |
| `beta` | Dimensionless exponent controlling the tension/compression combination. |

The law is inactive when the record is absent; its six values have no individual defaults.

## Example

A one-dimensional bar is stretched beyond the damage threshold. Damage evolves only during control index 0;
the second control index holds it fixed.

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_strain_elasti
materi_strain_total
materi_stress
materi_damage
end_initia
node 1 0
node 2 1
element 1 -bar2 1 2
group_type 0 -materi
group_materi_elasti_young 0 23400.e6
group_materi_damage_mazars 0 2.6e-4 1. 15000. 1.2 649. 1.05
group_materi_memory 0 -total_linear
bounda_dof 0 1 -velx
bounda_time 0 0. 0. 100. 0.
bounda_dof 1 2 -velx
bounda_time 1 0. 1. 100. 1.
control_timestep 0 1.e-5 3.e-4
control_timestep 1 1.e-5 3.e-4
materi_damage_apply -no
control_materi_damage_apply 0 -yes
target_item 0 -node_dof 2 -dam
target_value 0 0.451188 1.e-5
end_data
```

The target check reads the scalar damage variable `dam` at the loaded node.

## Output

The `materi_damage` field contains the irreversible damage history. Constitutive updates use the
integration-point value; nodal output is recovered from those values.

## Notes

`db_records.cc` defines the six-value record. `damage.cc` `damage()` computes the equivalent strain and the
new damage, and `stress.cc` `set_stress()` applies the stiffness reduction.

## Differences with the Professional version

- [Mazars equivalent strain](../DIVERGENCES-PROFESSIONAL.md): this program forms equivalent strain from the Euclidean norm of the
  positive principal elastic strains. The Professional uses a different ordered accumulation, so results
  differ when two or three principal strains are positive, including combinations with plasticity.

## See also

- `materi_damage`
- `control_materi_damage_apply`
