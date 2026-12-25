# element_truss_strain

Stores the total axial strain of each truss element.

**Status:** complete

## Description

The value is the current length minus the initial length, divided by the initial length. It includes both
mechanical and thermal elongation. The companion `element_truss_strain_temperature` accumulates the thermal
part, computed from `group_truss_expansion` and the temperature increment.

Both records are output records with one value per truss element; no separate initialization keyword is
required.

## Syntax

```
target_item index -element_truss_strain element 0
```

Use `-element_truss_strain_temperature` in the same position to read the thermal part. A `target_value` with
the same index can check either result.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer target index shared with an optional `target_value`. |
| `element` | One-based truss element number. |
| `0` | Component zero; each strain record contains one dimensionless floating-point value. |

## Example

The free end moves by 0.01 while the temperature rises by 10. With expansion coefficient 0.001, thermal and
total strain are both 0.01, so the mechanical force is zero.

```tochnog
echo -no
number_of_space_dimensions 2
condif_temperature
materi_velocity
materi_displacement
end_initia
node 1 0 0
node 2 1 0
element 1 -truss 1 2
group_type 0 -truss
group_truss_area 0 1.
group_truss_elasti_young 0 100.
group_truss_expansion 0 0.001
bounda_dof 1 1 -velx -vely
bounda_dof 2 2 -velx
bounda_time 2 0.01
bounda_dof 3 2 -vely
bounda_dof 4 -ra 1 2 -ra -temp
bounda_time 4 10.
control_timestep 0 1. 1.
target_item 0 -element_truss_strain 1 0
target_value 0 0.01 1.e-10
target_item 1 -element_truss_strain_temperature 1 0
target_value 1 0.01 1.e-10
end_data
```

The target checks read the total and thermal strains.

## Output

`element_truss_strain` and `element_truss_strain_temperature` each store one floating-point value per truss
element after the element update.

## Notes

The records are registered in `db_records.cc`. `truss.cc` `truss()` computes current length, total strain and
accumulated thermal strain.

## Differences with the Professional version

None known for these output records. The related force-diagram behavior is listed separately as
[TRUSS-DIAGRAM-THERMAL](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [group_truss_expansion](group_truss_expansion.md)
- [group_truss_elasti_elongation_force_diagram](group_truss_elasti_elongation_force_diagram.md)
