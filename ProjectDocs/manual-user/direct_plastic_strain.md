# direct_plastic_strain

Direct stress cutoffs update plastic strain and yield-value output as well as stress.

**Status:** complete

## Description

The direct tension, compression and Mohr–Coulomb laws modify a trial stress directly. To keep the output
kinematically consistent, the stress correction is also converted to a plastic-strain increment with the
elastic stiffness of the material group. The corresponding elastic strain is reduced by the same increment.
`materi_plasti_f` receives the yield value associated with the final stress; after a completed cutoff that
value is zero.

Declare `materi_strain_plasti` and `materi_plasti_f` in the initialization part when these results are needed.
There is no separate `direct_plastic_strain` input record.

## Syntax

```
materi_strain_plasti
materi_plasti_f
```

These initialization records enable the output fields used by the direct laws.

## Parameters

| Parameter | Meaning |
|---|---|
| `materi_strain_plasti` | Enables `epp*` plastic-strain output. Tensor shear components are stored. |
| `materi_plasti_f` | Enables the scalar `f` yield-value output. |

## Example

A plane-strain element is stretched in the x direction and has a tensile stress limit of 0.001. The target
checks demonstrate both the stress cutoff and the resulting plastic strain.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_strain_total
materi_strain_elasti
materi_strain_plasti
materi_plasti_f
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 1.
group_materi_elasti_poisson 0 0.25
group_materi_memory 0 -total_linear
group_materi_plasti_tension_direct 0 1.e-3
bounda_dof 0 1 -velx
bounda_time 0 0 0 1 0.0 100 0.0
bounda_dof 1 1 -vely
bounda_time 1 0 0 1 0 100 0
bounda_dof 2 2 -velx
bounda_time 2 0 0 1 0.002 100 0.002
bounda_dof 3 2 -vely
bounda_time 3 0 0 1 0 100 0
bounda_dof 4 3 -velx
bounda_time 4 0 0 1 0.0 100 0.0
bounda_dof 5 3 -vely
bounda_time 5 0 0 1 0 100 0
bounda_dof 6 4 -velx
bounda_time 6 0 0 1 0.002 100 0.002
bounda_dof 7 4 -vely
bounda_time 7 0 0 1 0 100 0
control_timestep 0 1.0 1.
target_item 0 -node_dof 1 -sigxx
target_value 0 1.e-3 1.e-12
target_item 1 -node_dof 1 -eppxx
target_value 1 1.4e-3 1.e-12
target_item 2 -node_dof 1 -f
target_value 2 0. 1.e-12
end_data
```

The checks expect `sigxx = 0.001`, `eppxx = 0.0014` and `f = 0`.

## Output

The direct laws write the plastic-strain correction through the material state used for `materi_strain_plasti`
and update `materi_plasti_f`. Elements without a yield law report zero for `f` when this field is enabled.

## Notes

The stress and strain updates are implemented in `stress.cc` `set_stress()` and the direct-law routines
`materi_direct_full_mc()`, `materi_direct_cutoff()`, `materi_direct_principal_cap()` and
`direct_plastic_strain()` are in the same file; the output fields are registered in
`db_records.cc`.

## Differences with the Professional version

- [Direct-cutoff shear strain](../DIVERGENCES-PROFESSIONAL.md): this program stores tensor shear plastic strain, `dsig_xy / (2G)`.
  The Professional stores twice that value for a direct shear cutoff. Normal components use the same tensor
  convention in both programs.

## See also

- `group_materi_plasti_tension_direct`
- [group_materi_plasti_mohr_coul_direct](group_materi_plasti_mohr_coul_direct.md)
