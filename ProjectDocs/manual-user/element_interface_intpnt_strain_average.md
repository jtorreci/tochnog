# element_interface_intpnt_strain_average

Alias of the interface-element average strain output `element_interface_strain_average`.

**Status:** Professional alias

## Description

This name is accepted as an alias for `element_interface_strain_average`. The output contains the arithmetic
mean of the accumulated relative displacement over the interface integration points. Components are ordered
as normal strain and tangential strain, with a second tangential component in three dimensions. Tangential
relative displacement is divided by two before it is stored.

Use the canonical name in new inputs. The record is produced by interface elements; it is not a material input
record.

## Syntax

```
target_item index -element_interface_intpnt_strain_average element component
```

A `target_value` record may follow the `target_item` to check the result. The canonical record name can be used
in the same position.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer target index shared with an optional `target_value`. |
| `element` | One-based interface element number. |
| `component` | Zero-based component: 0 normal, 1 first tangential, 2 second tangential in 3D. |

## Example

Two solid elements share an interface. The top block moves horizontally while its normal opening remains
below the interface opening tolerance.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0. 0.
node 2 1. 0.
node 3 0. 1.
node 4 1. 1.
node 5 0. 2.
node 6 1. 2.
element 1 -quad4 1 2 3 4
element 2 -quad4 3 4 5 6
element 3 -bar2 3 4
element_group 1 0
element_group 2 1
element_group 3 10
group_type 0 -materi
group_type 1 -materi
group_type 10 -materi
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.
group_materi_memory 0 -total_linear
group_materi_elasti_young 1 1000.
group_materi_elasti_poisson 1 0.
group_materi_memory 1 -total_linear
group_interface 10 -yes
group_interface_materi_elasti_stiffness 10 1000. 1000.
group_interface_materi_plasti_tension_direct 10 0.5
group_interface_materi_memory 10 -total_linear
control_mesh_convert 0 -yes
bounda_dof 0 -ra 1 2 -ra -velx -vely
bounda_dof 1 -ra 5 6 -ra -velx
bounda_time 1 0. 0. 1. 0.01
bounda_dof 2 -ra 5 6 -ra -vely
bounda_time 2 0. 0. 1. 5.e-12
control_timestep 0 0.1 1.
target_item 0 -element_interface_intpnt_strain_average 3 0
target_value 0 9.1667e-13 1.e-15
target_item 1 -element_interface_intpnt_strain_average 3 1
target_value 1 0.000305556 1.e-9
end_data
```

The two target checks read the normal and tangential average strains through the alias.

## Output

One value per active component is stored for each interface element. `interface.cc` computes the values and
`print_gm.cc` can include them in GiD output.

## Notes

The alias mapping is in `database.cc` `db_number()`. `db_records.cc` registers the canonical variable-length
output record, and `interface.cc` `interface()` writes it.

## Differences with the Professional version

None known for the averaged values. See [non-average interface GiD views](../DIVERGENCES-PROFESSIONAL.md)
for the separate view-name difference.

## See also

- [element_interface_intpnt_stress_average](element_interface_intpnt_stress_average.md)
- [group_interface](group_interface.md)
