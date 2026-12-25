# group_interface_materi_expansion_normal

Defines the thermal expansion coefficient in the thickness direction of an interface.

**Status:** complete

## Description

The coefficient multiplies the interface temperature and temperature increments. The mechanical normal
strain used by the interface constitutive laws is the accumulated normal strain minus the total thermal
strain. A temperature increase therefore increases the compression (or reduces the tension) of an
interface whose opening is restrained. Temperature is averaged over the nodes on both sides of the
interface.

This record has an effect only when `condif_temperature` is active. It does not define tangential thermal
expansion.

## Syntax

```
group_interface_materi_expansion_normal group alpha_n
```

## Parameters

| Parameter | Meaning |
|---|---|
| `group` | Integer interface element-group index. The group must be marked with `group_interface`. |
| `alpha_n` | Floating-point normal thermal expansion coefficient per unit temperature. The sign is used as supplied; there is no default expansion when the record is absent. |

## Example

Two restrained blocks share a heated interface. The interface has stiffness 1000 and normal expansion
coefficient 0.0001; a temperature increase of 10 produces thermal strain 0.001.

```tochnog
echo -no
number_of_space_dimensions 2
derivatives
materi_velocity
materi_velocity_integrated
materi_strain_total
materi_stress
condif_temperature
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
node 5 2 0
node 6 3 0
node 7 2 1
node 8 3 1
element 1 -quad4 1 2 3 4
element 2 -quad4 2 4 5 7
element 3 -quad4 5 6 7 8
element_group 1 0
element_group 2 10
element_group 3 0
group_type 0 -materi -condif
group_type 10 -materi -condif
group_materi_density 0 1
group_materi_elasti_young 0 1000000
group_materi_elasti_poisson 0 0
group_materi_memory 0 -updated_without_rotation
group_materi_memory 10 -updated_without_rotation
group_condif_capacity 0 0
group_condif_conductivity 0 0.1
group_condif_density 0 1
group_condif_flow 0 0 0
group_interface 10 -yes
group_interface_materi_elasti_stiffness 10 1000 1000 1000
group_interface_materi_expansion_normal 10 0.0001
bounda_dof 0 -ra 1 3 -ra -velx
bounda_dof 1 -ra 6 8 -ra -velx
bounda_dof 2 -ra 1 2 3 4 5 6 7 8 -ra -temp
bounda_time 2 0 10 100 10
control_timestep 0 0.1 0.1
options_convection -no
options_inertia -no
options_stabilization -static
post_point 1 0.5 0.5
target_item 1 -post_point_dof 1 -sigxx
target_value 1 -0.998004 0.1
end_data
```

The target check observes compressive stress caused by restrained thermal expansion.

## Notes

The registration is in `db_records.cc`. `interface.cc` `interface()` reads the coefficient and applies both the
total thermal correction and its step increment; `check.cc` checks the interface group requirements.

## Differences with the Professional version

None known.

## See also

- `group_interface_materi_elasti_stiffness`
- `condif_temperature`
