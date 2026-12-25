# group_materi_viscosity

Gives an element group a linear (Newtonian) viscosity.

**Status:** complete

## Description

`group_materi_viscosity` is the dynamic viscosity `nu` of a group that
behaves as a viscous fluid or as a creeping solid. The viscous stress is

```
sigma_visc = 2 * nu * D
```

where `D` is the rate-of-deformation tensor, the symmetric gradient of the
velocity of the integration point. The viscous stress is added to the
stress of the material model of the group.

The record is read in `general()` (`general.cc`), which assembles the
diffusion part of the element, and in `viscous_stress()` (`viscosit.cc`),
which computes the viscous stress.

Two companion records complete the model:

- `group_materi_viscosity_heatgeneration -yes` computes the mechanical
  dissipation `2 * nu * (D:D)` per unit volume, which a coupled thermal
  analysis uses as a heat source;
- `group_materi_viscosity_user -yes` hands the viscosity to the user
  routine `user_viscosity()` (`user.cc`), so that it can depend on the
  temperature, the strain or the time.

Use the record for groundwater flow, for viscous interfaces, for the creep
of soft materials and for a fluid and a structure in the same analysis.

The group must be a material group, and the analysis must use a velocity
formulation: `materi_velocity` in the initialization part. The record
`control_materi_viscosity_apply -no` switches the viscosity off for the
time steps of that control index.

## Syntax

```
group_materi_viscosity <index> <nu>
group_materi_viscosity_heatgeneration <index> -yes|-no
group_materi_viscosity_user <index> -yes|-no
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Element group index. The group must exist and be a material group. |
| `nu` | Dynamic viscosity, in stress times time. Without the record the viscosity of the group is 0. |
| `switch` | `-yes` or `-no` for the companion records. |

## Example

A one-dimensional bar of a viscous material, stretched at a constant rate
of 1 per unit time:

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_stress
end_initia
node 1 0.
node 2 1.
element 1 -bar2 1 2
bounda_dof 0 1 -velx
bounda_time 0 0. 0. 1. 0.
bounda_dof 1 2 -velx
bounda_time 1 0. 1. 1. 1.
group_type 0 -materi
group_materi_memory 0 -updated_linear
group_materi_density 0 1.
group_materi_viscosity 0 1.
control_timestep 0 1. 1.
target_item 0 -node_dof 2 -sigxx
target_value 0 2. 1.e-8
end_data
```

The axial stress of the bar is `sigxx` = 2, which is the viscous stress
`2 * nu * D` with a viscosity of 1 and a velocity gradient of 1 per unit
length.

## Notes

- The user viscosity path requires the routine `user_viscosity()` in
  `user.cc` to be written; the body that ships with the program only
  reports that the routine is not programmed and stops the run.

## Differences with the Professional version

No known differences. The viscous stress of the GNU is the one of the
manual of the Professional: `sigma_visc = 2 * nu * D` with `D` the
symmetric gradient of the velocity.

## See also

- [group_materi_stokes](group_materi_stokes.md)
- [convection_apply](convection_apply.md)
