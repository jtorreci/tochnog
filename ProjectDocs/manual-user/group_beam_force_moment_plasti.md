# group_beam_force_moment_plasti

Defines ideally plastic force and moment limits at the two ends of beam elements.

**Status:** complete

## Description

Each beam end receives six nonnegative limits in local beam axes: axial force, two shear forces, torsion and
two bending moments. When a limit is reached, the corresponding end force or moment is held at that value;
unloading is elastic. A zero limit creates an initially released component. There is no hardening and no
interaction surface between different force components.

The bending and shear limits are applied together so that element equilibrium is retained. Axial limits have
no effect in a beam-only model because axial deformation belongs to a truss element; combine beam and truss
behavior when axial stiffness is needed.

## Syntax

```
group_beam_force_moment_plasti group fx1 fy1 fz1 mx1 my1 mz1 fx2 fy2 fz2 mx2 my2 mz2
```

The first six values apply at the first element node and the last six at the second node, all in local axes.

## Parameters

| Parameter | Meaning |
|---|---|
| `group` | Integer beam element-group index. |
| `fx1`, `fx2` | Nonnegative axial-force limits at ends 1 and 2. They do not add axial stiffness to a beam. |
| `fy1`, `fy2`, `fz1`, `fz2` | Nonnegative local shear-force limits. Element equilibrium also involves the end moments and length. |
| `mx1`, `mx2` | Nonnegative torsional-moment limits. |
| `my1`, `my2`, `mz1`, `mz2` | Nonnegative bending-moment limits about the local y and z axes. |

There are no default limits. Omitting the record leaves the beam elastic. Negative values are rejected.

## Example

A single cantilever has a bending limit `mz1 = mz2 = 1`; all other limits are large. The applied transverse
load remains below the plastic limit.

```tochnog
echo -no
number_of_space_dimensions 3
materi_velocity
materi_displacement
beam_rotation
end_initia
node 1 0 0 0
node 2 1 0 0
element 1 -beam 1 2
group_type 0 -beam
group_beam_young 0 1
group_beam_shear 0 1
group_beam_inertia 0 1 1 1
group_beam_memory 0 -total_linear
group_beam_force_moment_plasti 0 1e10 1e10 1e10 1e10 1e10 1 1e10 1e10 1e10 1e10 1e10 1
bounda_dof 0 1 -velx -vely -velz -rotx -roty -rotz
bounda_dof 1 2 -velx -velz -rotx -roty
bounda_force 2 2 -vely
bounda_time 2 0.1
control_timestep 10 1. 1.
control_timestep_iterations 10 20
end_data
```

Inspect `element_beam_force_moment` for the local end forces and moments.

## Notes

Plastic hinges can form only at element nodes. Refine the mesh where an interior hinge is expected, and use
enough `control_timestep_iterations` when the tangent stiffness changes. `db_records.cc` defines the twelve
values and `beam.cc` `beam_plastic_hinges()` performs the return.

## Differences with the Professional version

- [BEAM-PLASTIC-HINGE](../DIVERGENCES-PROFESSIONAL.md): this program performs an equilibrium-preserving return
  and updates later tangent stiffness for plastic hinges. The Professional clips end-force components while
  retaining elastic stiffness, which can leave the element out of equilibrium.

## See also

- [group_beam_direction_z](group_beam_direction_z.md)
- `control_timestep_iterations`
