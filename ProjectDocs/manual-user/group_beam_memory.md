# group_beam_memory

Selects whether the beams of an element group follow the deformation of the model.

**Status:** complete

## Description

A beam can be computed in the geometry it had at the start of the calculation, or in the
deformed geometry it has at the beginning of every step. This record selects which of
the two the beams of a group use.

With `-total_linear` the local axes and the length are the initial ones for the whole
calculation. The response is geometrically linear: a cantilever with a prescribed tip
displacement `v` gets a tip force `3 E Izz v / L^3` and a fixed-end moment `3 E Izz v / L^2`.

With `-updated` the local axes and the beam length are taken from the deformed geometry
of the step start, and the local end forces of the previous steps are kept.
Within one step the axes do not move, so a single step gives the same result as
`-total_linear`; over several steps the beam follows large rotations. Inputs that relied
on the old default `-updated` must name it.

`-updated_linear` and `-updated_without_rotation` select the linear behaviour: both are
accepted and behave as `-total_linear`.

The record requires `materi_velocity_integrated` or `materi_displacement`, and the
initialization record `beam_rotation`. For the classic 2D beam the value decides whether
it takes the initial or the deformed coordinates, in its own rotation scheme.

## Syntax

    group_beam_memory <group> -total_linear
    group_beam_memory <group> -updated
    group_beam_memory <group> -updated_linear
    group_beam_memory <group> -updated_without_rotation

`<group>` is the element group.

## Parameters

| Parameter | Meaning |
|---|---|
| `group` | Element group, integer index of the record. No default. |
| `-total_linear` | Local axes and length from the initial geometry. Default when the record is absent. |
| `-updated` | Local axes and length from the deformed geometry of the step start; the local end forces accumulate. |
| `-updated_linear` | Same behaviour as `-total_linear`. |
| `-updated_without_rotation` | Same behaviour as `-total_linear`. |

Any other value is an input error. There is no numeric range.

## Example

A 3D cantilever of length 1, `E = 2`, `Izz = 4`, with the tip displacement in y
prescribed to 0.01 in one step:

```tochnog
(
3D cantilever with the updated beam memory, one step.
)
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
group_beam_young 0 2
group_beam_shear 0 0.5
group_beam_inertia 0 1 4 1
group_beam_memory 0 -updated
bounda_dof 0 1 -velx -vely -velz -rotx -roty -rotz
bounda_dof 2 2 -velx -velz -rotx -roty
bounda_dof 1 2 -vely
bounda_time 1 0.01
control_timestep 0 1. 1.
end_data
```

`element_beam_force_moment` gives the shear force 0.24 = `3 E Izz v / L^3` and the
fixed-end moment -0.24; one step of `-updated` equals the linear result.

## Output

- `element_beam_force_moment`: the end forces and moments in the local axes, carried
  from step to step.
- `element_beam_direction`: the local axes of the last step.

## Notes

- The record is read in `beam.cc`, in `beam_2d()` and in `beam_local()`. The metadata is
  in `db_records.cc`.
- With `materi_velocity_integrated` and a mesh that follows the material, the initial
  coordinates are reduced by the accumulated velocity before the axes are built.
- For a group with `group_beam_force_moment_plasti` the 2D beam also uses `beam_local()`.

## Differences with the Professional version

- The Professional version stops with `materi_displacement should not be initialised.`
  for `-updated` with `materi_displacement`, because it requires
  `materi_velocity_integrated`; the GNU computes the updated beam. Id:
  `BEAM-MEMORY-UPDATED`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [group_beam_direction_z](group_beam_direction_z.md)
- [group_beam_inertia](group_beam_inertia.md)
