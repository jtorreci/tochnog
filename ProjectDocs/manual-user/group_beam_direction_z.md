# group_beam_direction_z

Sets the local z axis of the beams of an element group.

**Status:** complete

## Description

A beam element needs a local coordinate system: the local x axis along the beam, and two
axes perpendicular to it. This record gives the local z direction of every beam of one
group. The beam uses it from the first node to the second node as the local x axis, and
builds the local y axis as z cross x.

Two companion records set the same direction in another way: `element_beam_direction_z`
for one element, and `group_beam_direction_z_reference_point` for a group, where the local
z axis points from the beam midpoint to a given point (a useful form for a tunnel lining
whose beams should all point towards the tunnel axis). When more than one of the three
applies to a beam, `element_beam_direction_z` wins over `group_beam_direction_z`, which
wins over `group_beam_direction_z_reference_point`.

The beam then acts as a full 3D beam in its local axes: bending in the local x-y plane
with `E * Izz`, bending in the local x-z plane with `E * Iyy` and torsion about the local
x axis with `G * J`. `E` is `group_beam_young`, `G` is `group_beam_shear` and `Iyy Izz J`
is `group_beam_inertia`. Like every beam of this program it has no axial stiffness.
The local end forces and moments are stored in `element_beam_force_moment`, and the local
axes in [element_beam_direction](element_beam_direction.md).

Without one of the three records a 3D beam also uses the full 3D formulation, with a
default local z: global z, or global y when the beam runs along global z. The GNU-only
`group_beam_plane` replaces that default by the normal of the pair of global axes it
names; a beam along that normal stops with
`Error, the beam is perpendicular to its GROUP_BEAM_PLANE.`

In a 2D model the only translational dofs are `velx` and `vely` and the only rotation is
`rotz`. A z record still switches the beam to the local-axes formulation. With the local
z out of the plane and opposite to global z (for example `0 0 -1` for a beam along x) the
local y axis flips sign. With a z vector inside the plane (for example `0 1 0` for a beam
along x) the in-plane bending uses `Iyy` instead of `Izz`.

## Syntax

    group_beam_direction_z <group> <dir_z,x> <dir_z,y> <dir_z,z>

`<group>` is the element group. The three values are the local z direction in global
axes. The vector is projected on the plane perpendicular to the beam and normalized, so
it does not have to be a unit vector, but it must not be zero and it must be perpendicular
to the beam axis. The check uses the initial beam direction and the cosine tolerance
1e-3.

Companion records:

    group_beam_direction_z_reference_point <group> <point_x> <point_y> <point_z>
    element_beam_direction_z <element> <dir_z,x> <dir_z,y> <dir_z,z>

The reference point gives the vector from the beam midpoint to that point. A point on the
beam axis stops with
`Error, GROUP_BEAM_DIRECTION_Z_REFERENCE_POINT lies on the beam length axis.`

## Parameters

| Parameter | Meaning |
|---|---|
| `group` | Element group, integer index of the record. No default. |
| `dir_z,x`, `dir_z,y`, `dir_z,z` | Local z direction in global axes, three doubles, no unit. Range: not the zero vector and perpendicular to the beam axis within a cosine of 1e-3. Not normalized by the user. No default. |

## Example

A 3D cantilever of length 1 along x, `E = 1`, `G = 1`, `Iyy = 1`, `Izz = 4`, `J = 1`, tip
force 0.01 in y, local z along global z:

```tochnog
(
3D cantilever along x with the local beam z axis along global z.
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
group_beam_young 0 1
group_beam_shear 0 1
group_beam_inertia 0 1 4 1
group_beam_memory 0 -total_linear
group_beam_direction_z 0 0 0 1
bounda_dof 0 1 -velx -vely -velz -rotx -roty -rotz
bounda_dof 2 2 -velx
bounda_force 1 2 -vely
bounda_time 1 0.01
control_timestep 0 1. 1.
end_data
```

The tip displacement in y is `P L^3 / (3 E Izz) = 8.3333e-4`, and
`element_beam_direction` holds the identity matrix.

## Output

- `element_beam_force_moment`: the end forces and moments in the local axes, for each
  beam.
- `element_beam_direction`: the three local axis rows in global coordinates, for each
  beam.

## Notes

- The record is read by `beam_direction_z_record()` and used by `beam_local()`, both in
  `beam.cc`; `beam_3d()` in the same file calls them. The record metadata is in
  `db_records.cc`.
- With `group_beam_memory -updated` the axes are built from the deformed geometry of the
  start of each step; the perpendicularity check keeps using the initial direction.
- `group_beam_plane` takes two axis names of increasing order (`-x`, `-y`, `-z`).

## Differences with the Professional version

- The GNU keeps the GNU-only `group_beam_plane`, which selects the default local z of a
  3D beam by a plane normal; the Professional has no such record. Id: `GROUP-BEAM-PLANE`,
  see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- The perpendicularity check of `group_beam_direction_z` and `element_beam_direction_z`
  uses a cosine tolerance of 1e-3; the tolerance of the Professional version is not known.

## See also

- [group_beam_inertia](group_beam_inertia.md)
- [group_beam_memory](group_beam_memory.md)
- [element_beam_direction](element_beam_direction.md)
- [element_beam_force_moment](element_beam_force_moment.md)
