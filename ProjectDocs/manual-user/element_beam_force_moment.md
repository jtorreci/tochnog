# element_beam_force_moment

Holds the end forces and end moments of a beam element in the local axes of the beam.

**Status:** complete

## Description

A beam element carries a force and a moment at each of its two nodes. `element_beam_force_moment` is the record in which the program keeps those twelve values for every `-beam` and `-trussbeam` element, expressed in the local axes of the beam: local x runs along the beam from the first node to the second, and local y and local z are perpendicular to it. The same frame is written to `element_beam_direction` as three rows x, y and z.

Use the record to read the internal force and moment at the ends of a beam: the bending moment at a clamp, the shear at a support, the torsional moment of a 3D beam. The record is written by the beam element itself, `beam_3d()` in `beam.cc`, which calls `beam_local()` for every 3D beam, for a 2D beam with a local z record and for a 2D beam with plastic hinges, and `beam_2d()` for the classic 2D beam.

The six values of one node are in equilibrium with the six of the other node: an end load that is constant along the beam appears with the minus at the first node, for example `moment_z` -10 at node 1 and +10 at node 2.

For a beam with local axes the record is also the state of the beam: `beam_local()` reads it at the start of the next step and adds the elastic increment, so a `.dbs` file that contains it continues the calculation. The classic 2D beam keeps its state in `element_beam_moment`; for it this record is written as output only. A beam has no axial stiffness, so `force_x` stays 0; in a `-trussbeam` the axial force is in `element_truss_force`.

## Syntax

```
element_beam_force_moment <element> <fx_1> <fy_1> <fz_1> <mx_1> <my_1> <mz_1> <fx_2> <fy_2> <fz_2> <mx_2> <my_2> <mz_2>
```

The record is indexed by an element number and holds 12 values: the force `fx fy fz` and the moment `mx my mz` of the first node of the element, then the same six of the second node. All components are given in the local axes of the beam.

## Parameters

| Parameter | Meaning |
|---|---|
| `element` | Element number; the index of the record. |
| `fx_1`, `fy_1`, `fz_1` | Force at the first node in the local x, y and z axes. |
| `mx_1`, `my_1`, `mz_1` | Moment at the first node about the local x, y and z axes. |
| `fx_2`, `fy_2`, `fz_2` | Force at the second node in the local x, y and z axes. |
| `mx_2`, `my_2`, `mz_2` | Moment at the second node about the local x, y and z axes. |

The values are written by the program; a value given in the input file is replaced by the beam element in its first element pass. Which components are filled depends on the element:

- `beam_local()` fills all twelve values. It is used for every 3D beam, for a 2D beam with a local z record (`element_beam_direction_z`, `group_beam_direction_z` or `group_beam_direction_z_reference_point`, see [group_beam_direction_z](group_beam_direction_z.md)) and for a 2D beam with `group_beam_force_moment_plasti`.
- `beam_2d()` fills only `fx`, `fy` and `mz` of each node, because the classic 2D beam lies in the x-y plane and bends about the local z axis; the other nine components stay 0.

## Example

A 3D cantilever of length 1 along x, with a tip moment of 10 about z on the second node. The beam is free along x, so the axial force stays 0, and the moment of 10 appears as -10 and +10 at the two nodes.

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
group_beam_inertia 0 1 4 1
group_beam_memory 0 -total_linear
bounda_dof 0 1 -velx -vely -velz -rotx -roty -rotz
bounda_dof 2 2 -velx
bounda_force 1 2 -rotz
bounda_time 1 10.
control_timestep 0 1. 1.
end_data
```

Look at the `element_beam_force_moment` line of the `.dbs` file: the node moment `mz` is -10 at the first node and 10 at the second, and the other components are 0. The tip moves 1.25 in y and rotates 2.5 about z (`node_dof 2`).

```
element_beam_force_moment  1  0 0 0 0 0 -10 0 0 0 0 0 10
```

## Output

- The record is written into the `.dbs` database after the calculation and is printed by every database print, one line per beam element.
- `post_element_force_calculate()` in `calcul_force.cc` reads it for every beam element crossed by a section and turns the end forces and moments to the global axes with `element_beam_direction`, see [post_element_force](post_element_force.md).
- `print_beam_force_moment.cc` reads it for the cut section of `control_print_beam_force_moment`, see [control_print_beam_force_moment](control_print_beam_force_moment.md).
- The GiD and Gmsh output (`print_gi.cc`, `print_gm.cc`) shows the forces and moments as vectors on the beam.

## Notes

### The local axes

`beam_local()` sets local x from the first node to the second node and builds local z from the local z record of the element or of its group:

| Record | Local z |
|---|---|
| `element_beam_direction_z` | The given vector, which must be perpendicular to the beam. |
| `group_beam_direction_z` | The given vector for the whole group, perpendicular to the beam. |
| `group_beam_direction_z_reference_point` | The vector from the middle point of the beam to the given point; its part perpendicular to the beam is local z. |
| `group_beam_plane` (GNU only) | The normal of the plane spanned by the two given global axes. |
| no record | Global z, or global y for a beam that runs along z. |

Local y is `z` cross `x`. The priority of the local z records is `element_beam_direction_z`, then `group_beam_direction_z`, then `group_beam_direction_z_reference_point`. `element_beam_direction` holds the same frame as three rows x, y and z, see [element_beam_direction](element_beam_direction.md).

### The classic 2D beam

`beam_2d()` is the beam without a local z record in 2D. Local x is the beam direction and local z is global z, so only the in-plane force and the moment about z are non-zero. The same cantilever of length 1 along x in 2D with E 2, Izz 4 and a tip force of 0.01 in y writes

```
element_beam_force_moment  1  0 -0.01 0 0 0 -0.01 0 0.01 0 0 0 3.46944695195e-18
```

The small last value is round-off. `beam_2d()` keeps its six internal values in `element_beam_moment`; `element_beam_force_moment` of a 2D beam is the same state turned to the local axes.

### Record definition

`ELEMENT_BEAM_FORCE_MOMENT` in `db_records.cc` is a double precision record of the `ELEMENT` class with 12 values, not print-only: the calculation reads it. It is allocated in `top.cc` before the time loop when the mesh holds a beam or a trussbeam.

## Differences with the Professional version

- With `group_beam_force_moment_plasti` (row `BEAM-PLASTIC-HINGE`) this program returns the end forces and moments through plastic hinges and keeps equilibrium; the Professional clips every component of this record to its limit and keeps the elastic stiffness.
- A 3D beam without a local z record takes local z from global z here and in the Professional, but this program also accepts the GNU-only `group_beam_plane` record (row `GROUP-BEAM-PLANE`), which changes the plane in which the twelve values are given.
- `post_element_force` adds the end moments of this record to its section moment here; the Professional adds the end forces only (row `C84-BEAM-MOMENT`).
- The 2D beam could not be measured against the Professional: the Professional stops with a singular matrix on the 2D beam inputs, so the 2D values of this record are checked against the analytic answer (no row).

## See also

- [element_beam_direction](element_beam_direction.md)
- [group_beam_direction_z](group_beam_direction_z.md)
- [group_beam_memory](group_beam_memory.md)
- [group_beam_force_moment_plasti](group_beam_force_moment_plasti.md)
- [control_print_beam_force_moment](control_print_beam_force_moment.md)
- [post_element_force](post_element_force.md)
