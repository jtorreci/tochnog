# slide_geometry

## Description

`slide_geometry index geometry_entity geometry_entity_index` (manual
Professional 6.1042) marks the nodes on a geometry as slide nodes: a
material that slides over a wall, typically in an Eulerian calculation
(a mesh fixed in space, the material flowing through it). What the wall
does depends on the records of the same index:

- **Without `slide_stiffness` (and without `slide_damping`)**: the GNU
  keeps the legacy penalty law of the GNU 2014, a rigid frictionless
  wall. The normal velocity of the slide nodes is held at zero by a
  penalty (`slide_penalty index value`, default 1e15, a GNU record).
  This models an ice or teflon wall: the material follows the wall and
  slides along it freely. The Professional 02-08-2026 applies no
  constraint in this case (GNU extension, DIVERGENCES class C
  SLIDE-GEOMETRY-RIGID-WALL, owner 2026-12-22).
- **With `slide_stiffness index kn kt`** (6.1047): elastic springs
  between the nodes and the wall, normal `kn` and tangential `kt`, with
  the plastic friction cap of `slide_plasti_friction` (see
  [slide_plasti_friction](slide_plasti_friction.md)). A frictionless
  wall of the Professional is `slide_stiffness index kn 0.` with a large
  `kn`.

The springs act on the total displacement of the node: the
displacement dofs (`materi_displacement`) or the integrated velocities
(`materi_velocity_integrated`). On a model without those dofs (a mesh
fixed in space) they act on the slide displacement accumulated over the
steps, `node_slide_displacement` = the value of the previous step + the
node velocity times the time step, as the Professional (C221,
2026-12-22). The same holds for a Lagrangian model with `materi_velocity`
only: there the accumulated value is the real displacement, and the
forces equal those with `materi_velocity_integrated` and the
Professional (`slide_stiffness_no_displacement_dofs1`). Before C221 the
springs did nothing without displacement dofs.

## Parameters

| Record | Meaning |
|---|---|
| `slide_geometry index geometry_entity geometry_entity_index` | Slide wall: the nodes on the geometry (start coordinates) or with `node_slide index`. |
| `slide_stiffness index kn kt` | Normal and tangential spring stiffness (force per unit displacement). |
| `slide_penalty index value` | GNU: penalty of the rigid wall without `slide_stiffness` (default 1e15). |
| `node_slide_displacement index ux uy (uz)` | Output (GNU): slide displacement of a node without displacement dofs. |

## Example

`validation-suite/test-2026/slide_stiffness_fixed_mesh1.dat` (Eulerian
die, the Professional values):

```
mesh -fixed_in_space -fixed_in_space
slide_geometry 1  -geometry_line 5
slide_stiffness 1 1.e3 0.
```

`validation-suite/test-2026/slide_geometry_rigid_wall1.dat`: the same
die without `slide_stiffness`, a rigid frictionless wall.

## Differences with the Professional version

- Without `slide_stiffness` the GNU wall is rigid and frictionless; the
  Professional applies no constraint (class C
  SLIDE-GEOMETRY-RIGID-WALL).
- `node_slide_displacement` and `slide_penalty` are GNU records.
