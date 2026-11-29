# control_mesh_rotate

## Description

`control_mesh_rotate index n` (manual Professional 6.238) sweeps a 2D
(typically axisymmetric) calculation around the y axis into a 3D
calculation, and the calculation continues in 3D. `n` is the number of
elements in the rotational direction over 360 degrees; the sweep angle is
`control_mesh_rotate_angle` of the same index (default 360), which takes
its share of the `n` segments (`n 10`, angle 180: 5 elements). The old y
direction becomes z: a node at radius r (= x) and sweep angle t goes to
`(r cos t, r sin t, y)`.

The number of space dimensions of a run never changes. At this control
index the 2D run writes a complete 3D input, ends as usual (its own `.dbs`
and plot files, without checking its targets), and the program is started
again on that input:

- `<base>_rotate3d.dat`: the initialisation with
  `number_of_space_dimensions 3`, the records of the 2D input that do not
  depend on the dimension (groups and materials without
  `group_axisymmetric`, the control indices after this one, targets, ...),
  the translated loads and an `include` of
- `<base>_rotate3d_mesh.dat`: the swept nodes and elements, the rotated
  `node_dof`, the integration-point values, `time_current`, the translated
  boundary conditions.

The 3D run writes `<base>_rotate3d.dbs` and its own plot files, and checks
the targets of the 2D input.

## Usage

```
control_mesh_rotate <index> n
control_mesh_rotate_angle <index> angle
```

## Parameters

| Parameter | Meaning |
|-----------|---------|
| `index` | Control index of the sweep. |
| `n` | Number of elements in the rotational direction over 360 degrees (at least 3 for a full sweep). |
| `angle` | Sweep angle in degrees, 0 < angle <= 360 (`control_mesh_rotate_angle`, default 360). |

## What is generated

Mesh (numbering and node order = the Professional 02-08-2026):

- the theta 0 nodes and elements keep their 2D numbers; copy k of node i is
  `i + k*N`, of element e `e + k*E` (N, E the highest 2D numbers);
- nodes on the axis (x = 0) are not copied;
- `-quad4` -> `-hex8`; a `-quad4` with a side on the axis -> `-prism6`;
  `-tria3` -> `-prism6`; a `-tria3` with a side on the axis -> `-tet4`;
  an element that touches the axis in a single corner, other element types,
  `derivatives` and `beam_rotation` stop the run with an error.

State:

- `node_dof`: scalars are copied, a vector (x radial, y axial) becomes
  `(v_r cos t, v_r sin t, v_y)`, a tensor (x radial, y axial, z hoop) is
  rotated to the 3D axes at the node angle;
- the integration points start from the 2D integration points, not from the
  nodal projection: a `-hex8` point (i, j, l) is the 2D point (i, j) at its
  sweep angle, a `-prism6` / `-tet4` point takes the 2D field at its radius
  and height. With a non-default integration rule
  (`group_integration_points`, `group_integration_method`) the points start
  from `node_dof` (`global_element_dof_from_node_dof -yes`, written in the
  3D input) and a warning is printed. The nodal projection is smoothed and
  not in equilibrium: through it a non-homogeneous cylinder test was 9 %
  off in the radial displacement, through the points 1e-6.

Boundary conditions (`bounda_dof` / `bounda_unknown` with `bounda_time`):

- the nodes of a geometry (any entity, with its selection modifiers),
  a range, `-all` or a node set are resolved on the 2D mesh and written as
  `geometry_list` records of the swept nodes;
- `-vely` (axial) -> `-velz`; scalar dofs keep their name;
- `-velx` (radial) -> `-velx -vely` with `bounda_dof_cylindrical` around
  the z axis (any value, any angle); on the axis it must be zero and
  becomes `-velx -vely` = 0;
- a sweep over less than 360 degrees gets the symmetry of its cut planes:
  `-vely` = 0 at theta 0, zero hoop velocity at the end angle (`-velx` or
  `-vely` when it is a multiple of 90 degrees, otherwise an
  `mpc_node_number` / `mpc_node_factor` per node), `-velx -vely` = 0 on
  the axis.

Loads:

- `force_gravity (0, g)` -> `(0, 0, g)`, with `force_gravity_time` and
  `_geometry`;
- `force_element_edge` and `force_element_volume`: the axial component goes
  to z; `force_element_edge_normal`: copied; their `_geometry` becomes a
  `geometry_list`, `_time` is copied. The axisymmetric loads are per unit
  area / volume of the full ring, as in 3D, so a sector carries its share.

Dof names in the copied records (targets, prints, ...) are 2D names: x
stays x, y (axial) becomes z, z (hoop) becomes y (`-sigzz` -> `-sigyy`,
`-sigxy` -> `-sigxz`).

A record of the 2D input that is not translated stops the run with an
error that names it (nothing is dropped silently), for example
`bounda_dof ... -veln`, `bounda_sine`, `force_point`, a radial
`force_gravity` or a radial edge / volume load, `geometry_bounda_factor`,
`mpc_*`, contact, slide and tendon records, `post_point`.

## Example

`validation-suite/test-2026/mesh_rotate_bounda1.dat`: an axisymmetric
cylinder, 2 steps in 2D, swept over 60 degrees with 18 segments per 360
(3 elements), 2 more steps in 3D:

```
control_timestep 5 1. 2.
control_mesh_rotate 10 18
control_mesh_rotate_angle 10 60.
control_timestep 20 1. 2.
```

Tests: `mesh_rotate_sweep1` (mesh and rotated `node_dof` = Professional),
`mesh_rotate_bounda1` (boundary conditions, cut planes), `mesh_rotate_intpnt1`
(integration-point transfer), `mesh_rotate_force1` (gravity, pressure),
`mesh_rotate_force_prism1` (face load on the axis prism6),
`mesh_rotate_sweep_error1`, `mesh_rotate_force_error1`.

## Notes

- A full 360 degree sweep keeps the rigid rotation around z free when no
  translated condition restrains it (for example only axial supports and
  the axis); the direct solver returns the solution without rotation (a
  cylinder test gives vely ~1e-17), an iterative solver may need an
  extra support.
- A model with `number_of_space_dimensions 3` keeps the older GNU
  behaviour: one rotated copy of the mesh (`x, y, z -> z, y, -x`).

## Differences with the Professional version (DIVERGENCES C46c, class D)

The Professional 02-08-2026 sweeps the same mesh (`test/other/rotate1.dat`:
14 nodes, 5 prism6, the same numbering and node order) and transfers the
rotated `node_dof` (equal to the GNU to 5e-11), but keeps only the mesh and
`node_dof`: the groups, boundary conditions and control indices are dropped
and the time is reset to 0, so a 3D `control_timestep` after the sweep
computes nothing; its axis nodes get wrong values (node 3, x = 0: disx
4.3e-4, sigxx -0.01). The GNU continues with a complete 3D input (owner
decision 2026-11-29).
