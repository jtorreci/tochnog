# control_mesh_rotate

Sweeps a 2D axisymmetric model around its axial axis into a 3D model and continues the calculation in 3D.

**Status:** complete

## Description

`control_mesh_rotate index n` turns a 2D calculation into a 3D one. The 2D model lies in the plane of the radial coordinate x and the axial coordinate y; the sweep takes place about the y axis, so the old y direction becomes the 3D z direction and a node at radius r and sweep angle t goes to `(r cos t, r sin t, y)`. The angle covered by the whole sweep is `control_mesh_rotate_angle` of the same index (default 360 degrees); `n` is the number of elements in the rotational direction over 360 degrees, and the sweep angle takes its share of them.

The number of space dimensions of a run never changes. At its control index the 2D run therefore writes a complete 3D input, ends as usual with its own database and plot files, and the program is started again on that input. The 3D input holds the initialisation with three space dimensions, the records of the 2D input that do not depend on the dimension (materials, groups, the control indices after the sweep index, targets and prints), the translated loads and the translated boundary conditions, and the swept mesh as an included file. The 3D run writes its own database and plot files and checks the targets of the 2D input.

## Syntax

```
control_mesh_rotate       index n
control_mesh_rotate_angle index angle
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer control index at which the sweep is made. |
| `n` | Integer number of elements in the rotational direction over 360 degrees. It must be at least 1, and at least 3 for a full sweep. |
| `angle` | Real sweep angle in degrees from `control_mesh_rotate_angle`, more than 0 and at most 360; default 360. |

The number of segments of the sweep is `n * angle / 360` rounded to the nearest integer, at least one. A negative or zero `n` stops the run with an input error for `control_mesh_rotate`; a full sweep with fewer than three segments stops it in the same way, and an angle outside the range stops it with an input error for `control_mesh_rotate_angle`.

## Example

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
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_axisymmetric 0 -yes
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
group_materi_memory 0 -total_linear
geometry_line 0 0. 0. 1. 0. 1.e-6
bounda_dof 0 -geometry_line 0 -vely
bounda_time 0 0. 0. 100. 0.
control_timestep 5 1. 2.
control_mesh_rotate 10 12
control_mesh_rotate_angle 10 90.
control_timestep 20 1. 1.
end_data
```

The 2D run makes two steps on the axisymmetric `-quad4` and then writes the 3D input of a 90 degree sweep with three segments, so the element becomes three `-prism6` elements; the program continues in 3D and makes one more step. Look for the message `control_mesh_rotate: the calculation continues in 3D with data file example1_rotate3d.dat` and for the 3D database `example1_rotate3d.dbs`.

## Output

Let `<base>` be the name of the 2D input file before the first dot. The 2D run writes:

- `<base>_rotate3d.dat`: the 3D initialisation, `include <base>_rotate3d_mesh.dat`, `global_element_dof_from_node_dof -yes`, the copied records, the translated loads and `end_data`;
- `<base>_rotate3d_mesh.dat`: the swept nodes and elements, the rotated `node_dof`, the integration point dofs, `time_current`, the translated boundary conditions and `end_data`.

The 3D run reads `<base>_rotate3d.dat` and writes `<base>_rotate3d.dbs` and the plot files that its print records ask for.

## Notes

### Generated mesh

- the nodes and elements at sweep angle 0 keep their 2D numbers; the copy k of a node or element gets the 2D number plus k times the highest 2D number of the mesh (one more when node 0 or element 0 is in use). A full sweep closes on the first copy;
- nodes on the axis (x = 0, within a tolerance of `1e-8` times the largest coordinate) are not copied, and a node at a negative x stops the run;
- a `-quad4` becomes a `-hex8`, and a `-quad4` with a side on the axis becomes a `-prism6`; a `-tria3` becomes a `-prism6`, and a `-tria3` with a side on the axis becomes a `-tet4`;
- an element that touches the axis in a single corner, any other element type, `derivatives` and `beam_rotation` stop the run with an error that names the element type.

### Generated state

- the nodal dofs are transferred: a scalar is copied, a vector `(radial, axial)` becomes `(v_r cos t, v_r sin t, v_y)`, and a tensor with the radial direction, the axial direction and the hoop direction is rotated to the axes at the node's angle;
- the integration points start from the 2D integration points, not from a nodal projection: a `-hex8` point (i, j, l) takes the 2D point (i, j) at its sweep angle, and a `-prism6` or `-tet4` point takes the 2D field at its radius and height. With a non-default integration rule (`group_integration_points`, `group_integration_method`) or `options_element_dof -no` the points start from the nodal dofs and a warning is printed.

### Translated boundary conditions

- the selected nodes of a geometry (any entity, with its selection modifiers), a range, `-all`, a node set or a single node are resolved on the 2D mesh and written as `geometry_list` records of the swept nodes;
- the axial velocity `-vely` becomes `-velz`; scalar dofs keep their name;
- the radial velocity `-velx` becomes `-velx -vely` together with `bounda_dof_cylindrical` about the z axis. On the axis a non-zero radial record is refused, and a zero one becomes `-velx -vely` equal to 0. A radial dof other than `-velx` is refused, as is `-veln`;
- a sweep of less than 360 degrees gets the symmetry of its cut planes: `-vely` equal to 0 at the start plane, zero hoop velocity at the end plane (`-vely` or `-velx` when the end angle is a multiple of 90 degrees, otherwise one `mpc_node_number` and `mpc_node_factor` per node), and `-velx -vely` equal to 0 on the axis. Nodes whose in-plane velocity is already prescribed are skipped.

### Translated loads and names

- `force_gravity` with an axial component goes to the z direction, with its `force_gravity_time` and `force_gravity_geometry`; a radial gravity component is refused;
- `force_element_edge`, `force_element_volume` and `force_element_edge_normal` keep their loads and time tables, and their geometry reference becomes a `geometry_list`; a radial component is refused;
- copied records keep their dof names translated from the 2D axes to the 3D axes: x stays x, y becomes z and z becomes y, and tensor names are put in canonical order (`-sigzz` becomes `-sigyy`, `-sigxy` becomes `-sigxz`).

### Further behaviour

- `mesh_rotate_to_3d()` in `rotate3d.cc` implements the sweep; `step_start()` in `top.cc` calls it for a 2D run. The boundary conditions, the loads and the copied records are handled by the routines of the same file.
- A record of the 2D input that cannot be translated stops the run with an error that names it, so nothing is dropped silently: among others `bounda_dof ... -veln`, `bounda_sine`, `force_point`, a radial gravity or vector load, `geometry_bounda_factor`, the `mpc_*`, contact, slide and tendon records, `post_point`, and a second `control_mesh_rotate` after the sweep index.
- The 2D run does not check its targets; the 3D run does, with the dof names of the 2D input.
- A full 360 degree sweep leaves the rigid rotation about the z axis free when no translated condition restrains it. A direct solver then returns the solution without rotation; an iterative solver may need an extra support.
- In a model with `number_of_space_dimensions 3` the sweep does not apply. There `control_mesh_rotate n` keeps the older GNU behaviour of making one rotated copy of the mesh (x, y, z goes to z, y, -x), with the 2D elements lifted to `-prism6` or `-hex8` between the source and the copy, and `control_mesh_rotate_angle` turns the nodes in their plane about the z axis. Both act at every step of their control index; in a 2D run without `control_mesh_rotate` the angle record alone has the same in-plane meaning.

## Differences with the Professional version

- The Professional sweeps the same mesh and transfers the rotated `node_dof`, but keeps only the mesh and the nodal dofs: groups, boundary conditions and control indices are dropped and the time is reset to 0, so a 3D `control_timestep` after the sweep computes nothing, and the axis nodes get wrong values. The GNU continues with a complete 3D input: [C46c-ROTATE-SWEEP](../DIVERGENCES-PROFESSIONAL.md#c46c-rotate-sweep).
- A sweep or a translated load that stops with an error leaves the already written part of the two generated files on disk; the frozen C line left both files empty: [ROTATE3D-ERROR-FILES](../DIVERGENCES-PROFESSIONAL.md#rotate3d-error-files).

## See also

- [control_mesh_rotate_angle](control_mesh_rotate_angle.md)
- [control_mesh_once_per_control](control_mesh_once_per_control.md)
- [bounda_dof_cylindrical](bounda_dof_cylindrical.md)

## History

The 2D-to-3D continuation was implemented on 2026-11-29 against the Professional manual sections 6.238 and 6.239 (BACKLOG C46c). The older GNU 3D form of `control_mesh_rotate` dates from 2026-08-05.
