# geometry_options_2026

Reference of the geometry entities and of the per-geometry options that the program reads as part of a geometry reference.

**Status:** complete

## Description

This page is an overview of a group of geometry records. There is no data record named `geometry_options_2026`: every item in the tables below is a record of its own.

A geometry reference is a pair of a geometry entity keyword and an index, for example `-geometry_circle_part 1` or `-geometry_tetrahedral 2`. The program accepts such a pair wherever a geometry is expected: in `bounda_dof`, in `control_mesh_delete_geometry`, in `geometry_set`, in `mesh_activate_gravity_geometry`, in `geometry_exclude` and in the other records that take a geometry.

The entities select a region of space: a part of a circle, a part of a cylinder, a tetrahedral or a hexahedral solid. The options belong to the geometry with the same index. They narrow a geometry to boundary nodes, to nodes carried by an mpc, or to nodes of elements with an `element_geometry` set; they remove the points of other geometries; and they widen the acceptance of a line or a quadrilateral by an isoparametric tolerance.

All of these records are read in `geometry()` in `geometry.cc`. The options that ask a property of a node (`geometry_boundary`, `geometry_mpc`, `geometry_element_geometry`) act on node tests only. A test of a coordinate without a node, such as a `post_point` or the average coordinate of an element in `geometry_method -average`, has no node and ignores them; `geometry_exclude` acts on both node tests and coordinate tests.

## Syntax

```
geometry_circle_part              index xc yc angle_start angle_end radius tolerance
geometry_cylinder_part            index x0 y0 z0 x1 y1 z1 radius angle_start angle_end [angle_start angle_end ...] tolerance
geometry_cylinder_part_start_vector index vx vy vz
geometry_tetrahedral              index x0 y0 z0 x1 y1 z1 x2 y2 z2 x3 y3 z3
geometry_hexahedral               index x0 y0 z0 x1 y1 z1 x2 y2 z2 x3 y3 z3 x4 y4 z4 x5 y5 z5 x6 y6 z6 x7 y7 z7
geometry_line_eps_iso             index eps
geometry_quadrilateral_eps_iso    index eps
geometry_boundary                 index -yes|-no
geometry_mpc                      index -yes|-no
geometry_element_geometry         index set_0 [set_1 ...]
geometry_element_geometry_method  index -any|-all|-only
geometry_exclude                  index -geometry_xxx gindex [-geometry_xxx gindex ...]
```

Every record starts with the integer `index`. For the entities and for the options that belong to an entity, `index` is the geometry index of the entity the record describes. `geometry_circle_part` is accepted only in a two-dimensional model, and `geometry_cylinder_part`, `geometry_cylinder_part_start_vector`, `geometry_tetrahedral` and `geometry_hexahedral` only in a three-dimensional model; in another dimension the run stops with `Error: inconsistent with number_of_space_dimensions.`

## Parameters

### Entities

| Record | Dimension | Meaning |
|---|---|---|
| `geometry_circle_part` | 2D | Nodes at a distance from the centre between `radius - tolerance` and `radius + tolerance`, and whose angle around the centre lies between `angle_start` and `angle_end`. The centre is `xc yc`; angles are in radians, counted from the positive x axis in the direction of the positive y axis, and range from 0 to 2 pi. The record holds `ndim + 4` real values, so six in a two-dimensional model. |
| `geometry_cylinder_part` | 3D | Nodes on the lateral surface of the cylinder whose axis runs from `x0 y0 z0` to `x1 y1 z1`, between the two axis points, at a radial distance between `radius - tolerance` and `radius + tolerance`, and with an angle around the axis that lies in one of the listed ranges. Each range is a pair `angle_start angle_end`; at least one pair is needed, so the record holds ten values at minimum and otherwise an even number above eight (`x0 y0 z0 x1 y1 z1 radius`, the angle pairs, then `tolerance`). |
| `geometry_cylinder_part_start_vector` | 3D | Sets the direction from which the angle of the cylinder part with the same index is measured. One value per space dimension. The component along the cylinder axis is removed from the vector, and the range must then be the single pair `0 angle_end`, applied on both sides of the vector up to `angle_end`. |
| `geometry_tetrahedral` | 3D | Nodes inside or on the boundary of the tetrahedron with these four corner points, in the node order of `-tet4`. The record holds `4 * ndim` real values, so twelve in a three-dimensional model. |
| `geometry_hexahedral` | 3D | Nodes inside or on the boundary of the hexahedron with these eight corner points, in the node order of `-hex8`. The record holds `8 * ndim` real values, so twenty-four in a three-dimensional model. |

Without a start vector, the cylinder axis must lie along a coordinate axis. The angle is then measured from x towards y for an axis along z, from y towards z for an axis along x, and from x towards z for an axis along y. Every `angle_start` must be non-negative and every `angle_end` larger than its `angle_start`.

### Options

| Record | Values | Meaning |
|---|---|---|
| `geometry_boundary` | `-yes` or `-no` | `-yes`: only nodes with a `node_boundary` record. `-no`: only nodes without one. Without the record the geometry is not filtered. |
| `geometry_mpc` | `-yes` or `-no` | `-yes`: only nodes that are the constrained node of an mpc, that is, the first node of an `mpc_node_number` record (input or generated). `-no`: no restriction. |
| `geometry_element_geometry` | Integer set numbers | Only nodes whose elements pass the set rule below. |
| `geometry_element_geometry_method` | `-any`, `-all` or `-only` | Rule applied to the sets of `geometry_element_geometry` at the same index. Default `-any`. |
| `geometry_exclude` | Entity keywords and indices | The geometry with the same index keeps only the points that lie in none of the listed geometries. Each geometry is given as its entity keyword and its index, for example `-geometry_point 5`. |
| `geometry_line_eps_iso` | Real number | Isoparametric tolerance of a `geometry_line` with the same index. A point is accepted when its isoparametric coordinate along the line lies in `-eps` to `1 + eps`. Default `1.e-9`. |
| `geometry_quadrilateral_eps_iso` | Real number | Isoparametric tolerance of a `geometry_quadrilateral` with the same index. A point is accepted when it lies in one of the two triangles of the quadrilateral within the triangle coordinates from `-eps` to `1 + eps`. Default `1.e-9`. |

The set rule of `geometry_element_geometry_method` reads the `element_geometry` record of the active elements of the node:

- `-any`: at least one element of the node has an `element_geometry` set in the listed set numbers;
- `-all`: every listed set number occurs among the elements of the node, extra elements allowed;
- `-only`: every element of the node has an `element_geometry` set in the listed set numbers.

A node without any active element is not in the geometry for any of the three rules. The tolerance `eps` of the two `_eps_iso` records is a fraction of the isoparametric coordinate, not a length. The options are read once per geometry index and apply to the model as it is at the moment of the test.

Errors, all of which stop the run with exit status 1:

- `Error detected for data item : geometry_exclude`: an odd number of values, a geometry that excludes itself, or a chain of exclusions nested deeper than 20.
- `Error detected for data item : geometry_cylinder_part`: fewer than ten values, an odd number of values above eight, a negative `angle_start`, an `angle_end` not larger than its `angle_start`, two equal axis points, or an axis not along a coordinate axis when no start vector is given.
- `Error detected for data item : geometry_cylinder_part_start_vector`: a zero vector, a vector along the cylinder axis, or a start angle that is not 0.
- `Error, GEOMETRY_CYLINDER_PART_START_VECTOR can only be combined with one angle range.`: a cylinder part with a start vector and more than one angle range.
- `Error detected for data item : geometry_boundary`, `: geometry_mpc` or `: geometry_element_geometry_method`: a value other than the listed keyword values.

The data error messages are followed by `Error detected for record : <index>`.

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
node 3 2. 0.
node 4 0. 1.
node 5 1. 1.
node 6 2. 1.
node 7 0. 2.
node 8 1. 2.
node 9 2. 2.
element 1 -quad4 1 2 4 5
element 2 -quad4 2 3 5 6
element 3 -quad4 4 5 7 8
element 4 -quad4 5 6 8 9
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
geometry_circle_part 1 0. 0. 0. 0.8 2. 0.25
geometry_boundary 1 -yes
print_node_geometry_present -yes
bounda_dof 0 1 -velx -vely
bounda_dof 1 2 -vely
control_timestep 0 1. 1.
end_data
```

`geometry_circle_part 1` selects the points at distance 2 from the origin, within the tolerance 0.25, in the angle sector from 0 to 0.8 radians. Of the mesh nodes, node 3 at (2, 0) and node 6 at (2, 1) qualify, and both lie on the mesh boundary, so `geometry_boundary 1 -yes` keeps them; node 7 at (0, 2) is at the wrong angle and node 5 is interior. The database file lists `node_geometry_present` for nodes 3 and 6 only.

## Output

The entities and options write no records of their own. They change which nodes and elements a geometry selects, and therefore the values of `node_geometry_present`, `element_geometry_present` and of every record that uses the geometry. When a `geometry_boundary` record exists, the program fills `node_boundary` at the start of a step if the record is still absent (see [mesh_boundary](mesh_boundary.md)).

## Notes

- `geometry()` in `geometry.cc` reads the entity, its options and the projection; `geometry_angle()`, `geometry_node_has_mpc()` and `geometry_element_geometry_filter()` are the helper routines in the same file. The model dimension accepted by each entity is checked in `check_ndim()` in `check.cc`.
- A `geometry_set` is resolved into its entity and index pairs inside `geometry()`; each member is tested with the options at its own index.
- `geometry_boundary` reads `node_boundary`; `geometry_mpc` scans the active `mpc_node_number` records and selects a node that is their first value, which is the constrained node of the pair (the master node is not selected).
- `geometry_element_geometry_method` is a different record from [geometry_element_group_method](geometry_element_group_method.md): it works on `element_geometry` sets and not on element groups.
- The tolerance of a line and of a quadrilateral defaults to `EPS_ISO` (`1.e-9` in `tochnog.h`). `geometry_projection_type index -project_inside` widens a circle part or a cylinder part to its interior; `geometry_node_type` selects which node coordinates the test uses.
- The triangle counterpart of `geometry_quadrilateral_eps_iso` is `geometry_triangle_epsiso`; the spelling `geometry_triangle_eps_iso` is accepted as an alias.
- Validation inputs in `validation-suite/test-2026/`: `geometry_eps_iso1`, `geometry_boundary1`, `geometry_exclude1`, `geometry_exclude_error1`, `geometry_element_geometry1`, `geometry_circle_part1`, `geometry_mpc1`, `geometry_tetrahedral1`, `geometry_hexahedral1`, `geometry_cylinder_part1`, `geometry_cylinder_part_error1` and `geometry_cylinder_part_error2`.

## Differences with the Professional version

- On the plane through the first axis point of a `geometry_cylinder_part` the GNU applies the angle range on every plane of the cylinder; the Professional selects other nodes on that one plane: [CYLINDER-PART-START-PLANE](../DIVERGENCES-PROFESSIONAL.md#cylinder-part-start-plane).
- A geometry that excludes itself, and a cylinder part without start vector whose axis is not along a coordinate axis, stop the GNU run with an input error; the Professional ignores the record or selects no node: [GEOMETRY-INPUT-CHECKS](../DIVERGENCES-PROFESSIONAL.md#geometry-input-checks).

## See also

- [geometry_element_group](geometry_element_group.md)
- [geometry_element_group_method](geometry_element_group_method.md)
- [geometry_node_type](geometry_node_type.md)
- [geometry_list](geometry_list.md)
- [geometry_moving](geometry_moving.md)
- [element_geometry_selection](element_geometry_selection.md)
- [mesh_boundary](mesh_boundary.md)

## History

The records of this page were added on 2026-11-08 (F5 T4 U2).
