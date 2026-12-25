# mesh_interface_triangle

Generates zero-thickness interface elements along a plane through a three-dimensional `-tet4` mesh.

**Status:** partial: linear `-tet4` elements only, and the cut polygon of an element must lie inside one triangle of the record

## Description

`mesh_interface_triangle_coordinate`, `mesh_interface_triangle_element_group` and `control_mesh_interface_triangle` cut a mesh of `-tet4` elements with a triangulated plane. Where the plane crosses an element, the program inserts a zero-thickness interface element, splits the element into two parts, and duplicates the nodes on the cut so that each side is carried by its own node pair. The result is a joint of [group_interface](group_interface.md) type inside a solid mesh, without a pre-processor.

Use the records when the location of a joint or a fault plane is known as a plane and the solid is meshed with tetrahedra. In a two-dimensional model the generation stops with `Error: mesh_interface_triangle only works with 3 space dimensions.`

The three records act together at one control index:

- `mesh_interface_triangle_coordinate` holds the plane: one or more triangles, nine real values each;
- `mesh_interface_triangle_element_group` holds the element group that the generated interface elements receive;
- `control_mesh_interface_triangle` switches the generation on at that control index.

The cut is made in `generate_interface_triangle()` in `generate.cc`, called from `step_start()` in `top.cc` before any interface record is scanned, so the interface histories of the generated elements exist from the first step.

The name the Professional manual uses for the coordinate record, `mesh_interface_triangle_coordinates`, is accepted as an alias of `mesh_interface_triangle_coordinate`; both spellings are read.

## Syntax

```
mesh_interface_triangle_coordinate     index  x0 y0 z0  x1 y1 z1  x2 y2 z2  [x3 y3 z3 ...]
mesh_interface_triangle_element_group  index  element_group
control_mesh_interface_triangle        index  -yes|-no
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer control index. All three records are read at the control index of the run; the plane and the element group must be given at the same index as the switch. |
| coordinate values | Real coordinates of the plane triangles. Each triangle is three points of three coordinates, nine real values. The record holds at most `DATA_ITEM_SIZE` (190) values, so at most 21 triangles; a longer record is refused. |
| `element_group` | Integer element group given to every generated interface element. Default 0 when the record is absent. |
| switch | `-yes` generates the interfaces at the control index, `-no` or no record does nothing. |

Further properties of the generated interfaces, such as the interface stiffness, are ordinary interface group records of the group `element_group`, for example `group_interface_materi_elasti_stiffness`.

### What is generated

The routine works on the elements that exist before the call; generated elements are never cut again.

- Only linear `-tet4` elements are examined. Other element types are left unchanged.
- Each vertex of a tet is classified by its signed distance to the plane of a triangle. The plane normal is the cross product of the two edge vectors `P1 - P0` and `P2 - P0` of the triangle.
- An element is cut when it has vertices on both sides of the plane, when no vertex lies within 1e-9 of the plane, and when the centroid of its cut polygon lies inside the triangle (the boundary counts as inside). An element is cut at most once: by the first triangle of the record that contains the polygon. A degenerate triangle is reported with `Warning: degenerate triangle in mesh_interface_triangle_coordinate.` and skipped.
- The crossing point of a crossed edge is created as a node. A crossing point that several cut elements share on a shared edge is created once, so a crossing point becomes two nodes: one for the side of the positive normal of the plane and one duplicate for the other side. Both copies have the same coordinates.
- The new nodes inherit the node records of the first end point of their edge, and their `node_dof` and `node_dof_start_refined` values are interpolated between the two end points of the edge.
- One zero-thickness interface element is created per cut element, numbered first and in element order: a triangular cut gives a `-prism6` interface (three nodes on each side), a quadrilateral cut gives a `-hex8` interface (four nodes on each side). Side 1 of the interface carries the nodes of the negative normal side, side 2 the nodes of the positive normal side, paired slot by slot with coincident coordinates. The element group is the `mesh_interface_triangle_element_group` value.
- The two parts of the cut element are created after the interfaces and replace the original element:
  - when one vertex is on one side and three on the other, the part at the isolated vertex is a `-tet4` and the other part a `-prism6`;
  - when two vertices are on each side, both parts are `-prism6` elements.
  The parts keep the `element_group` of the original element, and the original element is deleted.

The nodes of the cut plane are numbered consecutively from the first free node number: first one copy of every crossing point, then the duplicate copies in the order in which the interfaces need them.

## Example

Three `-tet4` elements fill the triangular prism with corners (0,0,0), (1,0,0), (0,1,0), (0,0,1), (1,0,1), (0,1,1). The plane `z = 0.6` cuts all three of them; the element group 1 is the interface group.

```tochnog
echo -no
number_of_space_dimensions 3
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0. 0. 0.
node 2 1. 0. 0.
node 3 0. 1. 0.
node 4 0. 0. 1.
node 5 1. 0. 1.
node 6 0. 1. 1.
element 1 -tet4 1 2 3 6
element 2 -tet4 1 2 6 5
element 3 -tet4 1 4 5 6
group_type 0 -materi
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.
group_materi_memory 0 -total_linear
group_type 1 -materi
group_interface 1 -yes
group_interface_materi_memory 1 -total_linear
group_interface_materi_elasti_stiffness 1 1000. 400. 400.
mesh_interface_triangle_coordinate 10 0. 0. 0.6 100. 0. 0.6 0. 100. 0.6
mesh_interface_triangle_element_group 10 1
control_mesh_interface_triangle 10 -yes
bounda_dof 0 -ra 1 2 3 -ra -velx -vely -velz
bounda_time 0 0. 0. 100. 0.
bounda_dof 1 -ra 4 5 6 -ra -velz
bounda_time 1 0. 0. 100. -0.1
control_timestep 0 0.1 0.1
end_data
```

The database holds 18 nodes, three generated interface elements of group 1 (elements 4 to 6) and six solid elements (elements 7 to 12): the two tetrahedra with one vertex above the plane become a `-tet4` and a `-prism6` each, and the tetrahedron with two vertices on each side becomes two `-prism6` elements. The nodes on the cut plane carry the interpolated displacement of their edges.

## Output

The generated elements appear in `element`, their group in `element_group`, and the new nodes and their dof values in `node`, `node_dof` and `node_dof_start_refined`. Print the database with `control_print_database -yes`, or check values with `target_item`.

## Notes

- The cut polygon of an element must lie inside one triangle of the record. Two triangles of the record do not combine into one larger plane region: an element whose cut polygon crosses the edge between two triangles is not cut. Give the plane as one triangle that covers the cut region, or as several triangles each of which contains whole cut polygons.
- An element with a vertex on the plane is not cut, so a plane that passes through a row of nodes leaves those elements whole.
- Regenerating at a later control index cuts the elements that are present then; the interface elements generated earlier are not `-tet4` and are ignored.
- The three records are the definitions in `db_records.cc`; the generation is `generate_interface_triangle()` in `generate.cc`.

## Differences with the Professional version

- The spelling `mesh_interface_triangle_coordinates` of the Professional manual is accepted by the GNU version as an alias of the singular record name; the Professional version accepts only the singular spelling: [INTERFACE-TRIANGLE-PLURAL](../DIVERGENCES-PROFESSIONAL.md#interface-triangle-plural).

## See also

- [group_interface](group_interface.md)
- [control_mesh_generate_interface](control_mesh_generate_interface.md)

## History

The family was implemented in the input-and-mesh wave against the Professional database of the corpus test `interface11` (element types, numbering order, node duplication, element groups), with the alias spelling added at the same time. An earlier physics blocker of that test was a volume integration error of the `-prism6` wedge in `polynom.cc`, fixed on 2026-09-07.
