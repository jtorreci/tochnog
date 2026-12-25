# prism_face_loads

Face loads on the three quadratic prisms: the edge-load records of mechanics, heat and groundflow load the end faces and the lateral faces of `-prism12`, `-prism15` and `-prism18` elements.

**Status:** complete

## Description

The edge-load records of this program apply a distributed load on the faces of an element, selected by a geometry or by a node list. They work on the faces of the three quadratic prisms [prism12](prism12.md), [prism15](prism15.md) and [prism18](prism18.md). The same records serve the three families:

| Field | Records |
|---|---|
| Mechanics | `force_element_edge` (Professional name `force_edge`), `force_element_edge_normal` (`force_edge_normal`), `force_element_edge_water` (`force_edge_water`), `force_element_edge_projected` (`force_edge_projected`), [support_edge_normal](support_edge_normal.md) |
| Heat | `condif_convection`, `condif_radiation`, [condif_heat_edge_normal](condif_heat_edge_normal.md), [condif_convection_edge_normal](condif_convection_edge_normal.md), [condif_radiation_edge_normal](condif_radiation_edge_normal.md) |
| Groundflow | [groundflow_flux_edge_normal](groundflow_flux_edge_normal.md) |

The Professional manual names with the prefix `force_edge` resolve to the `force_element_edge` records in `db_number()` (`database.cc`), for example `force_edge` to `force_element_edge` and `force_edge_geometry` to `force_element_edge_geometry`.

Every face is integrated consistently with its own shape functions: the nodal load of the node is the integral of the shape function times the load over the face. The resultant therefore equals the load times the face area, and a uniform pressure gives a uniform stress state. The three quadratic prisms have two triangular end faces and three lateral faces:

| Element | End faces (2) | Lateral faces (3) |
|---|---|---|
| `-prism18` | 6-node triangle (`-tria6`) | 9-node 3 x 3 lattice |
| `-prism15` | 6-node triangle (`-tria6`) | 8-node serendipity face (the 3 x 3 lattice without its centre) |
| `-prism12` | 6-node triangle (`-tria6`) | 6-node 3 x 2 lattice (quadratic along the edge, linear along the axis) |

On a flat face of area A the share of the face load that reaches each node is the integral of its face shape function:

| Face | Nodal shares on a flat face of area A |
|---|---|
| 6-node triangle | corners 0, mid-edge nodes A/3 |
| 9-node 3 x 3 lattice (`-prism18` lateral) | corners A/36, edge mid nodes A/9, centre 4A/9 |
| 8-node serendipity (`-prism15` lateral) | corners -A/12, mid-edge nodes A/3 |
| 6-node 3 x 2 lattice (`-prism12` lateral) | A/12, A/3, A/12 on each of the two rows of three nodes |

The negative corner share of the serendipity face is not an error: a uniform load still sums to the face area A.

## Syntax

A load is a master record and its companion records, all with the same index:

```
force_element_edge <iload> <fx> <fy> <fz>
force_element_edge_geometry <iload> -geometry_quadrilateral <igeom>
```

The geometry companion is required: without it the run stops with `Error detected for data item : force_element_edge_geometry` and `Error detected for record : <iload>`. Instead of a geometry entity the geometry companion also accepts a list of node numbers:

```
force_element_edge_geometry <iload> <node_1> ... <node_n>
```

The same layout applies to the other families, for example `force_element_edge_normal <iload> <pressure>` with `force_element_edge_normal_geometry <iload> ...`, `condif_heat_edge_normal <iload> <flux>` with `condif_heat_edge_normal_geometry <iload> ...`, and `groundflow_flux_edge_normal <iload> <flux>` with `groundflow_flux_edge_normal_geometry <iload> ...`.

## Parameters

| Parameter | Meaning |
|---|---|
| `iload` | Load index. The master record and every companion record of one load carry the same index. |
| `<fx> <fy> <fz>` | (`force_element_edge`) The load per unit area in the global x, y and z direction; one value per space direction (two in a two-dimensional calculation). The load keeps this direction on every selected face. |
| `<pressure>` | (`force_element_edge_normal`) One value: the pressure per unit area along the outward normal of the selected face. |
| `-<geometry_type> <igeom>` | Geometry entity that selects the faces, written as the negative geometry keyword followed by its number, for example `-geometry_quadrilateral 2`. A face is loaded when all its nodes lie in the geometry. |
| `<node_1> ... <node_n>` | Alternative to the geometry entity: an explicit list of node numbers. A face is loaded when all its nodes are in the list. |

Optional companion records with the same index restrict the load further, for example `force_element_edge_element`, `force_element_edge_element_group`, `force_element_edge_element_side`, `force_element_edge_time` and `force_element_edge_sine`. The `_node` and `_element_node` restrictions select a face only when all its nodes are listed; see [edge_node_restriction](edge_node_restriction.md).

## Example

One unit `-prism18` with its bottom face fixed and a traction `force_element_edge 1 0. 1. 0.` of 1 per unit area in the y direction on the lateral face y = 0:

```tochnog
echo -no
number_of_space_dimensions 3
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0 0
node 2 0.5 0 0
node 3 1 0 0
node 4 0 0.5 0
node 5 0.5 0.5 0
node 6 0 1 0
node 7 0 0 0.5
node 8 0.5 0 0.5
node 9 1 0 0.5
node 10 0 0.5 0.5
node 11 0.5 0.5 0.5
node 12 0 1 0.5
node 13 0 0 1
node 14 0.5 0 1
node 15 1 0 1
node 16 0 0.5 1
node 17 0.5 0.5 1
node 18 0 1 1
element 1 -prism18 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.
geometry_quadrilateral 1 -1. -1. 0. 2. -1. 0. -1. 2. 0. 2. 2. 0. 1.e-4
bounda_dof 1 -geometry_quadrilateral 1 -velx -vely -velz
bounda_time 1 0.
geometry_quadrilateral 2 -1. 0. -1. 2. 0. -1. -1. 0. 2. 2. 0. 2. 1.e-4
force_element_edge 1 0. 1. 0.
force_element_edge_geometry 1 -geometry_quadrilateral 2
control_timestep 1 1. 1.
target_item 0 -node_dof 16 -disy
target_value 0 6.501071623277e-03 1.e-11
end_data
```

The geometry `-geometry_quadrilateral 1` is the plane z = 0 and fixes the bottom face; `-geometry_quadrilateral 2` is the plane y = 0 and selects the lateral face. The target checks the nodal displacement `disy` of node 16, a top-face node, against the value of the consistent load.

## Notes

- The face integrals are computed in `prism_face_integrals()` in `area.cc`: a 7-point degree-5 triangle rule on the triangular end faces and 4 x 4 Gauss points on the lateral faces, with the shape functions of `prism_face_shape()`. The normal of a face is oriented outward, away from the element centre; the chord normal of the first three side nodes is not used because a corner and its mid node are collinear.
- The face node tables and the same face integrals are used by [element_normal](element_normal.md), `node_normal`, and [mesh_boundary](mesh_boundary.md) for `node_boundary` and `element_boundary`.
- A `-prism12` of a group with `group_interface -yes` is the interface element: `elem()` in `elem.cc` sends it to `interface_element()` and skips the face integrals, so the edge-load records do not load it (see [interface_prism12](interface_prism12.md)).
- `support_edge_normal` needs `materi_displacement` initialized: its force is computed from the total displacements of the face nodes.
- `force_element_edge_water` needs the phreatic level of the groundflow records to be defined at the nodes of the selected face.
- `force_element_edge_projected` is the Terzaghi projected tunnel load; its values and companions are described on [force_edge_projected](force_edge_projected.md). The `force_volume` / `force_element_volume` records are volume loads, not face loads; see [force_edge_volume_aliases](force_edge_volume_aliases.md).

## Differences with the Professional version

- The `-prism18` faces (both kinds) and the triangular end faces of all three prisms agree with the Professional.
- Lateral faces of `-prism15` and `-prism12`: this program applies the consistent loads of the face shape functions. The Professional loads a symmetric lateral face asymmetrically and not conservatively (`-prism15`: 1/3 and 13/36 on the two top corners; `-prism12`: 7/30, 7/30 and -1/15, a total of 0.4 instead of 0.5 on the top row) (row `C133-PRISM-LATERAL-FACE` in `DIVERGENCES-PROFESSIONAL.md`).
- A face load on a `-prism12` can only be compared with the Professional with `group_integration_points -minimal`, because the Professional stops on the default integration rule of this element (row `PRISM12-DEFAULT`).

## See also

- [prism12](prism12.md), [prism15](prism15.md), [prism18](prism18.md)
- [element_normal](element_normal.md)
- [edge_node_restriction](edge_node_restriction.md)
- [force_edge_projected](force_edge_projected.md), [force_edge_volume_aliases](force_edge_volume_aliases.md)
- [support_edge_normal](support_edge_normal.md)
- [condif_heat_edge_normal](condif_heat_edge_normal.md), [condif_convection_edge_normal](condif_convection_edge_normal.md), [condif_radiation_edge_normal](condif_radiation_edge_normal.md), [groundflow_flux_edge_normal](groundflow_flux_edge_normal.md)

## History

- Face loads on the three quadratic prisms were added with their consistent face integrals, side tables and face normals (`C133`); before, these elements stopped with `Error: prism18 not available for force_element_edge.`.
