# control_mesh_generate_interface

## Description

`control_mesh_generate_interface` generates **interface elements**
between two element groups that share a common face. It is the mesh
generation counterpart of `group_interface`: it creates the interface
elements that connect two blocks of material (e.g. a sheet pile and the
soil).

**Shared nodes (as the Professional, since 2026-12-10, C176).** The two
blocks use the SAME node numbers on the common face (a mesh merged with
`control_mesh_merge`, or written that way). For every triple
`eg_i eg_a eg_b`:

- the face nodes are **duplicated for the first group** `eg_a`: new nodes
  after the highest node number, and every element of `eg_a` that contains
  a face node is reconnected to the duplicate (also an element that
  touches the face in one node only);
- one interface element per shared face is written as
  {duplicates, originals}, in the node order of the `eg_a` element (a 2D
  triangle side 2-0 is taken cyclic); a face that shares a node with an
  earlier face continues its orientation;
- `control_mesh_generate_interface` also performs the `control_mesh_convert`
  element conversion of the solids (`-prism15` -> `-prism18`), and a
  `control_mesh_convert` record with the same index is an error: "Error, a
  CONTROL_MESH_CONVERT and a CONTROL_MESH_GENERATE_INTERFACE with the same
  index are not allowed".

**Coincident nodes (GNU extension).** When the two blocks have
already duplicated, spatially coincident nodes on the face, the GNU
generates the interface between them without new nodes (the Professional
02-08-2026 generates nothing for such a mesh).

## Uso

Place it in the data part, with the same `icontrol` index as the
`control_timestep` record:

```
control_mesh_generate_interface 0  10 0 0
```

The record is a list of triples `eg_i eg_a eg_b`:
- `eg_i`: element group of the generated interface element (must have
  `group_interface -yes`).
- `eg_a`: element group on one side of the interface.
- `eg_b`: element group on the opposite side.

Up to several interfaces can be generated in one record:
`eg_0 eg_00 eg_01 eg_1 eg_10 eg_11 ...`. For connected interfaces, put
the touching pairs in ONE record.

## Parámetros

| Parameter | Meaning |
|-----------|---------|
| `0`       | Index of the control record. Must match the `control_timestep` index. |
| `10 0 0`  | Triple: interface group `10`, side-A group `0`, side-B group `0`. |

## Restricción por geometría

`control_mesh_generate_interface_geometry` restricts the generation to a
geometry:

```
geometry_quadrilateral 1  0.9 0.  1.1 0.  1.1 1.  0.9 1.  0.01
control_mesh_generate_interface_geometry 0  -geometry_quadrilateral 1
```

Only element pairs whose shared nodes lie inside the geometry are
converted.

## Selección y generación por `element_geometry`

`control_mesh_generate_interface_method index method_select method_generate`
changes how elements are selected and how the generated interface is
assigned:

- `method_select = -element_geometry`: the pairs `eg_a eg_b` select
  elements by `element_geometry` instead of `element_group`.
- `method_generate = -element_geometry`: the generated interface element
  receives an `element_geometry` record (instead of `element_group`).

`element_geometry index geometry_set` assigns a geometrical set number to
an element:

```
element_geometry 1  20
element_geometry 2  30
control_mesh_generate_interface 0  10 20 30
control_mesh_generate_interface_method 0  -element_geometry -element_geometry
```

## Elementos generados

Shared nodes (Professional mode):

| Shared face | Generated element |
|-------------|-------------------|
| 2D, 2 nodes (`quad4`, `tria3`) | `-quad4` |
| 2D, 3 nodes (`quad9`, `tria6`) | `-quad6` |
| 3D, 3 nodes (`tet4`, `prism6`) | `-prism6` |
| 3D, 4 nodes (`hex8`, `prism6`) | `-hex8` |
| 3D, 6 nodes (`tet10`) | `-prism12` (the Professional manual says tria12; the Professional writes a prism12) |
| 3D, 9 nodes (`hex27`) | `-hex18` |

No interface is generated between other elements (e.g. `-prism15` /
`-prism18` blocks, which are only converted), as in the Professional.

Coincident nodes (GNU extension): a linear face gives `-quad4` /
`-prism6` / `-hex8`, and a quadratic face is **subdivided into linear
interface elements** (2D 3-node edge: 2 `-quad4`; 3D tria6: 4 `-prism6`;
3D quad9: 4 `-hex8`).

Example (2D, shared nodes 4 5 6, first group 0 below):

```
element 1 -quad4 1 2 4 5
element 2 -quad4 2 3 5 6
element 3 -quad4 4 5 7 8
element 4 -quad4 5 6 8 9
element_group 1 0
element_group 2 0
element_group 3 2
element_group 4 2
group_interface 1 -yes
control_mesh_generate_interface 0  1 0 2
```

gives the new nodes 10, 11, 12 (copies of 4, 5, 6) in the elements 1 and
2, and the interfaces `element 5 -quad4 10 11 4 5`,
`element 6 -quad4 11 12 5 6`.

## Differences with the Professional version

- GENERATE-INTERFACE-COINCIDENT (class C): with already duplicated,
  coincident nodes the GNU generates the interface (quadratic faces split
  into linear pieces); the Professional generates nothing.
- The conversion performed by the generation is limited to the
  `-prism15` solids (the GNU converts `-hex20` and `-quad8` on every step
  anyway).
- One record with a group on both sides of two triples (the manual
  example `10 20 30 31 20 40 41` with 20 on both sides): the Professional
  stops with "an interface element could not be correctly generated"; the
  GNU generates both.

## Related

- `group_interface` — the element group of the generated interface
  elements (must be set on `eg_i`).
- `control_mesh_convert` — converts low-dimensional interface elements to
  their isoparametric equivalent.
- `control_mesh_generate_interface_geometry index geometry_item_name
  geometry_item_index` — restrict generation to a geometry.
- `control_mesh_generate_interface_method index method_select
  method_generate` — select by `-element_geometry` and/or generate an
  `element_geometry` record.
- `element_geometry index geometry_set` — assign a geometrical set to an
  element.

## Estado de implementación

- Shared nodes (C176, 2026-12-10): element and node records equal to the
  Professional 02-08-2026 for quad4, quad9, tria3, tria6, hex8, prism6,
  tet4, tet10, hex27 (probes c176) and for the Professional examples
  `other/genera3`, `other/genera4` and the generation of
  `tutorial/tutorial_4`. Tests `control_mesh_generate_interface_shared1`,
  `_shared2`, `_shared_quad9_1`, `_shared_tria6_1`, `_shared_hex8_1`,
  `_shared_tet10_1`, `_convert_error1`, `_genera4`.
- Coincident nodes (GNU extension): tests `iface_gen`, `iface_gen_geom`,
  `iface_gen_geom_off`, `iface_gen_method`, `iface_gen_method_gen`,
  `iface_gen_quad9`.
