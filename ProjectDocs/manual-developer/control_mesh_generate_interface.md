# control_mesh_generate_interface

## Implementación

- **Generación**: `generate_interface()` in `generate.cc` (added to the
  makefile, invoked from `step_start` in `top.cc` BEFORE the `any_interface`
  scan so the interface histories are allocated for the generated elements).
- **Keywords** (data_class CONTROL) registered in `database.cc`:
  - `control_mesh_generate_interface` (INTEGER, variable length,
    `fixed_length=0`): the record is a list of triples
    `eg_i eg_a eg_b eg_j eg_c eg_d ...`.
  - `control_mesh_generate_interface_geometry` (INTEGER, length 2, required
    `CONTROL_MESH_GENERATE_INTERFACE`): `geometry_item_name
    geometry_item_index` — restricts generation to the given geometry.
  - `control_mesh_generate_interface_method` (INTEGER, length 2, required
    `CONTROL_MESH_GENERATE_INTERFACE`): `method_select method_generate`.
    `-element_geometry` selects between elements by `element_geometry`
    (instead of `element_group`) and/or generates an `element_geometry`
    record for the interface element.
  - `element_geometry` (INTEGER, length 1, data_class ELEMENT): assigns a
    geometrical set number to an element; elements with the same number
    form a geometry referenced as `-element_geometry N`.
- **New enums**: `CONTROL_MESH_GENERATE_INTERFACE`,
  `CONTROL_MESH_GENERATE_INTERFACE_GEOMETRY`,
  `CONTROL_MESH_GENERATE_INTERFACE_METHOD`, `ELEMENT_GEOMETRY` in
  `tochnog.h` / `tochnog-mod.h` (kept in sync).

## Shared nodes: Professional mode (C176, 2026-12-10)

`generate_interface()` (generate.cc), per triple:

1. In the pair scan, the nodes of `iel` (group `eg_a`) whose NUMBER is in
   `jel` give the shared positions (ascending in `iel`). With 2 or more,
   the pair is handled here and never by the coincident-coordinate path
   (before C176 it wrote a degenerate interface {7 9 7 9}).
   `generate_interface_shared_face()` validates the element / face size
   and returns the interface name (2D quad4/tria3 2 -> `-QUAD4`,
   quad9/tria6 3 -> `-QUAD6`; 3D tet4/prism6 3 -> `-PRISM6`, hex8/prism6 4
   -> `-HEX8`, tet10 6 -> `-PRISM12`, hex27 9 -> `-HEX18`; 0 otherwise),
   reordering the 2D triangle side 2-0 cyclic (tria3 {2,0}, tria6
   {5,3,0}). The faces are collected (`sh_iel`, `sh_jel`, `sh_name`,
   `sh_face`) and processed after the scan, since the reconnection
   changes the node numbers.
2. Orientation: a face that shares a node with an earlier face of the
   triple is turned (`generate_interface_face_flip()`, keeping the node
   pattern: reversed bar, swapped triangle / lattice axes) when it does
   not continue it: 2D chain rule (the shared node ends one face and
   starts the other), 3D normals (`generate_interface_face_normal()`)
   with a positive product. A face without such a neighbour keeps the
   element order (the two sides of the sheet pile of `tutorial_4`).
3. Duplicates: `std::map` original -> new, numbered from the highest
   `NODE` index in face order; `NODE`, `NODE_START_REFINED`, `NODE_DOF`,
   `NODE_DOF_START_REFINED` copied, `NODE_MACRO_GENERATE` set (as
   `interface_convert`).
4. Interface record {duplicates, originals}, group / element_geometry and
   the intpnt / initialised / nonlocal records as the coincident path;
   `ELEMENT_MACRO_GENERATE` on both elements.
5. Reconnection: every element of `eg_a` (selected as in the scan) that
   contains an original face node gets the duplicate.
6. After all triples: `mesh_convert_prism15()` (the Professional
   generation converts the solids; probe c133i). At entry: a
   `CONTROL_MESH_CONVERT` record with the same index stops with the
   Professional message.

Verified (probes c176, Professional 02-08-2026): element and node records
and interface stress equal on 24 probes, `other/genera3` (1458 nodes),
`other/genera4` (162 nodes) and `tutorial_4` cut after its generation
(1207 nodes). The `tutorial_4` result difference (C97) is not caused by
the generation (same result after C176).

## Coincident nodes: GNU extension

## Algoritmo

For each triple `(eg_i, eg_a, eg_b)` in the record:

1. Scan element pairs `(iel, jel)` with `iel` matching `eg_a` and `jel`
   matching `eg_b`. The match is by `element_group` by default, or by
   `element_geometry` when `method_select==-ELEMENT_GEOMETRY`.
2. Count the shared-face node pairs: nodes of `iel` and `jel` with
   coincident coordinates (`NODE_START_REFINED`, tolerance `EPS_COORD`).
3. Subdivide the shared face into LINEAR sub-faces
   (`interface_face_subdivide`):
   - linear face (2 nodes in 2D, 3/4 in 3D): a single sub-face, used as is.
   - 2D quadratic edge (3 nodes, from quad9/bar3): 2 linear segments.
   - 3D tria6 (6 nodes, from tet10): 4 linear triangles.
   - 3D quad9 (9 nodes, from hex27): 4 linear quads.
   The sub-faces are classified by COORDINATES (a mid-side node is the
   average of two others; the quad9 centre is the average of the four
   corners), so the generated interfaces couple ALL face nodes including
   mid-side/centre nodes.
4. For each sub-face generate one LINEAR interface element:
   - 2 nodes → `-quad4` `{nA0 nA1 nB0 nB1}`
   - 3 nodes → `-prism6` `{nA0 nA1 nA2 nB0 nB1 nB2}`
   - 4 nodes → `-hex8` `{nA0..nA3 nB0..nB3}`
   The sub-faces are ordered so the interface normal points from side 2
   towards side 1 (compression = positive normal strain, consistent with
   `interface_element`).
5. The new element is assigned to group `eg_i` (by default), or to
   `element_geometry = eg_i` when `method_generate==-ELEMENT_GEOMETRY`,
   marked with `ELEMENT_MACRO_GENERATE = icontrol`, and `ELEMENT_INTPNT_DOF` /
   `ELEMENT_DOF_INITIALISED` / `NONLOCAL_ELEMENT_INFO` are initialized
   (pattern `generate_spring`).
5. `control_mesh_generate_interface_geometry`: every shared node of `iel`
   must lie inside the geometry (pattern `geometry()` in `adjust.cc`),
   otherwise the pair is skipped.
6. Idempotence: once an interface is generated for `iel`, `ELEMENT_MACRO_GENERATE`
   is set on `iel` and `jel`, so later steps skip the pair. The scan loops
   run over the element set present BEFORE the first generation
   (`max_element_old`), so the freshly generated interfaces are not
   reprocessed.

## Semántica (del manual de Professional)

- The interface element gets `element_group eg_i` if it is between
  `eg_a` and `eg_b`; `eg_i eg_a eg_b eg_j eg_c eg_d ...` generates up to
  several interfaces in one record.
- Interfaces can only be generated between exactly two elements (a common
  face shared by two blocks, e.g. duplicated nodes between two meshes).
- Crossing interfaces are not allowed.
- For connected interfaces, list the touching pairs in ONE record (the
  manual: `control_mesh_generate_interface 10 20 30 31 20 40 41`).

## Detalles

- The generated interface element uses the shared nodes of BOTH sides, so
  the two blocks must have duplicated (spatially coincident) nodes on the
  interface face.
- `control_mesh_generate_interface_geometry` filters by the geometry; the
  element pair must be inside the geometry.

## Pendiente y opciones futuras

- The coincident-node path keeps the linear subdivision of quadratic
  faces; native quadratic interfaces exist only in the shared-node path.
- The implicit conversion covers `-prism15` only (`-hex20` / `-quad8` are
  converted on every step anyway); the Professional may also lift
  low-dimensional interface elements during the generation (not probed).
- One record with a group on both sides of two triples: the Professional
  stops; the GNU generates both (not decided, see the user page).
