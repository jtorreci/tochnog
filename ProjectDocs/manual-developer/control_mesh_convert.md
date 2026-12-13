# control_mesh_convert

## Implementación

- **Output**: `interface_convert()` in `interface.cc`. Invoked from
  `step_start()` in `top.cc` (after `generate_spring`), so it runs before
  the element assembly of each step.
- **Keywords** (data_class CONTROL) registered in `database.cc`:
  - `control_mesh_convert` (INTEGER, length 1) — switch.
  - `control_mesh_convert_element_group` (INTEGER, DATA_ITEM_SIZE,
    required control_mesh_convert) — groups on one side of the interface.
- **New enums**: `CONTROL_MESH_CONVERT`, `CONTROL_MESH_CONVERT_ELEMENT_GROUP`
  in `tochnog.h` / `tochnog-mod.h` (kept in sync), between
  `CONTROL_MESH_GENERATE_TRUSS_BEAM_MACRO` and `CONTROL_MESH_KEEP_ELEMENT`.

## Algorithm

Candidates (`interface_convert_candidate()`): `-bar2`/`-bar3` lines and,
in 3D only, the `-tria3`/`-quad4`/`-quad8` faces of a group with
`group_interface -yes`. `interface_convert()` runs on every step
(`top.cc`, `task==YES`); it stays idempotent because a converted element
is no longer a candidate. C50 (2026-11-26): the 3D face names used to be
accepted in 2D, so the `-quad4` that a 2D `-bar2` becomes was converted
again on the next step into an 8-node `-hex8` with zero interface stress.

1. **Normal** (`interface_convert_normal()`): 2D line n = (t_y, -t_x),
   the right of the bar direction; 3D line z x t; 3D face e1 x e2 of the
   first two record edges.
2. **Pre-pass**, per candidate, from the volumes that share its whole
   record (centroid side of the normal):
   - with `control_mesh_convert_element_group`: the listed volumes must
     lie on exactly one side, otherwise the run stops with the
     Professional message "Error, an interface element could not be
     correctly generated for CONTROL_MESH_CONVERT."; `dup_sign` = that
     side, `side1_dup` = 1, except when the group of the lowest-numbered
     sharing volume (`gr_min_plus` / `gr_min_minus`) first appears at a
     position > 0 of the list: `side1_dup` = 0 (C50-MULTIGROUP-SIDE1);
   - without the record: `dup_sign` = +1; `side1_dup` = 1 when the
     lowest-numbered sharing volume lies on the +n side.
3. **Duplicates**: one coincident copy per interface node (zero
   thickness), with NODE, NODE_START_REFINED, NODE_DOF and
   NODE_DOF_START_REFINED copied. The first interface element that holds
   the node reconnects the duplicate into the listed volumes that contain
   the node, or without a list into the volumes whose centroid lies on
   the +n side.
4. **Record**: `-quad4` / `-quad6` / `-prism6` / `-hex8`, side 1 then
   side 2 in the record order of the line or face; side 1 = the
   duplicates when `side1_dup`, else the originals. No slot reordering:
   `interface_element()` orients the normal from the geometry
   (`interface_orient_normal`, C60). The old transposition of slots 0
   and 1 twisted the tensor-ordered quad face.
5. `-quad8` (3D) -> `-hex18`: side 1 in the quad9 tensor order with the
   face centre node; reconnection by the same list / +n rule; with a
   group list side 1 is the duplicate side, without it the verified
   `interface_quad8_hex20` layout (side 1 = originals) is kept (the
   group-list layout of the hex18 was not measured on the Professional).
6. `mesh_has_changed(VERSION_NORMAL)` when at least one element was
   converted.

Professional 02-08-2026 probes (C50, 2D bar2 and extruded 3D; list 0 /
1 / none / both / a group on neither side; swapped element numbers;
reversed bar): the 14 runs give the Professional connectivity and
interface stress (-1.833333 in compression). Tests
`validation-suite/test-2026/interface_convert_*` (7).

## Details

- `interface_element()` accepts an unconverted `-bar2` (degenerate: node
  0 = side 1, node 1 = side 2) so a bar2 interface that reaches the
  assembly unconverted does not abort. The `-quad6` (3+3, Lobatto weights
  1/6, 4/6, 1/6, histories per integration point) already existed.
- The 2D `-bar3` needs quadratic solids: the `-quad8` of the input are
  converted to `-quad9` first (mesh_convert_quad8, see quad8.md); the
  step_start order is convert quad8 -> convert hex20 -> extrude ->
  interface_convert.
- In 3D a `-bar3` interface is handled by the line branch of the normal,
  with no corpus case; the 3D quadratic facial element is the `-quad8`
  -> `-hex18` family (see hex18.md).

## Differences with the Professional version

- C50-MULTIGROUP-SIDE1 closed 2026-12-06 (= Professional): 34
  Professional 02-08-2026 probes (scratch c50; lists `0`, `1`, `7 0`,
  `7 1`, `0 7`, `1 7`, `1 3`, `3 1`, `0 3`, `3 0`, `7 3 0`, `7 0 3`,
  `3 7 1`, `0 0`, `7 0 0` and the both-sides errors; swapped element
  numbers, a reversed bar, the bar numbered first, the extruded hex8
  case) give the first-position rule of step 2; GNU element records =
  Professional in all of them. The rule is empirical: no Professional
  case with two volumes on the listed side was measured. Tests
  `interface_convert_2d_group_order1`, `interface_convert_3d_group_order1`
  (RED on the base).
- The `-hex18` layout with a group list matches the Professional (C50
  verifier); the face-centre node numbering of the hex20 -> hex27 step
  differs (pre-existing).

## Pendiente

- `control_mesh_convert_quad9_quad6` (F5 T4 U9a, the continuum `-quad6`)
  and `control_mesh_convert_tria6_tria3` (F5 T4 U5b) are implemented in
  their own records; see
  [control_mesh_convert_quad9_quad6](control_mesh_convert_quad9_quad6.md).
- Not implemented (manual 6.158): 2D `-quad8` / `-quad9` to an interface
  `-quad6`, 3D `-quad9` and `-hex20` to an interface `-hex18`.

## Prisms (C133, 2026-12-09)

- `mesh_convert_prism15()` (mesh.cc), called by `interface_convert()`
  once the `-yes` record is found, before the interface pre-pass:
  - non-interface `-prism15` -> `-prism18`: three tria6 layers [c0 m01 c1
    m20 m12 c2]: bottom (p0 p9 p1 p11 p10 p2), middle (p6 F01 p7 F20 F12
    p8), top (p3 p12 p4 p14 p13 p5); the lateral face centres F are the
    average of the 4 face corners, deduplicated by coordinates (shared
    faces), created in the order F01, F12, F20 after skipping two node
    numbers per element: the Professional 02-08-2026 numbering (probe
    c133c, element and node records equal);
  - interface `-prism15` -> `-prism12` (its two tria6 sides; the three
    vertical mid nodes are deleted by `mesh_delete_unused_nodes()`). The
    Professional stops on such an input ("Error detected for data item :
    node"): this follows the manual only.
- `-tria6` (3D) interface -> `-prism12` in the linear path of
  `interface_convert()` (`ns1` 6, per-node duplicates as the tria3);
  `interface_convert_normal()` spans the face with the corners (record
  slots 1, 3, 6), the first three slots being collinear.
- `interface_element()`: an element type without interface support (e.g.
  a non-converted `-prism15` interface) stops with "this element type is
  not available as interface element (use control_mesh_convert)" instead
  of the old `assert( name==-HEX8 )` abort.
- Tests `control_mesh_convert_tria6_prism12_1` (records and stress =
  Professional), `control_mesh_convert_prism15_prism12_1`,
  `interface_prism15_error1`.
