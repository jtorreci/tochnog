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
- Not implemented in `control_mesh_convert` (manual 6.158): `-tria6` 3D to
  an interface `-prism12`, and `-prism15` to `-prism12` (interface) or
  `-prism18` (not an interface). The `-prism18` element exists since F5 T4
  U9b ([prism18](prism18.md)); the continuum `-prism12` is F5 T4 U9c.
