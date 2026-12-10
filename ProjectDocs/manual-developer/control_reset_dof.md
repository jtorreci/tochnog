# control_reset_dof

## Implementación

- **Logic**: applied in `data()` in `data.cc`, after the `change_dataitem`
  block. For each active `CONTROL_RESET_DOF` record, iterate the nodes and
  modify the target dof in `NODE_DOF`.
- **Keywords** (data_class CONTROL) registered in `database.cc`:
  - `control_reset_dof` (INTEGER, DATA_ITEM_SIZE) — the dof to reset.
  - `control_reset_value_constant` (DOUBLE, length 1, required
    CONTROL_RESET_DOF).
  - `control_reset_value_dof` (INTEGER, length 1, required
    CONTROL_RESET_DOF) — the driving dof.
  - `control_reset_value_dof_diagram` (DOUBLE, DATA_ITEM_SIZE, required
    CONTROL_RESET_VALUE_DOF) — table z_i value_i.
  - `control_reset_value_method` (INTEGER, length 1, required
    CONTROL_RESET_DOF) — `-use`/`-add`/`-multiply`.
- **New enums**: `CONTROL_RESET_DOF`, `CONTROL_RESET_VALUE_CONSTANT`,
  `CONTROL_RESET_VALUE_DOF`, `CONTROL_RESET_VALUE_DOF_DIAGRAM`,
  `CONTROL_RESET_VALUE_METHOD` in `tochnog.h` / `tochnog-mod.h`, and a
  generic `MULTIPLY` enum (keyword `multiply`) for the `-multiply` method.
- **Dof resolution**: negative dof names (e.g. `-hisv0`) are resolved with
  `array_member(dof_label, ...)`; if `db_len(NODE_DOF, inod) == npuknwn`
  the index is divided by `nder` (matrix dofs).

## Diseño / decisiones

- Follows the `change_dataitem` / `control_distribute` pattern: iterate
  nodes, read `NODE_DOF`, modify, and write back implicitly (the pointer
  from `db_dbl` is in-place; no explicit PUT needed).
- The diagram is evaluated with `table_xy` (linear interpolation), same as
  `change_dataitem_time`.

## Detalles

- `data_length[NODE_DOF] = nuknwn`; the dof index from `array_member` is
  used directly on `node_dof` (no `*nder` unless the length is npuknwn).
- `db_error(CONTROL_RESET_DOF, ireset)` on out-of-range index.

## Pendiente

- The spatial distributions (`_linear`, `_exponent`, `_power`,
  `_square_root`, `_logarithmic` / `_logarithmic_first`,
  `_logarithmic_second`, `_multi_linear`) are evaluated in `data()`
  (`data.cc`, `spatial_data[]` loop). `_exponent` and `_logarithmic`
  use the manual quotient `(b + c x)/(d + e x)` since F5 W1 U2
  (2026-11-02; before: `b + c x d + e x`, a transcription error), with
  the Professional errors for a zero denominator / a non-positive ln
  argument. `control_reset_value_logarithmic_first` (2026 manual name) is
  a `db_number()` alias of `CONTROL_RESET_VALUE_LOGARITHMIC`.
  `_logarithmic_second` keeps `|...|` inside its ln (not measured).
- `_multi_linear` (C97, 2026-12-10): `table_xy()` gets the record's
  read length (`ldum`) and its value is ADDED to the reset value like the
  other distributions. Before, it was called with `spatial_nl = 0`, so
  `table_xy` returned 0 and every multi_linear reset wrote 0 (tutorial_3 /
  tutorial_4 lost their geostatic stresses). Test
  `control_reset_value_multi_linear1` (= Professional 02-08-2026).
- Timing: the reset is gated per index (see
  `control_reset_dof_scoping.md`). A reset at a non-timestep index fires
  once, at its own control step; a reset whose index also carries a
  `control_timestep` keeps the legacy every-step behavior.

## Sprint 8 additions (2026-08-24): region filters + interface resets

- Enums CONTROL_RESET_ELEMENT_DOF/_ELEMENT_GROUP/_GEOMETRY/_INTERFACE/
  _INTERFACE_STRAIN/_NODE (headers in sync, 1059).
- data.cc: the node filter is computed ONCE per control_reset_dof record
  before the value variants (constant/dof-diagram/spatial): a marker
  array reset_dof_node_filter[1+max_node] built from the geometry test
  (elements fully inside) OR the node list (elements with all nodes
  listed), optionally restricted by element groups; every node loop of
  the value variants applies `filter[inod]` (2 loops with 12-space
  indent + 1 with 11 — the file mixes indentation styles; match
  exactly when editing).
- Interface resets: separate block in data() BEFORE the control_reset_dof
  loop; geometry test per element (all nodes inside), then PUT 0. to
  ELEMENT_INTERFACE_STRAIN_NORMAL (both variants) and additionally
  ELEMENT_INTERFACE_FORCE_TANG/_TANG2 (full reset). Normal PUTs here are
  safe: data() runs in step_close, and these records are only written
  (never read back with GET_IF_EXISTS gating behaviour).
- control_reset_element_dof: registered but the -yes branch (only
  element_dof) is NOT wired — the GNU reset path writes NODE_DOF;
  routing to ELEMENT_INTPNT_DOF needs the per-integration-point storage.
  Documented as partial.

## Integration points (C100, 2026-11-03)

With `global_element_dof_from_node_dof -no` (the default) the integration
points of an element do not copy the node values at the first step, so
`data()` writes the reset dofs into `ELEMENT_INTPNT_DOF` itself: the reset
value evaluated at the coordinates of every integration point (lambda
`reset_value_at()`, shared with the node loop; `pol()` for the point
coordinates), for the continuum elements with `ELEMENT_DOF_INITIALISED` 1
whose nodes are all inside the node filter (= Professional 02-08-2026,
tests `control_reset_value_exponent1` / `_logarithmic_first1`).
Pre-existing quirk kept: with a dof-dependent value and a spatial record
at the same index, the spatial `db()` reads overwrite the dof diagram
buffer `reset_value_diagram` for the following points.
See [global_element_dof_from_node_dof](global_element_dof_from_node_dof.md).

## C106 (2026-12-08): separate spatial buffer

`data.cc` (`reset_value_at` lambda in the `control_reset_dof` block): the
spatial `control_reset_value_*` records are read into
`reset_value_spatial` (new `DATA_ITEM_SIZE` buffer, freed with
`reset_value_diagram`); before, they shared `reset_value_diagram` and the
first point's spatial read overwrote the dof diagram. Professional probe
(1D bar2, diagram on velx + linear a_x 1): temp 1 / 3 / 5, now equal.
Test `control_reset_value_dof_spatial1`.

## C178 (2026-12-10): no value record

`data.cc`, reset loop: the node update used to be gated by
`reset_value_constant_found || reset_value_dof_found || nspatial>0`; the
gate is removed, so a reset without any value record writes
`reset_value_constant` = 0 (manual 6.350; with `-add` it is a no-op, with
`-multiply` it zeroes). The integration-point branch inside the same block
follows. `nspatial` is still counted but no longer used. Test
`control_reset_dof_no_value1` (RED: top disy 4.374e-4).

## Verification

creset_geom (hisv0 0.5 -> 0 left column only; A/B without the filter
fails), creset_iface (strain history 0.0 exact). Suite 87/87.
