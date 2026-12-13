# element_normal (developer)

Manual Professional 6.445; consumers 6.728 / 6.740
(`group_materi_plasti_mohr_coul_direct_normal_automatic`,
`group_materi_plasti_tension_direct_normal_automatic`). Implemented
2026-09-30.

## The defect it fixes

Before 2026-09-30 `materi()` (`materi.cc`) computed the "automatic" plane
normal as the cross product of two edges of the element (nodes 0-1 and
0-2):

- in 2D both edges lie in the xy plane, so the normal was (0, 0, +-1), a
  direction that carries no stress: the cut-off was inert. Professional test
  `tension_direct1` (column of 2 quad4, upper element with
  `tension_direct 0` + `_normal_automatic`, top pulled up by 1): GNU purely
  elastic (`disy` 0.51 at nodes 3/4 with 5 iterations, 0.42 with the default
  iterations; `sigyy` 0.48-0.67), Pro/analytic `disy` 0 and all stresses 0;
- the loop read `c0[2]`, `c1[2]`, `c2[2]` from `NODE` records that only hold
  `ndim` coordinates (out-of-bounds read in 1D/2D);
- in 3D it gave the normal of the first element face (independent of the
  mesh boundary).

## Rule (measured on the Professional 02-08-2026)

Probe inputs: 2x2, 3x3, 4x3 and single-row quad4 grids with square and
2 x 1 cells, distorted quad4, tria3 (regular and distorted), quad9/tria6
(straight and curved sides), hex8 (1x1x2, 2x2x2, 3x2x2, 3x3x3, two
distorted meshes with non-planar faces), tet4 (distorted), 1D bar2, a
column split over two groups, trusses along the boundary, an input-given
`element_normal`, `_normal_automatic -no`, `control_mesh_delete_element`,
and a 90 degree rotation with `mesh -follow_material`. The Professional
prints `element_normal` and `node_normal` in the `.dbs`, which made the
rule directly observable:

1. boundary side = side (border table) of an isoparametric element whose
   nodes are not all nodes of another isoparametric element. Groups do not
   matter (`q_col2_grp`); a `-truss` element on the boundary nodes does not
   close the side (`q_truss`);
2. node normal = normalize( sum over boundary sides of
   `integral( N_node n dA )` ), `n` oriented towards the element centre;
   zero for a node without boundary side. Plain length/area weighting is
   identical for straight sides and planar parallelogram faces; the
   distorted hex8 probes (non-planar faces) need the consistent
   shape-function weighting (max difference 8e-3 with area weighting,
   5e-13 with the consistent rule, i.e. print precision);
3. element normal = normalize( sum of the node normals of the element
   nodes ), zero when the sum vanishes. Computed for EVERY element
   (trusses get one too), not only for the elements of the automatic
   groups;
4. generated only when some group has a `_normal_automatic` record (any
   switch value: with `-no` the Professional still generates it); otherwise the
   record is absent, even if the input file gave one;
5. computed from the current node coordinates, once, and again after a mesh
   change (`control_mesh_delete_element` probe: element 5 goes from (0,0) to
   (0,1)); NOT after deformation (`mesh -follow_material` 90 degree
   rotation keeps (-0.707,-0.707); a rotation followed by an element
   deletion gives the rotated normal).

Agreement GNU vs Professional on all probes: 5e-13 (print precision),
except the curved quadratic sides (see below).

## Implementation

- `tochnog.h` / `tochnog-mod.h`: enum `ELEMENT_NORMAL` appended before
  `LAST_DUMMY` (both headers in sync); prototypes `element_normal_set()`,
  `element_normal_needed()`, `element_normal_automatic()` next to
  `area_node_dataitem()`.
- `database.cc` (after `ELEMENT_MIDDLE`): `element_normal`,
  DOUBLE_PRECISION, `data_length` = ndim, `external` 1 (printed in the
  database and accepted in an input/restart file), `version_all` 0
  (VERSION_NORMAL only), class ELEMENT, required ELEMENT.
- `area.cc` (end of file, reuses the static `border_nodes_*` side tables of
  `area()`):
  - `element_normal_sides()`: side table per element type (bar2 in 1D;
    tria3, tria6, quad4, quad6, quad9, quad16 in 2D; tet4, hex8, hex27 in
    3D) and the side kind (end point, Lagrange line, linear triangle, k x k
    lexicographic face); a `pass` argument (default 0) returns a second
    side set for the continuum quad6 only (C131, 2026-12-09): pass 0 the
    two 3-node xi sides (`border_nodes_quad6_xi`), pass 1 the two 2-node
    eta sides (`border_nodes_quad6_eta`); the side loop of
    `element_normal_set()` runs both passes. The Professional's quad6
    corner weights are not the consistent ones (class D
    C131-QUAD6-NORMAL: straight probes fit 2 Ll / (3 Lb), a curved xi side
    fits neither the consistent, lumped nor grad-integral rule nor any
    node order of the 3 x 2 tensor);
  - `element_normal_lagrange()`: 1D Lagrange shape functions (equally
    spaced nodes on [-1,1]) and derivatives;
  - `element_normal_side_weights()`: consistent nodal side normals, 4-point
    Gauss per direction (full-precision constants in the file; exact for
    all supported sides);
  - `element_normal_needed()`: any `GROUP_MATERI_PLASTI_TENSION_DIRECT_
    NORMAL_AUTOMATIC` / `..._MOHR_COUL_DIRECT_NORMAL_AUTOMATIC` record;
  - `element_normal_set()`: returns unless needed and absent; builds a
    node -> side-bearing element list (CSR), tests every side of every
    side-bearing element against the elements of its first node,
    accumulates the oriented consistent weights per node, normalizes
    (relative threshold 1e-12 of the summed contribution sizes), then PUTs
    the normalized sum per element (array_normalize threshold 1e-10, zero
    otherwise; -0 printed as 0).
- `top.cc` `iteration_start()`: calls `element_normal_set()`. This runs
  before every `element_loop()` and outside the parallel element loop
  (allocation there aborts with "Data is allocated in a parallel loop").
- `mesh.cc` `mesh_has_changed()`: `db_delete( ELEMENT_NORMAL,
  VERSION_NORMAL )` (only for VERSION_NORMAL: the record has no other
  version). This is what regenerates the record after mesh changes and
  discards input values at the start (top() calls mesh_has_changed).
- `materi.cc` `materi()`: since C14 (2026-10-02, `d17461e`) each direct
  law gets its own normal through `direct_normal_get()`: the law's
  explicit `_normal`, else `ELEMENT_NORMAL` (GET_IF_EXISTS) when that
  law's own `_normal_automatic` is `-yes`, else zero (`mc_normal`,
  `ten_normal`). The cross product and the out-of-bounds reads are gone.
  A `-no` law never reads the record: with both normals zero
  `set_stress()` takes the full principal-stress cut-off
  (`materi_direct_full_mc`), as the Professional. The zero-normal input
  error below applies the same per-law rule (2026-10-03).

## Zero-normal input error (2026-10-01)

- `area.cc` `element_normal_automatic( gr )` (prototype in both headers):
  returns the first `_normal_automatic` record of group `gr` that is
  switched `-YES` and actually defines the plane of ITS OWN law, i.e. a
  law is skipped only when that same law has an explicit
  `GROUP_MATERI_PLASTI_TENSION_DIRECT_NORMAL` /
  `..._MOHR_COUL_DIRECT_NORMAL` (same precedence as `direct_normal_get()`
  in `materi.cc`); the explicit normal of the other law does not count.
  Tension is tested before mohr_coul. Until 2026-10-03 the check was
  group-level (any explicit normal returned 0), so explicit MC normal +
  `tension_direct_normal_automatic -yes` on a zero-normal element ran
  silently with the tension principal cap.
- `area.cc` `element_normal_set()`: when the normalized element normal is
  zero, the element has a side table (`element_normal_sides()`, i.e. an
  isoparametric element that reaches `materi()`) and
  `element_normal_automatic( element_group )` is nonzero, it prints the
  message with `pri()` and stops with `db_error( automatic_record, gr )`
  (the usual input-error idiom: "Error detected for data item/record",
  exit `TN_EXIT_STATUS`). The explicit-record name in the two hint lines
  (`explicit_normal`) matches the triggering automatic record. Because
  the check sits in the generator, it also fires after
  `mesh_has_changed()` (element deletion, ...), and after a restart
  (the record is always regenerated).
- Message (single row of 3 quad4, `element_normal2d_row_error1`):

```
Error: element_normal is zero for element : 2
Error: element_group of that element is : 0
The element is not on the mesh boundary (interior element,
or its opposite boundary sides cancel), so its normal cannot
define the direct cut-off plane of : group_materi_plasti_tension_direct_normal_automatic
Restrict the element group to the boundary interface layer,
or give the normal explicitly with : group_materi_plasti_tension_direct_normal
If the element rests on a supported face (e.g. a single row
of elements on a support), give that face normal with : group_materi_plasti_tension_direct_normal
Error detected for data item : group_materi_plasti_tension_direct_normal_automatic
Error detected for record : 0
```

- Professional 02-08-2026 on the same inputs: "Program error, assertion
  failed ... Error for: : !array_null( directions, MDIM*MDIM )" (rc 0,
  "Error detected for input file" in `tochnog.log`). Same outcome (the
  calculation stops), readable message in the GNU.
- Tests: `validation-suite/test-2014/materi_direct_auto.dat` (single hex8,
  now an expected-error test) and `validation-suite/test-2026/
  element_normal2d_row_error1.dat` carry an `EXPECTED_ERROR: <text>` line
  in their leading comment; `scripts/build_safe.sh`
  `expected_error_ok()` passes them only on rc=1 + that text. Companions
  `element_normal2d_row_explicit1` (explicit normal 0 1) and
  `element_normal2d_row_layer1` (automatic group only on the end
  elements) run on both binaries with identical `.dbs` values.
- Per-law tests (2026-10-03): `element_normal2d_row_mixed_error1`
  (explicit MC normal 0 1 + `tension_direct_normal_automatic -yes`, same
  row; expected error naming element 2 and the tension records; old
  binary rc 0, Professional assertion `!array_null( directions,
  MDIM*MDIM )`) and `element_normal2d_row_mixed1` (explicit tension
  normal + `mohr_coul_direct_normal_automatic -yes` on the end elements
  only, nonzero normals; runs, elastic values equal to the
  Professional).

## Hardcoded parameters

- 4-point Gauss rule (exact up to degree 7: quad16 lines need degree 5,
  hex27 faces degree 5 per direction).
- Node-normal threshold: |sum| <= 1e-12 * sum|contributions| -> zero.
- Element-normal threshold: `array_normalize` (|sum| < 1e-10 -> zero).

## Pending / differences

- Zero element normal with `_normal_automatic -yes`: the Professional
  aborts with an assertion, the GNU stops with a readable input error
  (same outcome; see above).
- RESOLVED 2026-10-02: `materi()` used `ELEMENT_NORMAL` whenever a
  `_normal_automatic` record existed, also with the switch `-no`. The
  branch now uses `element_normal_automatic( gr )` instead of
  `db_active_index`. Tests `validation-suite/test-2026/
  element_normal2d_column_switch_{yes,no}1` (column of 2 quad4 of
  `element_normal2d_column1`, upper element `tension_direct 0`, stretched
  in x): `-yes` gives `sigxx` 1 at nodes 1/3/5/6 on GNU and Pro (plane
  cut-off with normal (0,-1) does not limit sigxx); `-no` gives `sigxx`
  1 / 0.5 / 0 / 0 at nodes 1/3/5/6 on GNU and Pro (full principal-stress
  cut-off in the upper element). The old binary gave 1 at nodes 5/6 with
  `-no` (target failure). The record itself is still generated with `-no`
  on both.
- Curved quad9/tria6 sides: the Professional does not follow the
  consistent rule (probe `q9d_2x2`/`t6d_2x2`: some node normals come out
  axis-aligned, e.g. (0,-1) on a side whose normal is (-0.6,0.8)); not
  reproduced. Re-measured 2026-11-29 (one quad9, top mid node at y 1.2):
  node 7 Professional (0.749838, -0.661622), GNU (0.874157, -0.485643);
  none of the consistent / unit-normal / W_k x nodal-normal rules gives
  the Professional value, which also differs from the Professional's own
  `node_force_edge_normal` (0.624695, -0.780869). Class D
  C14-CURVED-NORMAL (owner 2026-11-29).
- Element types without a border table (tet10, hex20, hex64, prism6, quad8,
  ...) contribute no boundary side.
- Quadratic prisms (C133, 2026-12-09): `element_normal_sides` returns
  the tria6 faces (kind 4) in pass 0 and the lateral faces in pass 1
  (prism18 3x3 kind 3, prism12 3x2 kind 6, prism15 8-node serendipity
  kind 7), with the `border_nodes_prism*` tables of `area()`.
  `element_normal_side_weights` integrates kinds 4/6/7 with
  `prism_face_shape` (7-point Dunavant on the triangle, 4x4 Gauss on
  the lateral faces); kind 7 uses N^2 weights rescaled to the face
  integral of n (the consistent serendipity corner integrals are
  negative). `mesh_boundary_sides` inherits the prisms, so
  `node_boundary` / `element_boundary` follow (= Professional on the
  probe: the centre node of a shared prism18 lateral face is interior).
- `node_normal` (C14, 2026-11-29): enum `NODE_NORMAL` (both headers),
  `database.cc` after `element_normal` (DOUBLE_PRECISION, ndim, external
  1, VERSION_NORMAL only, class NODE so `mesh_has_changed` deletes it with
  the other node records). `element_normal_set` writes it for every
  active node right after normalising the node normals. Agreement with
  the Professional on the straight probes `element_normal2d_corner1` and
  `_row_layer1`: 5e-13. `node_boundary` / `element_boundary` with the
  automatic normal (the Professional prints them; the GNU only with
  `mesh_boundary -yes`) and `global_normal` are not implemented.
- A restart from a `.dbs` recomputes the normal from the current node
  coordinates (mesh_has_changed at the start of top()); the Professional
  restart behaviour was not measured.
- `mohr_coul_direct` plane mode with the automatic normal: the normal now
  matches the Professional, but a sheared-column probe still differs in
  the state (backlog C14 item 4, plane return `materi_direct_cutoff`).
- Nodal strain recovery differs in `tension_direct1` (`eptyy` 0.667 vs
  0.5 at the middle nodes): audit cluster K11, unrelated to this record.

## Differences with the Professional version

- **Curved-side node normals** (class D C14-CURVED-NORMAL, owner
  2026-11-29; BACKLOG C14 (2)(3)). GNU: consistent rule also on curved
  quad9/tria6 sides; `node_normal` printed. Professional 02-08-2026: no
  identified rule on curved sides; also prints `node_boundary`,
  `element_boundary` and accepts `global_normal -yes` (GNU: on user
  demand). Index:
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- **zero `element_normal` with `_normal_automatic -yes`** (GNU extension /
  input dialect; BACKLOG C14 (1)). GNU: Readable input error (element,
  group, remedies), also for the mixed explicit/automatic case. Professional
  02-08-2026: Aborts on an internal assertion (`!array_null( directions,
  MDIM*MDIM )`). Both stop. Status: Diagnostic difference only (commits
  `a8d6452`, `b7f3522`). Index:
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
