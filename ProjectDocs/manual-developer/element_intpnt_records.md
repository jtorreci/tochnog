# element_intpnt_h / _iso_coord / _method / _npoint / _coord / _detf / _dof_average (developer)

## Where

- `polynom.cc`, `element_intpnt_set()`: called at the end of `top.cc`
  `step_start()` (serial, after every mesh operation of the step and
  before the parallel element loop, where db allocation is not allowed;
  also on the `step_start( NO, ...)` path of a control index without
  time steps). For each active element:
  - interface group (`GROUP_INTERFACE` active):
    `element_intpnt_interface()` builds the layout of
    `interface_element()` (`interface.cc`): one point per facing pair
    (i, i+ns1), h = 1/2 on both nodes; 2D ns1 = 2..4 and 3D ns1 = 4 / 9
    Lobatto points (`integration_lobatto()`), method `-LOBATTO`; 3D
    ns1 = 3 (prism6) the triangle corners, method 0. Other interface
    shapes (bar2 with ns1 = 1, ...) get no records.
  - otherwise only the shapes `pol()` integrates, with the matching
    dimension and node count (`element_intpnt_supported()`: bar2/3/4 in 1D;
    tria3/6, quad4/9/16 in 2D; tet4/10, prism6/15, hex8/27 in 3D): one
    `pol()` call on the `NODE` coordinates (VERSION_NORMAL, old = new), then
    `npoint`, `h`, and the two new thread-local outputs of `pol()`.
  - every element with records (interfaces included): `_coord` = sum h x
    the `NODE` coordinates, `_dof_average` = mean over the
    `db_len(ELEMENT_INTPNT_DOF)/nuknwn` points (nuknwn zeros without the
    record); non-interface elements: `_detf` = 1 + sum_i dN/dx_i u_i
    (`new_d` of the same `pol()` call, `NODE_DOF` `dis_indx`), + u_r/r
    with `group_axisymmetric -yes`, 1 without `materi_displacement`.
- `print_db.cc`, `print_database()`: calls `element_intpnt_set()` before a
  full database print (`-YES`, `-EVERYTHING`, `-PRINT_LASTDATABASE`,
  VERSION_NORMAL) so `_detf` / `_dof_average` show the printed state (the
  Professional prints the end-of-step values); a static flag stops the
  recursion through an error exit that prints the database. Not with
  nuknwn 0: such a run keeps the rule records of its last `step_start()`
  (the mesh-operation tests print them unchanged) and gets no
  `_coord` / `_detf` / `_dof_average` (a 0-length PUT is a db error).
- `polynom.cc`, `pol()`: `pol_method_used` (the final
  `integration_method` of the tensor branch, after the SRI and C71/C80
  switches; 0 for the triangle, tetrahedron and prism branches) and
  `pol_iso_used[MPOINT*MDIM]` (the point coordinates, point-major), both
  `static thread_local`, written by every `pol()` call and read only by
  `element_intpnt_set()` right after its own call. Chosen over a capture
  pointer argument: no signature change for the other `pol()` callers
  (`elem.cc`, `calcul_force.cc`) and no shared state across threads.
- `database.cc`: `ELEMENT_INTPNT_H` and `ELEMENT_INTPNT_ISO_COORD`
  DOUBLE_PRECISION, `DATA_ITEM_SIZE`, variable length; `ELEMENT_INTPNT_METHOD`
  and `ELEMENT_INTPNT_NPOINT` INTEGER, length 1; all `print_only`, class
  ELEMENT. Enums appended before `LAST_DUMMY` in `tochnog.h` and
  `tochnog-mod.h`; prototype `element_intpnt_set()` in both headers.

## Implementation details

- No effect on the results: `pol()` resets its thread-local recovery
  state (`stress_recovery_*`, `lumped_hrz_active`) at every call and the
  element loop calls `pol()` again before any reader; the element shape
  check (`check_element_shape_factor`) is set to 0 during the serial call
  (same pattern as `pef_element_internal_forces_pol()`, `calcul_force.cc`),
  so no warning is printed twice.
- Iso coordinates per branch: tria3 `-minimal` (1/3,1/3), `-maximal` the
  nodes (1,0),(0,1),(0,0); tria6 (L1,L2); tet10 (L1,L2,L3); tet4 (L1,L3,L2)
  because the tet4 branch puts L3 on node 2 and L2 on node 3 (the
  Professional convention is coordinate k = h of corner k; the `-maximal`
  points are listed in the Professional order, point k+1 with 1/2 on
  corner k, since 2026-11-02: TET4-MAX-ORDER resolved); prism6
  (L1, L2, 2 zeta - 1) because the GNU prism6 reference cell has zeta in
  [0,1] and the Professional prints [-1,1]; prism15 (L1,L2,zeta); tensor
  elements (xi, eta, zeta) up to ndim, xi fastest.
- Measured on the Professional 02-08-2026 (omen probes, every element type
  of the tests): the records exist in every run with no switch; truss,
  beam and spring elements get none; tria3 / tria6 / tet4 / tet10 / prism6
  and the prism6 interface print method 0; `-reduced` prints `-reduced`.
- The axisymmetric C71 / C83 / C80 switches use the radius of the
  undeformed `NODE` coordinates (the element loop uses the current ones);
  equal unless a large-displacement mesh moves a node onto the axis.

## Hardcoded parameters

- `element_intpnt_coord` (at most 27 x 3), `_detf` (27) and
  `_dof_average` (nuknwn <= MUKNWN) fit in `DATA_ITEM_SIZE`.
- The interface layouts (ns1 ranges, the prism6 corner order) are the
  measured Professional ones, not derived from a rule table.

## Records longer than DATA_ITEM_SIZE (INTPNT-H-LENGTH, 2026-11-30)

- `element_intpnt_h` is a `variable_length` item (database.cc, the C129
  mechanism of `bounda_time`): the dense slot keeps 190 values, the whole
  record lives in `db_long`; `db_dbl()`/`db_len()` return it whole (the
  `.dbs` writer), `db()` GET of a longer record stops with an error
  instead of overflowing a caller buffer.
- `create_element()` (create.cc) copies every element record through a
  buffer of its own `db_len()` length, a `variable_length` record longer
  than its data length by `db_dbl()`. The old 190-value buffer overflowed
  on a hex27 (`element_matrix_unknowns` 11286, `element_matrix_values`
  5643, `element_intpnt_h` 729) in `control_mesh_mirror` and
  `control_mesh_duplicate_element_group`.

## Shortened records (2026-12-01)

- `db()` PUT writes the terminator after the new values and clears the
  rest of a longer previous record up to the old terminator: `db_len()`
  bisects for the terminator and assumes only terminators follow it. A
  1-point rule written over the copied 5-point rule of a duplicated tet4
  `-maximal` element gave the old length with a DBL_MAX inside. Normal
  case cost: one comparison.

## Tests

- `element_intpnt_quad4_1`, `_tria3_1`, `_interface_quad4_1`, `_1d1`,
  `_2d1`, `_3d1`, `_interface2d1`, `_interface3d1`, `_hex27_duplicate1`
  (`intpnt_check`, `intpnt_h_long`); `_coord_detf1`, `_detf_nodisp1`,
  `_duplicate_step1`, `_duplicate_last1` (`intpnt_rec`), all in
  `scripts/build_safe.sh`.
