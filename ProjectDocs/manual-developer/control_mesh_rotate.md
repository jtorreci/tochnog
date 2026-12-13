# control_mesh_rotate

## Files and functions

- `rotate3d.cc` — the 2D -> 3D sweep (BACKLOG C46c, 2026-11-29):
  `mesh_rotate_to_3d(icontrol)`, `rotate3d_mark_input()`,
  `rotate3d_program_put()`, `rotate3d_pending()`, `rotate3d_exec()`.
- `top.cc` — `step_start`: with `ndim==2` and `CONTROL_MESH_ROTATE` on the
  index, `mesh_rotate_to_3d( icontrol )` then `exit_tn( -YES )`; the
  standalone `control_mesh_rotate_angle` (2D rotation) is only reached
  without the sweep.
- `miscel.cc` — `exit_tn`: skips the target check when a sweep is pending
  (the 3D run checks them) and calls `rotate3d_exec()` before `exit(0)`.
- `input.cc` — `rotate3d_mark_input()` at the end of the data part.
- `tn.cc` — `rotate3d_program_put( argv[0] )`.
- `area.cc` — `prism6` faces (2 triangles + 3 quadrilaterals in two passes,
  as the quad6); the 3D face area is chosen by the face size
  (`nnol_side` 3 / 4 / 9), no longer by the element name.
- `mesh.cc` — `mesh_rotate_3d(nrot)`: the older GNU behaviour, kept for a
  model with `number_of_space_dimensions 3` (one 90 degree copy).

## Design

The dimension of a run never changes (`ndim` sizes every record at
`db_initialize`). The 2D run writes a complete 3D input and the program is
re-executed on it (`execv` of `/proc/self/exe`, `argv[0]` as fallback;
`_spawnv` on Windows):

1. `rotate3d_mark_input()` remembers which records the input gave; only
   these (with their current values) are candidates for the 3D input, so
   the output records of the calculation are never copied.
2. `mesh_rotate_to_3d`:
   - checks every given record: dimension-dependent records without a
     translation stop with `rotate3d_error` naming the record
     (`rotate3d_untranslated`); nothing is dropped silently;
   - the 3D dof layout is derived from the 2D one (`DOF_LABEL`,
     `DOF_SCAL_VEC_MAT`): a vector gets its z component, scalars and the
     6-component tensors keep their size (`rotate3d_layout`);
   - writes the swept nodes (theta 0 keeps the 2D numbers, copy k adds
     k*N, axis nodes once), `node_start_refined`, the rotated `node_dof` /
     `node_dof_start_refined` (`rotate3d_value`: vector
     `(v_r c, v_r s, v_y)`, tensor `T = sum S_ab e_a e_b` with
     `e_r = (c, s, 0)`, `e_axial = (0, 0, 1)`, `e_hoop = (-s, c, 0)`);
   - writes the elements (orientation fixed by swapping the two angle
     layers when the volume is negative) and their `element_intpnt_dof`
     (`r3_write_intpnt`) plus `element_dof_initialised 1` (without it
     elem.cc initialises the points again from the nodes in the first
     step and the transfer is lost);
   - writes the boundary conditions (`rotate3d_boundary`) and
     `time_current`, then the main file: initialisation with ndim 3,
     `global_element_dof_from_node_dof -yes`, the include, the copied
     records (`rotate3d_copy_record`: controls with index > icontrol,
     geometry references -> `geometry_list` of the swept nodes, dof names
     translated by `rotate3d_label`) and the loads (`r3_write_load`).
3. `exit_tn` of the 2D run writes its usual output and calls
   `rotate3d_exec()`.

## Integration-point transfer

Default rules only (checked in `r3_intpnt_2d`): quad4 2x2 Gauss, tria3
1 point in 2D; hex8 2x2x2 (point (i, j, l), xi fastest, = 2D point (i, j)
at the angle of its position), prism6 6 points (3 area points x 2 Gauss
levels in zeta in [0, 1]), tet4 1 point: these take the 2D field at their
(r, z) through the inverse bilinear map of the quad4 and the Lagrange
interpolation between its Gauss points (`r3_intpnt_eval`). Any other rule
falls back to `node_dof` (warning).

## Boundary conditions

`r3_selection` resolves the node selection of a bounda record as bounda.cc
does (`-ra`, `-all`, `-node_set`, a geometry through `geometry()` with
PROJECT_EXACT on `node_start_refined`, one node). `r3_write_bounda` writes
one `bounda_dof` per `geometry_list` chunk of at most DATA_ITEM_SIZE nodes
with a copy of the `bounda_time`. A radial dof uses
`bounda_dof_cylindrical i 0. 0. -1. 0. 0. 1.` (bounda.cc applies it only
when the first point is not the origin). The cut planes of a partial sweep
skip the nodes whose in-plane velocity is already prescribed; an end angle
that is not a multiple of 90 degrees gets `mpc_node_number k n -velx n
-vely` with factor `cos a / sin a` (slave velx, as the `-veln` mpc).

## Tests

`validation-suite/test-2026/mesh_rotate_sweep1`, `_bounda1`, `_intpnt1`,
`_force1`, `_force_prism1`, `_sweep_error1`, `_force_error1`
(`scripts/build_safe.sh`). The generated `*_rotate3d*.dat` are outputs
(`.gitignore`).

## Pending

- Not translated yet (error): `bounda_dof -veln`, the other `bounda_*`
  companions (sine, radial, factor, ...), `force_point`, radial loads,
  `force_element_edge_*` companions other than geometry/time, `mpc_*`,
  contact, slide, tendon, crack, `post_point` / `_line` /
  `_quadrilateral`, a second `control_mesh_rotate`.
- quad9 / tria6 sweeps (hex27 / prism18).
