# interface_prism12

The interface `-prism12` (two tria6 sides, 7 integration points),
PRISM12-INTERFACE, 2026-12-06.

## Where

- `elem.cc` — the old refusal of an interface `-PRISM12` is gone; the
  element goes to `interface_element()`.
- `interface.cc`
  - `interface_npoint( name, nnol )`: number of integration points of an
    interface element: 7 for `-PRISM12`, `nnol/2` otherwise. Every reader
    that sized the per-point histories with `nnol/2` uses it.
  - `interface_element()`: `nnol = 12` for `-PRISM12`; refuses
    `groundflow_pressure` / `condif_temperature` (their couplings assemble
    per facing node pair). Normal frame from the side-1 corners 0, 2
    (`ic1`), 5 (`ic2`), also in the updated-geometry branch; first tangent
    `t1 = (c0 - c_ic2)/|...|`, the `-PRISM6` rule (C141).
  - Point interpolation matrix `n_ip[ip*npair+ipair]`: the identity for the
    other interfaces (point = facing pair, bit-identical to before), the
    tria6 shape functions at the 7 points for the prism12
    (`prism12_shape( L1, L2, -1 )`, its first 6 values). Weights `w_ip`
    from the tri7 table times the side measure (the two triangles 0-2-5 of
    the corners).
  - The jump per pair `du_pair` from the node velocities, then
    `du_ip = n_ip du_pair`; the assembly loops over points x pairs with
    `n_ip[ia] n_ip[ib]` factors (skipped when 0, no multiply when 1).
- `polynom.cc` — `element_intpnt_interface( name, ... )`: for `-PRISM12`
  `npoint 7`, `method 0`, `iso = (L1, L2, 0)` and `h = N_a/2` on both
  sides (the Professional records, probe p12).
- `miscel.cc` — `element_dof_interface_set()`: when the points are not the
  facing pairs (`npoint != nnol/2`), `element_dof` is the least-squares
  tria6 fit `(A^T A) v = A^T value`, `A[ip][a] = 2 h[ip][a]`, solved by
  Gauss elimination with partial pivoting per dof.
- `top.cc` — the interface record lengths use the maximum
  `interface_npoint()` over the interface elements.
- `data.cc` — the strain / force reset loops use `interface_npoint()`.
- `tochnog.h`, `tochnog-mod.h` — prototype of `interface_npoint()`.

## Hardcoded data

- The 7-point tria6 rule (Dunavant degree 5: centroid weight 9/40, the
  `(6 +- sqrt(15))/21` points) is written in `interface.cc` and in
  `polynom.cc` (`tri7` tables, same order as `pol()` and the Professional
  `element_intpnt_iso_coord`). Pending refactor: one shared table.
- The magic `7` of `interface_npoint()`.

## Verification

- Professional 02-08-2026 probes (scratch p12): one prescribed prism12
  interface, normal and tangential quadratic jumps on an oblique face:
  `element_interface_intpnt_strain` / `_stress`, `_strain_average` /
  `_stress_average`, `node_rhside` of the 12 nodes, `element_intpnt_h` /
  `_iso_coord` / `_coord` / `_dof`, `npoint`, `method`: equal to 1e-9
  relative. The direction record: the GNU writes
  `element_interface_intpnt_direction`, the Professional
  `element_interface_direction` (pre-existing naming, the same t1).
- A solved model: two `-prism15` blocks with the interface: node
  displacements and point stresses = Professional to 1e-6 relative
  (iteration convergence). Tests `interface_prism12_1`,
  `interface_prism12_2`; `prism12_interface_error1` now pins the ground
  flow refusal.
- RED: the base binary stops with "Error: an interface -prism12 is not
  available yet".
- The existing interfaces (`-quad4`, `-quad6`, `-hex8`, `-hex18`,
  `-prism6`) keep the identity `n_ip`; the full suite is unchanged.

## Differences with the Professional version

- PRISM12-INTERFACE-NODAL (class D): the Professional `element_dof` of
  the interface does not reproduce the point field (see the user page).

## Pending

- Ground flow and heat couplings of the interface for the prism12.
- `control_mesh_convert` / `control_mesh_generate_interface` creation.
- The hex18 updated-geometry branch takes the normal from coord[1] and
  coord[2] (collinear nodes); pre-existing, not touched here.
