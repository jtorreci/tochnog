# node_lhside (printed record, C184)

## Where implemented

- `database.cc`: `external[NODE_LHSIDE] = 1` (was 0), so the record is
  printed in the `.dbs` and accepted on input.
- `post.cc` `node_rhside_recovered_absolute()` (C182, called from `top.cc`
  after the step): for every incrementally recovered materi slot it also
  sets `node_lhside[ipuknwn]` to the absolute stress-recovery denominator
  `NODE_LHSIDE[stres_indx/nder]`.

## Implementation details

- The Professional 02-08-2026 prints `node_lhside`: 0 for the velocity
  dofs (Bi-CG and Pardiso), the number of adjacent elements for every
  recovered materi dof, independent of the element volume (probes scratch
  `c182` m/p/q, 2x2 quad4; `c184` r/s/v, two quad4 of widths 1 and 3).
- The GNU absolute recovery (stress, kappa) already stores the element
  count there. The incremental recovery (strain tensors, per-model
  plastic strains, f, work) stored `sum volume * w / dt`; after the step
  those slots now take the stress denominator, so
  `node_rhside = node_lhside * node_dof` for every recovered dof.
- `iteration_start()` (`top.cc`) resets the record with `db_set_dbl`, so
  an input value (now accepted, `external = 1`) is inert.
- Only reported values change: after the step no solver code reads the
  recovered slots of `NODE_LHSIDE`; the next iteration reassembles it.

## Hardcoded data / pending

- Requires `materi_stress` (stress-slot denominator), as C182; without it
  the strain slots keep the incremental weights (not measured on the
  Professional).
- The velocity slots keep the GNU diagonal contributions (`node_stiffness`,
  `node_damping`, contact penalties); the Professional print with those
  was not measured.

## Verification

Test `test-2026/node_lhside1` (two quad4 of widths 1 and 3, von Mises;
targets are the Professional values at nodes 2 and 3, velocity, strain,
elastic and plastic strain, kappa, f, work and stress slots; RED old
binary: the record did not exist on output).
