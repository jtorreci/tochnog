# groundflow_pore_pressure_groups

## Files and functions

- `groundfl.cc` — `group_type_has( element_group, type )` (1 when the
  `group_type` holds `type`) and `group_type_has_groundflow()`;
  `groundflow_static_pressure_group()` reuses it. Prototypes in `tochnog.h`
  / `tochnog-mod.h`.
- `materi.cc` — `materi()`, forces on nodes: the pore pressure
  (`groundflow_phreatic_coord` total pressure, `groundflow_pressure_factor`,
  fill factor, `group_groundflow_total_pressure_tension`) is added to
  `total_new_sig` only when `groundflow_pressure &&
  group_type_has_groundflow( gr )`.
- `interface.cc` — `interface_element()`, before the mechanical assembly:
  `crack_pres_ip[ns1]`. For a group with `-materi` (and
  `materi_velocity`, `groundflow_pressure`): with `-groundflow`, the mean
  of the two nodal total pressures of the pair; on an open pair the crack
  record may replace it (see
  `group_interface_groundflow_total_pressure_tension`). Added to
  `stress_normal_ip` in the rhs only.

## Implementation details

- Professional 02-08-2026 probes (scratch `ipc`, gen.py, gen2.py, gen3.py):
  block `-materi` / interface `-materi`: no pressure; interface
  `-groundflow`: faces loaded with the pair mean (sides -4 / -2 -> -3), the
  total pressure `h - rho*g*z` (elevation 1), open or closed (closed:
  `kn*u + P` = block stress, recorded interface stress `kn*u`); a
  groundflow-only interface (no `-materi`) gets no load
  (`groundflow_interface_velocity2`: strain 0).
- `groundflow_phreatic_only -yes` removes `-groundflow` from the unlisted
  groups, which now carry no pore pressure: `groundflow_phreatic_only1`
  equals the Professional (top disy -5.464051542641e-03; before
  -5.408e-03).
- Differential on the 99 groundflow / interface inputs of the suite: only
  the three tests above change.

## Verification

- `test-2026/groundflow_pore_pressure_groups1` (targets = Professional,
  1e-10), `groundflow_phreatic_only1` (new target), and
  `interface_groundflow_total_pressure_tension1` (re-derived); all three
  fail on the previous binary.

## Hardcoded parameters / pending refactorings

- The face pressure is an explicit load (rhs only, no tangent term on the
  head).
- The `-groundflow` group without groundflow data is accepted (the
  Professional stops).
