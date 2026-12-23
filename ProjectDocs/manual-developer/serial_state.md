# Serial control and assembly state (P3.4)

Stage P3.4 of [the P3 plan](p3_database_plan.md) (wave 4 team C): the serial control flags, the
run-owned random-generator sequence, and the serial assembly scratch move out of the legacy
file-scope and function-`static` globals into `tn::SerialState`, reached through
`tn::current_run().serial`.

## Purpose and scope

The port must make a second sequential calculation in one process possible without changing the
first run's behavior. The state listed below survives a call today (file-scope globals and
function-`static` variables), so it has to live inside the run context, not in the process. This
stage moves only the state in the team's edit surfaces; a fresh `tn::RunContext` holds the former
defaults verbatim, so a fresh context restarts every warning, counter, snapshot and the RNG stream.

Output stays byte-identical: evaluation order, the order of calls that consume shared state, and
every message schedule (a once-per-run warning still prints exactly once per run) are unchanged.

## Implementation

- `serial_state.h` declares `tn::SerialState` inside `namespace tn`, with one sub-struct per source
  file. Every initializer is copied verbatim from the former definition: a static zero became an
  explicit `= 0` / `{}`, non-zero defaults (`-1`, precision `1.e-3`, factor `1.`, stride `1`,
  `LONG_MAX`, `NODE_START_REFINED`) stay as written. Member initializers only: no constructor logic,
  no `reset()`.
- `run_context.h` adds one `#include "serial_state.h"` and one member `SerialState serial;` to
  `struct RunContext`.
- `tochnog.h` drops the `extern` declarations of the moved state (`material_state_post_pass`,
  `inertia_summed_on`, `inertia_summed_acc`, `node_inertia_materi_filled`, `node_inertia_materi`).
- Each source file reaches the state through `tn::current_run().serial.<sub>`. Functions with loops
  take `auto &st = tn::current_run().serial.<sub>;` once at entry; parallel readers hoist the
  reference once per function so they read the run installed on the worker (P3.1 installs the
  context on every worker for the duration of a dispatch).

### Pointer workspaces became vectors

`node_nel`, `node_lhside`, `node_rhside`, `node_dof_tmp` (`elem.cc`), `node_inertia_materi`
(`elem.cc`, read by `general.cc`), `sen_freeze_dis` (`area.cc`), `clone_map` (`data.cc`),
`pef_vel_prev` (`calcul_force.cc`) and `post_node_in_range` (`post.cc`) were `long int *` /
`double *` pointers into locally owned buffers. They are now `std::vector` members with identical
indexing and identical growth points: an empty vector is the former `NULL` pointer, and each call
re-sizes (`assign`) exactly where the former code allocated (`get_new` + `array_set`). The `-1`
sentinel fill of `clone_map` and the zero fill of `pef_vel_prev` on growth are preserved.

### RNG stream

`iset`, `gset`, `ix1`, `ix2`, `ix3`, `r[98]` and `iff` of `math.cc` (`scalar_ran_normal` /
`scalar_ran_uniform`) are one run-owned sequence in `SerialState::math`. Call order and negative-seed
reinitialization are unchanged; the streams are not split. `scalar_ran_normal` still consumes the
uniform generator in pairs and caches every second value; a negative reseed reinitializes the uniform
stream without clearing the cached normal value.

## Inventory

### Moved into `tn::SerialState`

| Sub-struct | State (former definition) |
|---|---|
| `top` | `step_history_skip`, `step_start_control_entry`, `timestep_control_entry`, `bounda_rhside_snapshot`, `bounda_rhside_snapshot_max_node`, `first_step_last_icontrol`, `material_state_post_pass`, `warned` (`control_system_call`) |
| `calcul` | `calcul_modify_multiply`, `calcul_modify_limit`, `calcul_modify_absolute`, `calcul_modify_factor`, `calcul_modify_lower`, `calcul_modify_upper` |
| `area` | `sen_freeze_active`, `sen_freeze_last_icontrol`, `sen_freeze_max_node`, `sen_freeze_dis` |
| `elem` | `node_nel`, `node_lhside`, `node_rhside`, `node_dof_tmp`, `inertia_summed_on`, `inertia_summed_acc`, `node_inertia_materi_filled`, `node_inertia_materi` |
| `general` | `groundflow_apply_skip` |
| `calcul_force` | `pef_vel_prev`, `pef_vel_prev_len`, `pef_vel_prev_init`, both `warned_*` sets (`msf_2d`, `msf_3d`) |
| `data` | `clone_map`, `clone_map_len` |
| `extrude` | `extruded` |
| `nonloc` | `nonlocal_softvar_stride` |
| `math` | `iset`, `gset`, `ix1`, `ix2`, `ix3`, `r`, `iff` |
| `materi` | `sri_warning_done` |
| `stress` | `plasti_uncon_pass`, `plasti_uncon_pass_element`, `plasti_uncon_steps`, `plasti_uncon_points_max`, `plasti_uncon_element`, `plasti_uncon_cap`, `plasti_uncon_time` |
| `post` | `post_node_in_range`, `post_found_element`, `post_point_search_group`, `post_point_search_coord`, `post_point_search_eps` |

### Deferred (consumers outside this unit's edit surfaces)

Per the shared factory pattern, a moved global that is declared `extern` in `tochnog.h` (or another
header) and used by a file outside the unit's allowed surfaces stays where it is:

- `top.cc` `step_first_of_control` — read by `hypoplas.cc`.
- `elem.cc` `delete_capture_iteration` — read and cleared by `so.cc`.
These move in a later wave when their consumers are in scope.

`general.cc` `disp_primary_reference` was deferred the same way and moved in wave 8: it is now
`tn::SerialState::general.disp_primary_reference` (default `-NO`). `so.cc` sets it around the auxiliary
reassembly; `elem.cc`, `materi.cc`, `truss.cc` and `materi_dynamic_effective()` (`general.cc`) read it through
`tn::current_run()`. Worker threads install the run's `RunScope` (`sysposix.cc`), so they read the same value.

## Verification

- `tests/unit/serial_state_test.cc` checks the documented defaults of every state substructure,
  the independence of two fresh contexts, and that a fresh context restarts the known RNG sequence
  of seed `-5`. Interleaved uniform and normal calls also pin each scope's independent stream and
  cached normal value.
- `tests/unit/p3_math_rng_test.cc` (P3.0) still pins the RNG sequence; it only gained a `RunScope`.
- The factory full gate proves byte identity against the frozen C oracle on 2181 inputs, the unit
  suite, `scripts/audit_db_buffers.py` exit 0, and the CLI stdout/stderr/status.

The audit counts change mechanically in this stage without weakening a buffer contract. Two one-value
`POST_*_ELEMENT_GROUP` reads in `post.cc` change from unresolved globals to recognized scalar members.
The `array_set` of `inertia_summed_acc` is no longer counted because the scanner does not parse `st.*`
array arguments; the destination remains a fixed `double[MDIM]` member and the length remains `MDIM`.

## Pending

The consumers listed as deferred above, the `initia.cc` switch/dof globals, the per-worker scratch
(P3.5), the remaining solver/print state (P3.6/P3.7) and the embedded lifecycle (P3.8) are later
stages; they are not part of this unit.
