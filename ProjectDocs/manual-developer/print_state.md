# Print and error-snapshot state (P3.7)

## Purpose and ownership

P3.7 moves print sequence counters, per-run print flags, history smoothing windows, GiD print options, and the
GiD error-print guard into `tn::PrintState` (`print_state.h`). `tn::RunContext` owns one `print` member. Production
code accesses it as `tn::current_run().print` (or binds `auto &st` once at function entry), so a fresh context has
fresh output state. No file-scope or function-static reference or pointer to context state is created.

This is an internal P3 refactoring: file names, output bytes, messages, exit statuses, record numbers, and `.dbs`
serialization stay unchanged. It does not by itself prove the complete second-run matrix; P3.8 remains the
lifecycle closeout stage.

## Moved-state inventory

| Source | State now in `tn::PrintState` |
|---|---|
| `print_beam_force_moment.cc` | `beam_force_moment_seq` |
| `print_db.cc` | `dbs_sequential`, `intpnt_set_active` |
| `print_dl.cc` | `dof_line_seq`, `dof_point_seq` |
| `print_fr.cc` | `frd_sequential`; `frd_yes_started`, `frd_yes_counter`, `frd_yes_last_icontrol`, `frd_yes_incr`, `frd_yes_step`, `frd_yes_filename` |
| `print_gm.cc` | `gmsh_sequential`, `gmsh_yes_prints`, `gmsh_yes_time` |
| `print_hi.cc` | `dof_seq`; `smooth_buf`, `smooth_count`, `smooth_n`, `smooth_buf_init` |
| `print_interface_stress.cc` | `interface_stress_seq` |
| `print_te.cc` | `tecplot_sequential`, `tecplot_printed`, `tecplot_started`, `tecplot_time` |
| `print_vt.cc` | `vtk_sequential` |
| `print_gi.cc` | The complete former `gid_*` option block in `PrintState::GiDOptions gid` |
| `data.cc` | `print_mesh_dof_done` only; `clone_map` is outside this unit |
| `miscel.cc` | `print_gid_error_file` |

Member initializers reproduce the former static zero initialization and every explicit nonzero default, including
`frd_yes_last_icontrol = -2`, the GiD switches, `gid.spring2 = 1`, `gid.smooth_n = 10`, and `gid.max_node = -1`.
The history buffers are now `std::array<std::vector<double>, DATA_ITEM_SIZE>` with parallel count/window arrays.
The first-call initialization still changes each legacy window to 1. Allocation or reallocation resets the same
per-set count, and the write index remains `smooth_count[iset] % smooth`; values are accumulated in the same array
order, so ring-buffer order and floating-point summation order do not change.

## Recursion guards and GiD lifetime

`tn::IntpntSetActiveGuard` sets `intpnt_set_active` for the `element_intpnt_set()` call in `print_database()` and
restores its previous value on normal return, early return, or exception unwinding. Nested printing therefore keeps
an already-active guard active. A command-line `std::exit` still terminates without unwinding automatic objects, as
before; the guard is what protects the opt-in exception path.

GiD options are read afresh by `print_gid_options_get()` for each print. `gid.old_element_numbers` remains a
non-owning pointer to the caller's per-print mapping. The former heap array `gid_mpc_node` is now the RAII container
`gid.mpc_node`. `tn::GiDOptionsScope` in `print_gid_6()` additionally calls the idempotent
`print_gid_options_free()` during exception unwinding. The original explicit free remains at its normal location,
so normal cleanup timing is unchanged.

## Exit-handler safety

`exit_gid_error_print()` first obtains `tn::active_run()` and returns when it is null. Its print flag is then read
and written through that context. `exit_gid_error_handler()` also checks `active_run()` before attempting a nonzero
exit snapshot. Consequently the glibc `on_exit` path after `main` returns cannot dereference an already-destroyed
context; the command-line `std::exit` path still has its live context and keeps the existing GiD error files.
Database access remains below this guard, and a recursive error print is still suppressed by
`st.print_gid_error_file`.

## Automatic locals instead of state

Two audited static arrays did not need run lifetime:

- `print_dx.cc` `field_names` is now `std::vector<std::string>`. Every call starts with `nfield = 0` and assigns each
  slot before incrementing that count. All reads are below `nfield` in the same call; no value is observed after
  return.
- `print_node.cc` `base` and `vind` are now automatic vectors. Every call starts with `nfiles = 0`, fills both
  entries of a slot together, and reads only slots below `nfiles` in that call. Neither array is returned or retained
  by another routine.

Their former static storage therefore provided no cross-call behavior. `tn::capped(tn::format(...), MCHAR)` keeps
the old `snprintf` truncation of generated node base names.

## String-building closeout

The eight copies deferred by wave 3 are resolved: the FRD file name is a `std::string`, the four DX copies assign
strings, and the three node base-name copies assign strings. No `strcpy`, `strcat`, `strncpy`, or `sprintf` call
remains in `print_*.cc`. C APIs receive `.c_str()` where required; printf-style numeric formatting is unchanged.
See [string_building](string_building.md).

## Deferred and deliberately unchanged items

- `print_gid_error_db_ready` moved in wave 8 to `tn::PrintState` (default 0). `input.cc` sets it after
  `db_initialize()`, the normal end of `exit_tn()` clears it, and `exit_gid_error_print()` reads it from the live
  run it already checked. A second run in the same process now starts with the flag cleared instead of
  inheriting the previous run's value.
- `print_gi.cc` `gid_ntype` and the immutable element/node ordering tables in the print modules stay static
  constants, not run state.
- `thread_local` worker scratch is P3.5 and was not moved.
- `data.cc` `clone_map` belongs to the serial-control/assembly unit and was not touched.

## Tests and verification boundary

`tests/unit/print_state_test.cc` checks every fresh-context default, complete independence of two fresh contexts,
and restoration of the integration-point guard after early return, exception unwinding, and a pre-existing nonzero
value. It also calls both exit-handler statuses without a context and checks that they are no-ops. The factory unit
runner discovers it automatically.

Coder checks are limited by the factory protocol to `g++ -std=gnu++17 -fsyntax-only -iquote .` on changed sources.
The orchestrator's quick/full gates remain authoritative for running this test, the buffer audit, error-stop GiD
output, and byte identity against the frozen C oracle. No unrun gate or unit-test result is claimed here.

## Differences with the Professional version

None introduced. This stage changes ownership and C++ storage only; it does not change user syntax or output.

## Pending

The complete supported sequential-reentrancy contract remains P3.8 work, including the full second-run matrix and
worker/pool teardown. The deferred readiness flag needs a coordinated edit with `input.cc` in that later lifecycle
work.
