# Database storage ownership — developer

**Status:** complete

## Purpose and scope

`tn::Database` owns the mutable record storage behind the existing free `db_*` API. It is the stage of
[the plan](p3_database_plan.md) that gave the record values an explicit RAII ownership, without changing the
record numbers, the numerical operations, the `.dbs` layout, the command-line output, or any caller signature.

Each `tn::RunContext` owns a `Database`. `tn::current_database()` returns the active context's member and requires an installed `RunScope`. This does not make concurrent calculations valid; workers must finish inside the context lifetime.

## Implementation

- `db_storage.h` declares `tn::Database` and `tn::current_database()`.
- `database.cc` defines `clear()` / `initialize()`, the current-context accessor, and the unchanged free database functions. Function-local references bind the current database for each call; there are no file-scope database bindings.
- `initia.cc` implements `post_calcul_name*()` with the current database's calculated-name vectors. These names grow
  during a run and are cleared by `initialize()`, so they are database administration rather than run-independent
  metadata.
- `tests/unit/db_api_test.cc` covers dense and long records, exact growth, sentinels, copies, deletion, version
  rotation, pointer stability, read flags, name caches, calculated names, and fresh-versus-reset storage.

No external library is involved. The storage uses `std::vector`, `std::map`, `std::unordered_map`, and
`std::string` from the C++ standard library.

## Preserved storage contract

Each value type has an `MDAT x MVERSION` array of vectors. There is no monolithic dense matrix: only allocated
record/version combinations consume value storage.

1. A dense vector's logical size is `(1 + max_index) * data_length`. `MINIMAL` uses the requested index exactly;
   `MAXIMAL` retains the legacy ten-percent increase, with at least one extra index, except for no-index records.
2. New integer and double elements are `LONG_MIN` and `DBL_MAX`. Growth preserves the old prefix without arithmetic
   or reordering. Increasing `data_length` also preserves every old per-index prefix and sentinel-fills new slots.
3. `db_int()` and `db_dbl()` return pointers into those same dense slots. No growth keeps a covered pointer stable;
   vector reallocation invalidates it just as the former `new[]` replacement did. Callers must reacquire pointers
   after allocation or deletion.
4. Long records remain separate complete-value vectors keyed by `(item * MVERSION + version, index)`. Their dense
   prefixes, copy, deletion, and version-rotation behavior are unchanged.
5. Record enum order and `.dbs` serialization are untouched. `db_read`, the input calculated-name table, and
   `post_calcul` display names are mutable per database.

## Schema and calculated-name decision

The record names and metadata initialized by `db_records_initialize()` remain the shared schema interface used by
`db_records.cc`; `Database` does not copy that table into a competing representation. Although the legacy arrays
are physically defined in `database.cc` for that interface, they are immutable after schema initialization rather
than per-record value storage.

Both kinds of run-defined calculated names moved into `Database`:

- `calcul_name_input` and `ncalcul_name_input`, which map input words to codes above `MDAT`;
- `post_calcul_names` and `post_calcul_names_without_extension`, which retain names between `calculate()` calls.

The input-name capacity remains the hardcoded legacy limit of 64 entries (`Database::kCalculNameInput`), and the
first generated code remains `MDAT + 1`. The existing rule that later `calculate()` calls do not shrink the display
name vectors is unchanged; an explicit database clear removes them.

## Reset boundary and what a run owns

`Database::clear()` releases dense and long-record storage, resets version maxima and read flags, invalidates the
name lookup cache, and clears both calculated-name collections. `initialize()` then rebuilds the shared record
schema and lookup cache. The unit test compares this component lifecycle with a fresh `Database` for dense values,
long values, and name lookup.

This is **not** a whole-run reset, and it is not meant to be one. The rest of the state of a calculation is owned
by the other members of the run context: the parser state by `tn::InputState`, the switches of the initialization
part, the unknown layout and the options by `tn::InitState`, the serial control flags, the run-owned random
generator sequence and the assembly scratch by `tn::SerialState`, the print counters and the GiD print options by
`tn::PrintState`, the solver workspaces and caches by `tn::SolverState`, and the thread pool and the shared worker
state by `tn::WorkerState`. The pages of those members describe them.

A whole run therefore needs a fresh `tn::RunContext`, not a cleared database: the acceptance matrix of
[the plan](p3_database_plan.md) states the cases that prove it, and [run_context](run_context.md) describes the
lifecycle of the context and the limit of the exit-handler lifetime.

## History

This page describes the stage of the plan that gave the record values an owner, and it has been kept in step
with the code since. The stage number and the delivery are in [the plan](p3_database_plan.md).
