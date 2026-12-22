# Tochnog GNU: modernization milestones (audited 2026-12-22)

This document tracks the modernization of the Tochnog GNU code base. It has two parts:

- **Part 1, backwards:** the eleven milestones recorded in November 2025, re-audited against the code on
  2026-12-22 (master `fe896c43`). The original text marked all of them COMPLETED. Most of that work added
  standalone headers that no compiled code used, so the status below is what the code actually does.
- **Part 2, forwards:** the milestones planned from here, in order: cleanup, refactoring for embedding and
  maintainability, documentation, public repository, contact with the original developers, Python interface
  and a graphical front end.

## Rule for every milestone

A milestone is done only when the callers use the new code, not when a new header exists. Every refactoring
milestone keeps the C209 gate:

- `scripts/build_safe.sh --clean` suite and unit tests pass;
- `python3 scripts/audit_db_buffers.py` exits 0;
- the suite and corpus outputs are byte-identical to the stored baseline (`scripts/output_baseline.sh`);
- dense `int_data` / `dbl_data` storage, record enum values and the `.dbs` format do not change.

## Code base at the audit

| Measure (all `*.cc` / `*.h` in the repository root) | Value |
|---|---|
| Source files `.cc` | 127 |
| Lines `.cc` + `.h` | 104 297 |
| Largest file | `database.cc`, 12 257 lines |
| `#define` lines | 661 |
| `extern` declarations in `tochnog.h` | 42 (about 140 global variables, several per declaration) |
| `thread_local` declarations / definitions | 34 |
| `exit(` calls in `.cc` | 305 (plus 52 calls of `exit_tn_on_error`) |
| `goto` statements | 43 |
| Manual `new T[]` / `malloc` left | 23 |
| `std::vector` uses | 366 |
| `enum class` in compiled code | 0 |
| `throw` in compiled code | 1, only under `USE_EXCEPTIONS`, which no build defines |
| Developer / user manual pages | 525 / 532 |

## Part 1: milestones 1-11, audited

| # | Milestone (2025-11) | Claimed | Status in the code | Evidence |
|---|---|---|---|---|
| 1 | Release the database at the end of the run | `std::atexit(db_close)` in `tn.cc`, `DEBUG_DB_CLOSE` in `exit_tn_on_error` | **Partial** | `exit_tn()` (`miscel.cc`) calls `db_close()` at a normal end. There is no `atexit` and no `DEBUG_DB_CLOSE`. Error paths call `exit()` directly. |
| 2 | Database memory in STL containers | `int_data` / `dbl_data` as `std::vector` | **Not done (kept on purpose)** | `long int *int_data[MDAT][MVERSION]` and `double *dbl_data[...]` with `new[]` / `delete[]` (`database.cc`). C209 kept the dense storage as an invariant (C209 S4). It added typed access with `std::vector` results (`db_get_vec`) and the typed long-record store instead. |
| 3 | Database encapsulated in a class | `DatabaseClass.h/.cpp`, `DatabaseCompatibility.h` | **Not done** | Added in `36253e43`, never compiled or called, and no longer in the tree. The database is global functions over global arrays. |
| 4 | RAII and smart pointers | `raii_resources.h`, `SafeArray<T>` | **Partial, done another way** | The header was never used and was removed in `bbb01e48`. Real RAII came with C209 T8 (`get_new<T>`, `std::vector` work arrays in `elem.cc`, `nonloc.cc`, `so*.cc`). There is 1 `unique_ptr`, and 23 manual allocations remain. |
| 5 | `std::string` instead of C strings | `string_utils.h`, `FileNameBuilder`, `safe_string_*` | **Not done** | `string_utils.h` is included only by `miscel.cc`. Of its helpers, only `long_to_string_modern` is defined, and nothing calls it. `char[MCHAR]` buffers remain the norm. C209 T14 changed only the `MSTRING` define storage. |
| 6 | Macros replaced by `constexpr` and `inline` | `modern_constants.h`, namespace `TochnogConstants` | **Not done** | `modern_constants.h` is not included anywhere, and 661 `#define` lines remain. |
| 7 | Exceptions for error handling | `tochnog_exceptions.h`, `db_error` throws | **Not done** | The only `throw` (`db_error`) sits under `#ifdef USE_EXCEPTIONS`, which no build defines. Errors still end the process with `exit()`. |
| 8 | `std::thread` instead of pthread | `concurrency_modernization.h`, `ThreadPool` | **Not done** | The header was never used and was removed in `bbb01e48`. The worker pool in `sysposix.cc` uses pthread. Per-thread state uses `thread_local`, and the pool works. |
| 9 | Templates and generic code | `templates_modernization.h`, `GenericArrayOps<T>` | **Done another way** | The header was never used and was removed in `bbb01e48`. The real templates and overloads come from C209: `db_get` / `db_put`, `db_get_vec`, `get_new<T>`, `array_set` / `array_move`, the merged `pri` bodies. |
| 10 | `enum class` instead of `enum` | `enum_modernization.h` (`VersionType`, `DataType`) | **Not done** | `enum_modernization.h` is not included anywhere. Record enums must stay plain integers, because the `.dbs` stores raw enum values (AGENTS.md). |
| 11 | Document complex signatures | `tochnog_documentation.h`, Doxygen | **Done another way** | `tochnog_documentation.h` was removed in `bbb01e48`. `documentation_example.h` and `documentation_coverage_report.md` are still tracked and unused. The developer documentation lives in `ProjectDocs/manual-developer/` (525 pages, including `db_buffer_contract.md` and `buffer_style.md`). |

### What the modernization really delivered (C209, closed 2026-12-22)

The November 2025 milestones did not reach the compiled code. The modernization that did reach it is C209
(`odd/tasks/c209-modernization.md`), with byte-identical output at every slice:

- the code builds as `-std=gnu++17` at `-O2`, with a byte-identical output baseline (T1);
- typed database access (`db_get`, `db_put`, `db_get_check`, `db_get_vec`) checks the record type at run time, and all modules use it (T2-T4);
- dynamic `post_calcul`, `MCALCUL` and `MRANGE` buffers replace the fixed caller buffers, with limits and messages unchanged (T3, T5);
- one documented buffer rule per case (`buffer_style.md`), applied in cold code (T12, T13);
- `MSTRING` define storage grows as needed (T14);
- `get_new<T>`, `array_set` / `array_move` templates and RAII work arrays (T8);
- merged `pri` bodies (T9);
- hash lookup in `db_number` (T10);
- the `get_group_data` step-value freeze and the `print_gid_6` single-pass mesh loop, measured (T6, T15).

Two C209 tasks were measured and discarded. T7: per-element allocations cost under 1 %. T11: `db_initialize`
tables as an X-macro; they run once per run, so there was no gain.

The result is C code with a typed C++ access layer and modern buffer handling. It is not an object-oriented
rewrite. Global state, `exit()` on error, plain enums and pthread remain.

## Part 2: milestones from here

Order agreed on 2026-12-22. The design of the Python interface goes before the refactoring, because the
interface decides which refactorings pay off. Without it, refactoring would be cosmetic.

### M12. Remove the remaining unused scaffolding (small)

- Delete `modern_constants.h`, `enum_modernization.h`, `documentation_example.h` and `documentation_coverage_report.md`.
- Delete `string_utils.h`, its include in `miscel.cc` and the uncalled `long_to_string_modern`.
- Keep `tochnog_exceptions.h` only if M14 adopts it. Otherwise remove it, together with the `USE_EXCEPTIONS` branch in `db_error`.
- Gate: suite, audit, byte-identical baseline.

### M13. Python interface: API design on paper (read-only, before any refactoring)

- Decide the embedding model. One option is a subprocess driver: Python writes the `.dat`, runs `tochnog` and reads the `.dbs` / `.flavia` / `.vtk` output. It needs no refactoring. The other is an in-process library (pybind11 or a C API): load the input, step the calculation, read and write database records. It needs M14.
- Write the use cases: build a model, run it, read results, run a parameter sweep. List the API calls each one needs.
- Output: a design page in `ProjectDocs/manual-developer/` and the list of blockers for the library model. M14 then works only on those blockers.

### M14. Refactoring for embedding and maintainability (guided by M13)

Only the items M13 marks as blockers, or that clearly improve sustainability, each with the byte-identical gate:

1. **Errors without `exit()` (redo of milestone 7).** An embedded library must not kill the Python interpreter. `exit_tn_on_error`, `db_error` and the 305 `exit()` calls get one error path. It throws, or returns a status, at the library boundary. The command-line program keeps its exit codes and messages.
2. **Run context instead of globals (redo of milestone 3, incremental).** Group the about 140 globals in `tochnog.h` and the database arrays into a context object, one module at a time. This makes a second run possible in the same process. It is a prerequisite for sweeps in-process and for a GUI that reruns.
3. **Output through a sink.** `pri` and the 233 `printf` / `cout` calls write through one stream, so Python can capture messages.
4. **Split `database.cc`.** Separate the record tables (`db_initialize`) from the storage engine. The tables stay data, as decided in C209 T11.
5. **Local cleanup only where touched:** `goto`, `char[]` at I/O boundaries to `std::string`, and `#define` constants to `constexpr`. No repository-wide sweeps.

Out of scope, on purpose:
- `enum class` for record enums, because of the raw values in the `.dbs`;
- STL storage for `int_data` / `dbl_data`, because of the dense layout and performance;
- pthread to `std::thread`, unless M14.2 needs it for re-entrancy.

### M15. Documentation update

- Translate the remaining Spanish project documents to English, and rename this file (for example `MODERNIZATION-MILESTONES.md`).
- Check the README and the build instructions against the current scripts.
- Refresh the convergence report (`ProjectDocs/report/`) with the current DIVERGENCES counts.

### M16. Public repository

- Check the licence (GNU GPL) and every vendored dependency in `external-downloads/`.
- Scan the history for credentials, private paths and large binaries before publishing.
- Decide what stays private: the Professional binaries and corpus, and `.ai/` probes.

### M17. Contact with the original developers

- Update the draft `ProjectDocs/EMAIL-TO-DEVELOPERS.md` (last edited 2026-09-16) with the current state and the public repository URL, and attach the refreshed report.
- The owner sends it; recipients and addresses are confirmed by the owner.

### M18. Python interface (implementation of M13)

- Package, tests against the suite inputs, and examples. Docs follow the AGENTS.md rule (user and developer manual).

### M19. Graphical front end in the style of ElmerStudio

- Owner notes (`odd/tasks/user-manual.md` L40, L43, 2026-11-26): study https://altelmer.github.io/ElmerStudio/ and decide between a plugin for ElmerStudio and an own front end that reuses its useful parts. The owner leans to an own front end.
- The feasibility study mentioned in L42 is not in Engram and must be redone before planning.
- It builds on M18 (the front end drives Tochnog through the Python layer).
