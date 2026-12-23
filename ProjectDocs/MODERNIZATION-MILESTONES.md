# Tochnog GNU: modernization milestones (audited 2026-12-22)

This document tracks the modernization of the Tochnog GNU code base. It has two parts:

- **Part 1, backwards:** the eleven milestones recorded in November 2025, re-audited against the code on
  2026-12-22 (master `fe896c43`). The original text marked all of them COMPLETED. Most of that work added
  standalone headers that no compiled code used, so the status below is what the code actually does.
- **Part 2, forwards:** the plan decided on 2026-12-22: freeze the C code base after convergence, then port it
  to modern procedural C++, followed by documentation, public repository, contact with the original developers,
  Python interface and a graphical front end.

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

## Part 2: plan from here (decided 2026-12-22)

### Decisions

- **Two code lines.** The C code base as it stands after the convergence work is frozen and published as an
  option. The C++ port is derived from it and becomes the main line.
- **Frozen C line.** It takes bug fixes only. It is also the reference for the port: at every port step the
  C++ output must be byte-identical to the frozen C output.
- **Target style: modern procedural C++.** Namespaces, standard containers and strings, exceptions, and
  classes only where the port needs them (`Database`, run context). This choice does not block design: as the
  port advances, parts can be encapsulated in classes where it pays off, moving step by step towards an
  object-oriented design.
- **Before the port, the Python API is designed on paper**, so that the port works first on what embedding
  needs.

### Milestones 1-11: what the port keeps and what it skips

| # | Decision | Reason |
|---|---|---|
| 1 | Skip as a separate milestone | A `Database` object with a destructor (P3) releases the memory. |
| 2 | Inside P3 | `std::vector` instead of `new[]` keeps the dense layout and belongs inside the `Database` class. |
| 3 | **P3, core of the port** | Encapsulates the about 140 globals and the database storage. Python and a GUI that reruns need it. |
| 4 | Inside P3 and in passing | 23 manual allocations are left; C209 T8 did the rest. |
| 5 | **P5** | 1782 of the 2352 `strcpy` / `strcat` / `sprintf` calls fill the record name table in `db_initialize`. That table becomes static data. I/O keeps printf-style number formatting, because changing it breaks the byte-identical output; only buffer building moves to `std::string`. |
| 6 | **P1** | Most of the 661 `#define` lines come from the vendored SuperLU headers and the `pthread.h` shim in the repository root. Tochnog's own constants (`MDAT`, `MNOL`, ...) become `constexpr`; the vendored headers move out of the root. |
| 7 | **P2** | 305 `exit()` calls and 415 `db_error` calls end in a few functions. One error path, with exceptions inside the code and exit codes kept at the command-line boundary. An embedded library must not kill the Python interpreter. |
| 8 | **P4** | 141 pthread lines, all in `sysposix.cc` (plus the shim). `std::thread` removes the shim and improves portability. |
| 9 | Done | C209 templates and overloads. |
| 10 | Skip for record enums; small enums only (P7) | The 1823 record enums index arrays, and the `.dbs` stores their raw values. Only the 9 small enum blocks are candidates. |
| 11 | Done | `ProjectDocs/manual-developer/`. |

### M12. Remove the remaining unused scaffolding (C line, before the freeze)

- Delete `modern_constants.h`, `enum_modernization.h`, `documentation_example.h` and `documentation_coverage_report.md`.
- Delete `string_utils.h`, its include in `miscel.cc` and the uncalled `long_to_string_modern`.
- Delete `tochnog_exceptions.h` and the `USE_EXCEPTIONS` branch in `db_error`. P2 designs its own error path.
- Gate: suite, audit, byte-identical baseline.

### M13. Freeze the C line

- Tag the frozen commit and create the maintenance branch (names decided by the owner).
- Store its suite and corpus outputs as the reference baseline for the port.
- From here on, a fix on the C line is ported to the C++ line in the same work unit.

### M14. Python interface: API design on paper

- Decide the embedding model. One option is a subprocess driver: Python writes the `.dat`, runs `tochnog` and reads the `.dbs` / `.flavia` / `.vtk` output. It works with either line. The other is an in-process library (pybind11 or a C API): load the input, step the calculation, read and write database records. It needs P2, P3 and P6.
- Write the use cases: build a model, run it, read results, run a parameter sweep. List the API calls each one needs.
- Output: a design page in `ProjectDocs/manual-developer/` and the list of port steps the library model needs.

### M15. Port to modern procedural C++

Each step has the byte-identical gate against the frozen C line. Order by value; M14 may reorder them.

- **P1. Layout and constants.** Move the vendored headers out of the repository root. Tochnog constants become `constexpr` in a namespace.
- **P2. Error path.** Replace `exit()`, `exit_tn_on_error` and `db_error` with one error path. Messages and exit codes stay as they are.
- **P3. `Database` and run context.** Put the database arrays (as `std::vector`) and the globals into objects, one module at a time. A second run in the same process becomes possible. This covers milestones 1, 2 and the rest of 4.
- **P4. Threads.** `std::thread` / `std::mutex` in `sysposix.cc`, and the `pthread.h` shim removed.
- **P5. Strings.** The record name table becomes static data. `char[]` buffers become `std::string` where text is built; printf-style number formatting is kept.
- **P6. Output sink, split `database.cc`.** `pri`, `printf` and `cout` write through one stream that Python can capture. The record tables move out of the storage engine.
- **P7. Small enums.** The small enum blocks become `enum class`. Record enums stay plain integers.
- **Throughout:** `goto` and local style are cleaned only where a step touches the code. There are no repository-wide sweeps.
- **Later, not blocking:** strategic encapsulation in classes, evaluated case by case as the port advances (for example a registry of material laws or element types). The object-oriented direction is the goal; each step still keeps the byte-identical gate.

### M16. Documentation update

- Translate the remaining Spanish project documents to English, and rename this file (for example `MODERNIZATION-MILESTONES.md`).
- Check the README and the build instructions for both lines against the current scripts.
- Refresh the convergence report (`ProjectDocs/report/`) with the current DIVERGENCES counts.

### M17. Public repository

- Publish both lines: the frozen C line as an option and the C++ line as the main line.
- Check the licence (GNU GPL) and every vendored dependency in `external-downloads/`.
- Scan the history for credentials, private paths and large binaries before publishing.
- Decide what stays private: the Professional binaries and corpus, and the `.ai/` probes.
- Open point: whether publication waits for a given port step or goes out earlier with the frozen C line only.
- Owner decision (2026-12-24): the repository is first created **private**. It stays private until the owner has reviewed its whole structure, and the usual Tochnog collaborators are invited to download and test it before it is made public (see M18).

### M18. Contact with the original developers

- Update the draft `ProjectDocs/EMAIL-TO-DEVELOPERS.md` (last edited 2026-09-16) with the current state and the public repository URL, and attach the refreshed report.
- The owner sends it; recipients and addresses are confirmed by the owner.
- Owner decision (2026-12-24): the contact happens while the repository is still private. The message invites the usual collaborators to the private repository to download and test it; their feedback is reviewed before the repository is made public.

### M19. Python interface (implementation of M14)

- Package, tests against the suite inputs, and examples. Docs follow the AGENTS.md rule (user and developer manual).

### M20. Graphical front end in the style of ElmerStudio

- Owner notes (`odd/tasks/user-manual.md` L40, L43, 2026-11-26): study https://altelmer.github.io/ElmerStudio/ and decide between a plugin for ElmerStudio and an own front end that reuses its useful parts. The owner leans to an own front end.
- The feasibility study mentioned in L42 is not in Engram and must be redone before planning.
- It builds on M19 (the front end drives Tochnog through the Python layer).
