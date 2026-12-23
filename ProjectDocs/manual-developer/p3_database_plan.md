# Run context and database ownership — developer

**Status:** complete

This page describes the ownership of the mutable state of a calculation. The plan it comes from has
been implemented: the file-scope globals of the program were moved into a run context that every
calculation owns, so a second sequential calculation in the same process is possible. This page says
what the contract was, what the code does now, and which page documents each part.

## The contract

- A second sequential calculation in one process must be possible without changing the behaviour of
  the first one: the same command-line messages and exit statuses, the same dense record layout, the
  same record numbering, the same numerical order of the operations, the same file names and the
  same bytes of the suite and corpus output.
- Concurrent calculations are **not** a deliverable. A thread-local pointer does not make them
  valid: the working directory, the standard streams, the environment, the system calls and the
  optional MPI and PETSc runtimes still require a serialized API.
- The change is a refactoring. The `.dbs` format, the record enum values and their order and every
  output stay as they are.

## What the code does now

The state of a calculation lives in `tn::RunContext`, declared in `run_context.h`. Each stage of the
plan moved one family of state into it.

| Stage | What it produced | Where it is documented |
|---|---|---|
| The context shell | `tn::RunContext`, `tn::RunScope`, `tn::RunGuard`, the propagation of the context to the workers | [run_context](run_context.md) |
| The database ownership | `tn::Database` owns the record values, the long records and the run-defined calculated names | [database_storage](database_storage.md) |
| The input and the dof layout | `tn::InputState` owns the parser state; `tn::InitState` owns the switches of the initialization part, the unknown layout and the options | [input_state](input_state.md), [init_state](init_state.md) |
| The serial state | `tn::SerialState` owns the serial control flags, the run-owned random generator sequence and the assembly scratch, one sub-struct per source file | [serial_state](serial_state.md) |
| The worker state | `tn::WorkerState` owns the thread pool, the shared data mutex and the stress-recovery state; the per-thread caches are invalidated by the run generation | [worker_state](worker_state.md) |
| The solver state | `tn::SolverState` owns the solver workspaces, the caches and the external solver handles | [solver_state](solver_state.md) |
| The print state | `tn::PrintState` owns the print counters, the sequence numbers of the files, the smoothing windows and the GiD print options | [print_state](print_state.md) |
| The embedded lifecycle | `tn::run_main()` is the sequential in-process entry; the former direct exit routes became typed stops; the teardown order is explicit | [embedded_lifecycle](embedded_lifecycle.md) |
| The narrow parameters | A review of the context access in the hot leaf routines; five per-element routines receive explicit state parameters | [narrow_parameters](narrow_parameters.md) |

The record schema was never part of the context: `db_records.cc` keeps the names and the metadata of
the records, and `database.cc` keeps the free API that reads and writes them. `tn::Database` holds
the values, not the schema. See [record_table](record_table.md) and
[database_model](database_model.md).

## The rules the design requires

1. The logical size of a dense record is `(1 + max_index) * data_length`, and only the record and
   version combinations in use consume storage. The sparse relation between the record kinds and the
   versions stays as it is.
2. A new integer element is `LONG_MIN` and a new double element is `DBL_MAX`, and growing the
   storage copies the old prefix without arithmetic and without reordering.
3. `db_int()` and `db_dbl()` return a pointer into the dense slots. A reallocation invalidates the
   pointer, exactly as the former array reallocation did; a longer lifetime is not promised.
4. The long records keep their complete values in a separate storage, keyed by the record, the
   version and the index.
5. The record enum values and their order and the `.dbs` serialization are untouched. The read flags
   and the run-defined calculated names stay mutable per run.
6. The legacy routines reach the state through `tn::current_run()` and `tn::current_database()`. The
   active pointer is thread-local, a scope installs and restores it, and each pool dispatch installs
   the context of the run in every worker for the duration of the call.
7. The absence of an active context is a programming error, not permission to create a hidden global
   run.
8. The context destroys its worker pool before the solver, print, serial, input and database
   members, so no thread outlives the state it reads.

## The second-run acceptance matrix

The supported operation is a fresh context per run. A runner object may be reused, but it constructs
and destroys a complete context for each calculation. A database reset is not a run reset.

The matrix uses isolated directories with the same input basename, so the path text cannot confound
the comparison, and it compares the exit status, the standard output, the standard error and every
generated artifact byte for byte with separate runs in a fresh process:

1. **The same input twice:** a fresh context, its destruction, then a fresh context again; all the
   outputs match, including the sequence numbers that start at zero.
2. **Contamination between runs:** two materially different inputs and then the first one again. The
   second run must change no result, no warning suppression, no cache, no dof layout, no random
   sequence and no output name.
3. **Failure and then success:** an unknown input, a database error and a worker failure, each
   followed by the same valid input. The original failure status and diagnostics must be exact, and
   the following run must complete normally.
4. **The thread matrix:** the three cases above with one and with four processors; no worker or
   thread-local object survives the teardown, and the numerical order of each run is kept.
5. **Fresh against reset:** two fresh contexts must match, and a cleared database must match a fresh
   database for the dense and the long records. A full run is accepted only with a fresh context.
6. **The print and state coverage:** the sequential outputs, the history smoothing, the error files,
   the solver fallback announcements, the plastic warnings, the previous velocity of the section
   forces, the map, constraint and group caches and the reinitialization of the random generator
   with a negative seed.

A successful first run, a unit suite or the absence of a crash is not second-run evidence. The
matrix and the frozen-output gate are both required.

## The risks and how they are detected

| Risk | Why the bytes or the lifetime can change | Detection |
|---|---|---|
| The initialization order and the defaults | A value that used to be zero-initialised can become indeterminate, and an explicit default can hide a legacy one. | Every initializer is copied verbatim into the member declarations, in the original order. The fresh-context comparisons of the matrix. |
| The legacy uninitialised reads | Moving from static storage to automatic storage turns a previously zero read into an indeterminate one. | No casual clean-up of the initializers; the differential outputs and the focused boundary tests. |
| The growth of the storage and the lifetime of the pointers | A wrong growth changes the maximum index, the sentinels, the `.dbs` or leaves a dangling pointer. | The unit tests of the exact sizes, the sentinels, the copies and the long records; the buffer audit; the sanitizers. |
| The thread-local residue | A reused pool keeps the constitutive objects, the recovery caches and the diagnostic stacks of the previous run. | A fresh pool per context, joined on success and on failure; the matrix with one and four processors. |
| The random sequence | Splitting the sequence or failing to restart it changes every result that uses it. | One run-owned sequence with the unchanged call order and the unchanged negative-seed behaviour. |
| The sticky caches and the fallback flags | A solver rejection, an announcement, the output smoothing or the calculated names can leak into the next run. | Every member has its own invalidation rule; the repeated-solve and print tests of the matrix. |
| The output sequence and the formatting | A counter that starts at one, survives a run or resets at every print changes the file names and the append decision. | The counters live in `tn::PrintState`; the directory manifest and every artifact are compared, not only the standard output. |
| The exceptions and the recursion guards | An exception can skip a freeze, a guard, a lock or the restoration of an output file. | The scoped guards in the throw mode without changing the exit semantics of the command line; the failure-and-then-success case of the matrix. |
| The process-global resources | The working directory, the standard streams, the environment, the spawned processes and the external runtimes mix the contexts. | The runs are serialized, the workspaces are isolated and the concurrent contexts are not advertised. |

## Non-goals

The plan does not redesign the numerical algorithms, does not convert the record enum to an enum
class, does not change the `.dbs` format, does not make the output a Python object model and does
not promise concurrent or interactively mutable calculations. It does not require a sweep of the
whole program for `goto`, `const` or explicit parameters.

## History

The plan was written for the modernization milestones after an audit of the file-scope state of the
program, made on a tree identified by the commit `d550ddda`. It was delivered in stages, each with
its own documentation page, its own unit tests and its own gate: the context shell, the database
ownership, the input and the dof layout, the serial state, the worker state, the solver state, the
print state, the embedded lifecycle and the narrow parameters. The wave numbers of the deliveries
and the task identifiers of the stages are in the log of the factory and in the pages linked above.
