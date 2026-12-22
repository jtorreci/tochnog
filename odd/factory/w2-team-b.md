# Wave 2, team B: P6 (output sink), every console write through one stream

Branch `port/w2-team-b`, based on `port/integration`. Rules: `odd/factory/RULES.md`. Spec:
`odd/tasks/cpp-port-factory.md` T7 (S4, S7); plan: `ProjectDocs/MILESTONES_MIO.md` Part 2, M15 P6 (output sink).

## Unit

Console output today goes through `pri()` (`pri.cc`), plus about 227 direct `printf` / `cout` sites in 106 `.cc`
files (and `cerr`/`stderr` in a few, e.g. `top.cc`).

1. Introduce one output sink (for example `tn::out()` in `tn_output.h` / `tn_output.cc`) that by default writes to
   the process stdout exactly as today, and that an embedding host (M19 Python) can redirect to a buffer or callback.
   Same for the error stream if stderr is used.
2. Route `pri()` and every direct stdout write through it. Byte-identical output is mandatory, INCLUDING the
   interleaving of output from different sites: today `printf` (C stdio buffer) and `cout` (C++ stream) may share or
   not share buffering; keep the exact observable order and flushing (e.g. keep one underlying `FILE*`, or keep
   `cout` synchronised with stdio). Output files (`.dbs`, `.flavia`, `.vtk`, ...) are NOT console output: leave them.
3. Number formatting stays printf-style (no change of format strings).
4. Unit test (`tests/unit/`) showing the sink can be redirected and restored, and that default mode writes to stdout.
5. Developer page `ProjectDocs/manual-developer/output_sink.md` (new, plus README index): the sink, its default,
   how a host redirects it, what stays direct (file output) and why.

Do not touch `database.cc` lines 158-10846 (`db_initialize`, team A); other `database.cc` output lines are fine.

## Allowed edit surfaces

tn_output.h
tn_output.cc
pri.cc
*.cc (console output statements and the include they need only; not database.cc lines 158-10846)
tochnog.h (the sink declaration only, if needed)
scripts/build_safe.sh (file lists only)
makefile*
Makefile*
tests/unit/
ProjectDocs/manual-developer/output_sink.md
ProjectDocs/manual-developer/README.md
odd/factory/w2-team-b.md
so_suplu.c (console output statements only)
hypo.c (console output statements only)

## Acceptance criteria

- WB1: no direct `printf`/`cout`/`puts`/`putchar` to the console outside the sink (file output excluded); list any
  deliberate exception with its reason.
- WB2: the sink is redirectable, shown by a unit test.
- WB3: full gate PASS (byte-identical outputs and console logs on 2181 inputs).
- WB4: developer page and README index present.

## Log

- coder 2026-12-22 14:14 commit d550ddda: Audited the base for P6 console writers. The default build enables SuperLU and hypoplasticity (`tnsuplu.h:5`, `tnhypo.h:1`); first-party C sources still write directly to stdout (`so_suplu.c:199-210`, solver success and error messages; `hypo.c:761-762,1970-2034`, invalid-porosity and diagnostic messages). Neither `.c` file is an allowed edit surface. A C++-only migration would leave these messages outside host redirection; they are not file output or diagnostics emitted by an external library. No implementation was started and no gate report is named in this Log. For the next round, authorize console-only changes in both C files or explicitly exempt their output from WB1.
  STATUS: blocked: needs so_suplu.c and hypo.c because both write first-party console output in the default build and would bypass the sink

- orchestrator 2026-12-22 commit (this entry): blocker accepted. `so_suplu.c` and `hypo.c` are added to the
  surfaces (console output statements only). They are C translation units: give the sink a small C-callable entry
  (for example `extern "C" int tn_out_printf(const char *fmt, ...)` declared in a C-compatible header) and use it
  there; keep their format strings unchanged. Proceed with the unit.
  STATUS: handed to coder (round 2)
- orchestrator 2026-12-22 commit (this entry): coder round 2 ended at once on the Codex usage limit, with no work.
  Round 3 runs on qwen4-max with the same scope (see the previous entry).
  STATUS: handed to coder (round 3)
