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

## Acceptance criteria

- WB1: no direct `printf`/`cout`/`puts`/`putchar` to the console outside the sink (file output excluded); list any
  deliberate exception with its reason.
- WB2: the sink is redirectable, shown by a unit test.
- WB3: full gate PASS (byte-identical outputs and console logs on 2181 inputs).
- WB4: developer page and README index present.

## Log

