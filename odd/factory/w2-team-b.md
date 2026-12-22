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
- coder 2026-12-22 14:31 commit 9c9fe3a2: implemented the P6 output sink. New `tn_output.h` (C-compatible) /
  `tn_output.cc`: the default console stream is `std::cout` itself (never desynchronised, classic "C" locale,
  default flags, tied to `cin`), so formatting, flushing and C/C++ interleaving stay byte-identical. API:
  `tn::out()`, `tn::set_out_buffer()` / `out_buffer()` / `reset_out()` (redirect to any caller streambuf — buffer
  or callback), and the C bridge `tn_out_printf` / `tn_out_vprintf` / `tn_out_flush`. In default mode the bridge
  is `vfprintf(stdout)`; when redirected it formats with `vsnprintf` and `sputn`s through the same streambuf
  `tn::out()` uses, preserving call order. Routed `pri()` and all 229 console `cout` insertions in 36 `.cc`
  files to `tn::out()`; `so_suplu.c` (4) and `hypo.c` (8) `printf` sites and the standalone
  `scripts/keyword_probe.cc` (1) to `tn_out_printf` with unchanged format strings. `tochnog.h` includes the
  sink; `makefile` and `makefile - Windows-Mingw64` build/link `tn_output.o`. File output (`.dbs`, `.flavia`,
  `.vtk`, gmsh, tabular) stays on its own `FILE*`; no first-party console code uses stderr, so there is no error
  sink. Added `tests/unit/output_sink_test.cc` (default writes to fd 1 via `dup2` capture; redirected sink
  captures `tn::out()`/`pri()`/`tn_out_printf` in order with unchanged bytes; restore + re-redirect). Developer
  page `ProjectDocs/manual-developer/output_sink.md` + README index added (this commit). Evidence: WB1 — no
  active `cout`/`printf`/`puts`/`putchar` to console outside the sink (grep clean; deliberate exceptions:
  `tn_output.cc` is the sink, `tests/unit/*` report via `std::cout`, and two commented-out `printf` in
  `so_suplu.c:123` / `hypo.c:852`); WB2 — redirection unit test added; WB4 — developer page + index present.
  Encoding preserved (byte-level edits; all touched `.cc`/`.h` stay ASCII, docs UTF-8; `file` checked).
  `database.cc` changed only at lines 12213-12252 (team A region 158-10846 untouched). No record enum, `.dbs`
  format, message or exit-code change. Delivery: feature-branch-chain on `port/w2-team-b`; slice boundary at
  9c9fe3a2 (implementation + test, 552 insertions) then this docs+log commit. WB3 (full gate, byte-identical on
  2181 inputs) is the orchestrator's to run; no gate report is named in this Log yet. Tester: review
  `git diff e1a7e0df..HEAD`, focus on the `cout`->`tn::out()` token routing (no format strings changed), the C
  bridge default/redirect paths, and that `pri_test.cc` still captures via `cout.rdbuf()` (the sink reuses
  `cout`, so it is unchanged).
  STATUS: done
- orchestrator 2026-12-22 commit (this entry): reviewed `9c9fe3a2` (sink is `std::cout` itself, stdio-synchronised;
  redirection swaps its streambuf; C files use `tn_out_printf` through the same streambuf; printf format strings
  unchanged). The launcher lost this run's accounting (L14); backfilled. Quick gate queued as `w2-team-b-q1`.
  STATUS: queued for quick gate
- orchestrator 2026-12-22 commit (this entry): quick gate `w2-team-b-q1` FAIL at the build (report
  `~/dev/tochnog-factory/reports/w2-team-b-q1.txt`): `time.cc:23` "'tn' has not been declared" (time.cc includes
  only `tn_time.h`, not `tochnog.h`). Fixed directly by adding `#include "tn_output.h"`; no other sink user lacks
  the header. Quick gate re-queued as `w2-team-b-q2`.
  STATUS: queued for quick gate
- orchestrator 2026-12-22 commit (this entry): quick gate PASS (report `~/dev/tochnog-factory/reports/w2-team-b-q2.txt`).
  Tester round 1: review WB1-WB4 (completeness of the routing: grep for remaining direct console writes; C bridge;
  unit test of redirection); the full gate after the tester decides byte identity and ordering.
  STATUS: handed to tester
- tester 2026-12-22 14:47 commit (this entry): reviewed `e1a7e0df..HEAD` independently, including all 208
  source hunks. Existing-source changes are only the authorized `cout` to `tn::out()` and `printf` to
  `tn_out_printf` token substitutions plus sink includes; format strings, manipulators and call order are unchanged.
  `database.cc` changes are confined to lines 12213-12252, outside team A's protected region, and non-ASCII byte
  counts are identical to the base in every touched source. WB1 PASS: no active first-party console
  `printf`/`cout`/`puts`/`putchar` remains outside `tn_output.cc`; direct `fprintf` calls target files. Deliberate
  non-production exceptions are unit-test reporting, two commented-out `printf` lines, and the vendored
  `third_party/superlu/slu_util.h` `CHECK_MALLOC` macro, which has no expansion in the tree. WB2 PASS by API and
  test review: default fd 1 capture, C/C++/`pri()` ordering, redirection and restoration are covered; added tests
  for `tn_out_vprintf`, nested capture restoration, custom-buffer `pubsync()`, and an untruncated 10,000-byte C
  write, and documented them. These new assertions have NOT run because agents must not invoke the test runner.
  WB3 has no PASS verdict yet: the latest report named in this Log is
  `~/dev/tochnog-factory/reports/w2-team-b-q2.txt`, quick-only GATE PASS at `76df9e0a` (clean build and audit;
  suite and unit tests explicitly skipped). No full gate report is named; byte identity on 2181 inputs and the
  added tests remain for the orchestrator's full gate. WB4 PASS: `output_sink.md` and its README index entry
  exist. No production source was changed by the tester.
  STATUS: done

- orchestrator 2026-12-22 commit 23f6f55a: full gate `w2-team-b-f1` PASS (build, suite, audit, byte-identical on 2181 inputs). Report: ~/dev/tochnog-factory/reports/w2-team-b-f1.txt. Merging into port/integration.
  STATUS: done
