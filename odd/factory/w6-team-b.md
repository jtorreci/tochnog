# Wave 6, team B: P3.8b second-run acceptance matrix

Branch `port/w6-team-b`, based on `port/integration`. Rules: `odd/factory/RULES.md`. Spec:
`odd/tasks/cpp-port-factory.md` T7h (S4, S7); plan: `ProjectDocs/manual-developer/p3_database_plan.md` section 5
(the matrix, read it whole) and 6. Background: `p3_characterization.md` (the P3.0 in-process driver),
`run_context.md`, `worker_state.md`.

Hard constraint: you write tests, inputs and documentation only; production code is not yours. Outputs stay
byte-identical to the frozen C oracle (full gate). Tests never read Git history or a fixed commit. Work in bounded
chunks, commit after each, report progress in the Log.

## Unit

Plan section 5: "A successful first run, a unit suite, or the absence of a crash is not second-run evidence. All six
cases and the normal frozen-output gate are required before M19 exposes sequential reentrancy."

1. **Entry.** Call only `tn::run_main` as declared in `tn_run.h` (team A implements it in parallel; until their
   merge your tests compile but do not link, which is expected). Do not call `initialize()` / `top()` /
   `exit_tn()` directly.
2. **Harness.** New `tests/unit/p3_second_run_test.cc` (plus `tests/unit/p3_second_run_support.h` if it helps). For
   each case: a reference run of each input in its own fresh forked process (one `run_main` call), and the case
   sequence in one forked child (several `run_main` calls in the same process). Each run in its own `mktemp -d`
   directory with the same input basename (plan: "so path text does not confound byte comparison"). Compare exit
   status, captured stdout and stderr, and every generated file byte-for-byte; on a mismatch print the case, the
   run, the file and the first differing offset. Clean up the directories.
3. **The six cases** of plan section 5, all of them: same input twice; A/B/A contamination; failure then success
   (unknown input, a `db_error`, a nested worker `tn::fatal`, each followed by the same valid input); the thread
   matrix (cases 1-3 with `options_processors` 1 and 4, plus no live worker after each call); fresh versus reset
   (`Database::clear()/initialize()` against a fresh `Database`, dense and long records); print/state coverage
   (sequential `.dbs`, Gmsh, Tecplot, VTK, history smoothing, GiD error files, solver fallback announcements, plastic
   warnings, post-force previous velocity, map/MPC caches, negative-seed RNG reinitialization).
4. **Inputs.** Prefer existing suite inputs (`validation-suite/`, small and fast, cite their path). Write new ones
   only where no existing input covers an item of case 6, under `validation-suite/test-2026/second-run/`, each a few
   seconds at most under AGENTS.md limits. Keep the whole test under 5 minutes with 1 job.
5. **Findings.** A mismatch that comes from production state (not from the harness) is a finding: do not fix
   production code; write it in the Log with case, input, file and offset, and mark it `FINDING:` so the
   orchestrator routes it.
6. **Page.** New `ProjectDocs/manual-developer/second_run_matrix.md` (what each case runs, which input covers which
   item of case 6, how to read a failure, how to add a case); README index entry; update the "What P3.1 must
   provide" paragraph of `p3_characterization.md` to point at it.

## Shared pattern (wave 6)

Team A implements `tn::run_main` and the lifecycle closeout (`tn.cc`, `tn_run.cc`, `miscel.cc`, `rotate3d.cc`,
`print_vt.cc`, `hypo.c`, `sysposix.cc`, `run_context.*`) and writes `tests/unit/p3_lifecycle_test.cc`. Team C
converts strings in `db_records.cc`, `calcul_force.cc`, `bounda.cc`, `initia.cc`, `database.cc`.

1. Checks you may run yourself, one job, AGENTS.md limits: `g++ -std=gnu++17 -fsyntax-only -iquote . <file>.cc` on
   each test file. After the orchestrator names a gate report in this Log (after team A's merge), you may compile and
   run unit tests against the objects in `~/dev/tochnog-factory/work/<label>/src` the way `scripts/unit_tests.sh`
   does. Never report a test as passing unless you ran it.
2. Every tochnog run inside the test inherits the `ulimit -v 4000000` of the unit-test run; do not raise it.

## Allowed edit surfaces

tests/unit/p3_second_run_test.cc
tests/unit/p3_second_run_support.h
validation-suite/test-2026/second-run/
ProjectDocs/manual-developer/second_run_matrix.md
ProjectDocs/manual-developer/p3_characterization.md
ProjectDocs/manual-developer/README.md
odd/factory/w6-team-b.md

## Acceptance criteria

- WB1: all six cases of plan section 5 implemented through `tn::run_main`, every item of case 6 covered by a cited
  input.
- WB2: comparisons cover status, stdout, stderr and every file byte-for-byte, with a precise mismatch report.
- WB3: after team A's merge the test passes (or each failure is a logged `FINDING:` routed and resolved); under 5
  minutes; full gate PASS.
- WB4: page, README index and the `p3_characterization.md` pointer present.

## Log
