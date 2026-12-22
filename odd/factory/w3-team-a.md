# Wave 3, team A: P3.0 characterization harness

Branch `port/w3-team-a`, based on `port/integration`. Rules: `odd/factory/RULES.md`. Spec:
`odd/tasks/cpp-port-factory.md` T7e (S4, S7); plan: `ProjectDocs/manual-developer/p3_database_plan.md` (read sections 1, 3, 4, 6 and the row of your stage).
Line numbers in the plan were taken before wave 2 moved the record table out of `database.cc` (now
`db_records.cc`); locate code by name, not by line.

Hard constraint for every stage: outputs stay byte-identical to the frozen C oracle on 2181 inputs (full gate),
the CLI keeps its stdout, stderr and exit status, `scripts/audit_db_buffers.py` exits 0. Tests never read Git
history or a fixed commit. Work in bounded chunks, commit after each, report progress in the Log.

## Unit

Stage P3.0 of the plan: pin the current behaviour before any state moves. No production code changes.

1. Unit tests in `tests/unit/` (each file is a standalone program compiled against the build objects, see
   `scripts/unit_tests.sh` and the existing tests for the pattern) that pin, through the public free API:
   include/define parsing (nested defines, arithmetic, conditionals), the RNG sequence of `math.cc` (a known
   sequence from a fixed seed, and negative-seed reinitialization), solver fallback announcement, and nested worker
   failure behaviour (status and diagnostics; reuse `tests/unit/error_path_test.cc` patterns).
2. Validation-suite cases in `validation-suite/test-2026/` registered in `scripts/build_safe.sh` (follow the
   existing registration pattern) that pin first-run `.dbs` content and output sequence file names (sequential
   `.dbs`, VTK or Gmsh numbering starting at zero) for small inputs.
3. A small in-process lifecycle driver is OPTIONAL here: only if it needs no production change. Otherwise describe in
   the developer page what P3.1 must provide for it.
4. Developer page `ProjectDocs/manual-developer/p3_characterization.md` (what is pinned, where, how to add a case)
   plus the README index entry. Update the plan's P3.0 row status only by a one-line note in your page, not by
   editing the plan.

## Allowed edit surfaces

tests/unit/p3_*.cc
validation-suite/test-2026/p3_*
scripts/build_safe.sh (suite registration of your new cases only)
ProjectDocs/manual-developer/p3_characterization.md
ProjectDocs/manual-developer/README.md
odd/factory/w3-team-a.md

## Acceptance criteria

- WA1: each pinned behaviour of item 1 has a unit test that passes on the unmodified code.
- WA2: new suite cases pass in `scripts/build_safe.sh` and are registered.
- WA3: no production source file changed (`git diff --stat port/integration` lists only allowed surfaces).
- WA4: full gate PASS.
- WA5: developer page and README index present.

## Log
