# Wave 3, team C: P3.2 database ownership

Branch `port/w3-team-c`, based on `port/integration`. Rules: `odd/factory/RULES.md`. Spec:
`odd/tasks/cpp-port-factory.md` T7e (S4, S7); plan: `ProjectDocs/manual-developer/p3_database_plan.md` (read sections 1, 3, 4, 6 and the row of your stage).
Line numbers in the plan were taken before wave 2 moved the record table out of `database.cc` (now
`db_records.cc`); locate code by name, not by line.

Hard constraint for every stage: outputs stay byte-identical to the frozen C oracle on 2181 inputs (full gate),
the CLI keeps its stdout, stderr and exit status, `scripts/audit_db_buffers.py` exits 0. Tests never read Git
history or a fixed commit. Work in bounded chunks, commit after each, report progress in the Log.

## Unit

Stage P3.2 (plan section 3.1, rules 1-5 verbatim): `tn::Database` owns the record storage behind the existing free
`db_*` API.

1. A `tn::Database` class (declared in a new header `db_storage.h`, defined in `database.cc`; add NO new `.cc` file)
   that owns per-record, per-version vectors for integer and double data, `max_index`, the administration arrays
   that are run-mutable (for example `db_read`, run-defined calculated names), and the two long-record maps.
   Immutable record metadata stays in `db_records.cc` (`kRecordNames`, metadata): reference it, do not copy it.
2. Keep the five rules of plan 3.1 exactly: growth heuristic and MINIMAL/MAXIMAL behaviour unchanged, sentinels
   `LONG_MIN` / `DBL_MAX`, `db_int()`/`db_dbl()` return pointers into the same dense slots (same invalidation on
   growth), long-record keys and vectors unchanged, record enum order and `.dbs` untouched.
3. Access path for now: one process instance reached through `tn::current_database()` defined in `database.cc`
   (team B adds `RunContext` in parallel; the orchestrator wires the instance into the context after both merge, so
   do not include `run_context.h`). The free API and every call site keep their signatures.
4. `initia.cc` calculated-name storage moves into the database object only if it is database state; record the
   decision in the page.
5. Extend `tests/unit/db_api_test.cc`: dense and long-record allocation, growth sizes, sentinels, copy, deletion,
   version rotation, pointer stability rules, name cache. Also a `Database::clear()`/re-initialize test against a
   fresh object (plan section 5 item 5).
6. Run the buffer audit; one ASan/UBSan focused run of the unit tests following `AGENTS.md` (report it in the Log).
7. Developer page `ProjectDocs/manual-developer/database_storage.md` plus README index entry.

## Allowed edit surfaces

database.cc
db_storage.h
initia.cc (calculated-name storage only)
tochnog.h (database declarations only; never the record enum order or values)
scripts/audit_db_buffers.py (only if the storage move requires it; counts must stay identical)
tests/unit/db_api_test.cc
ProjectDocs/manual-developer/database_storage.md
ProjectDocs/manual-developer/README.md
odd/factory/w3-team-c.md

## Acceptance criteria

- WC1: storage owned by `tn::Database`; no file-scope storage arrays left in `database.cc` for record data.
- WC2: the five rules of plan 3.1 hold, each pinned by a unit test.
- WC3: free `db_*` API and call sites unchanged; audit exits 0 with identical counts.
- WC4: full gate PASS; ASan/UBSan focused run reported.
- WC5: developer page and README index present.

## Log

- coder 2026-12-22 16:07 commit d4199268: Implemented P3.2 in `database.cc` and new `db_storage.h`:
  `tn::Database` now owns dense per-record/version vectors, maxima, read flags, both long-record maps, the name
  cache, and calculated names; `tn::current_database()` supplies the single process instance without changing any
  free `db_*` signature. `initia.cc` now uses the owner's post-calcul name vectors. Added 25 focused checks to
  `tests/unit/db_api_test.cc` for growth, sentinels, pointer stability, copy/deletion/rotation, long-record keys,
  names, and clear-versus-fresh behavior. Added `database_storage.md` and its README index entry; post-calcul names
  are recorded as database state. `git diff --check` and before/after encoding checks PASS; all edits are within the
  allowed surfaces. `python3 scripts/audit_db_buffers.py` was attempted but exceeded the 30-second command limit,
  so its exit status and counts are unverified. No gate report is named in this Log. Per the protocol, no build,
  unit-test runner, or gate was run; consequently the focused ASan/UBSan run is also pending an orchestrator-run
  build. Tester: review d4199268, especially vector growth/pointer invalidation, reinitialization, and the fresh
  object assignment test; use the orchestrator's quick/full reports for WC3/WC4 and arrange the sanitizer evidence.
  STATUS: done

- orchestrator 2026-12-22 commit e61b9b8c: quick gate `w3-team-c-q1` PASS (clean build; audit rc 0 with identical
  counts "REVIEW 20, ok 3501, skip 662, unresolved 277"). Report: ~/dev/tochnog-factory/reports/w3-team-c-q1.txt.
  Quick skips suite and unit tests; the full gate runs them. The orchestrator runs the ASan/UBSan focused run after
  the full gate. Tester round 1: review WC1-WC5 on `port/integration..HEAD` (growth, sentinels, pointer
  invalidation, long records, clear vs fresh); you may build and run `tests/unit/db_api_test.cc` (one job, AGENTS.md
  limits).
  STATUS: handed to tester

- tester 2026-12-22 16:18: Reviewed `port/integration..c5b72e5d` (code in d4199268). Diff touches only the allowed
  surfaces; `database.cc`, `db_storage.h`, `initia.cc` and the test stay ASCII (`file`), `git diff --check` clean,
  no stale `extern` of the moved arrays is left in `tochnog.h`, no other `.cc` uses `int_data`/`dbl_data` directly
  (only `db_int()`/`db_dbl()`). `db_allocate`/`db_data_length_increase`/`db_delete`/`db_copy` map the old
  `new[]` + sentinel fill + prefix copy onto `resize`/`assign`/`swap` with identical sizes (`index<=max_old` early
  return, `index/10` with minimum 1, no growth for no-index records); `initialize()` = `clear()` + old
  `db_initialize` body, which additionally clears long records and calculated names (safe: `db_initialize` runs
  once per process, `input.cc:872`). Gate report `w3-team-c-q1` (quick): PASS, build rc 0, audit rc 0 with
  identical counts; it skips suite and unit tests, so WC3 (outputs) and WC4 (full gate) are not yet proven by a
  report. Built `tests/unit/db_api_test.cc` against the gate objects in scratch (one job, `ulimit -v 4000000`,
  `timeout`, `LC_ALL=C`): the coder's test FAILED one check, "db_copy preserves dense values, holes and max_index"
  expected `max==3` but `db_put` allocates MAXIMAL (index 3 -> max 4); the values and the hole were right, so the
  expectation was wrong, not the port. Fixed the expectation and added checks for: `db_int()` addressing the owning
  dense vector slot and `max_index`/logical size agreement (rule 3), the integer long-record key, vector and return
  pointer (rule 4), a default-constructed `Database` cleared over all records and versions and `initialize()`
  rebuilding its name cache (section 5 item 5). Result 69 passed / 0 failed. Focused ASan/UBSan run
  (`database.cc`, `initia.cc` and the test rebuilt with `-fsanitize=address,undefined -fno-omit-frame-pointer -g
  -O1`, linked with the gate objects, `ASAN_OPTIONS=hard_rss_limit_mb=4000:detect_leaks=0`): 69 passed, no
  sanitizer report; log `~/dev/tochnog-factory/scratch/w3-team-c/asan/db_api_test.out`. Verdicts: WC1 PASS (dense
  and long storage, `max_index`, `db_read`, both name stores owned by `tn::Database`; the file-scope arrays left in
  `database.cc` are the immutable schema filled by `db_records.cc`, referenced not copied); WC2 PASS (five rules
  pinned in `db_api_test.cc`); WC3 PASS for the audit (gate report, identical counts) and PENDING for outputs (no
  full gate report named in this Log yet); WC4 PENDING (no full gate report yet; ASan/UBSan run reported above);
  WC5 PASS (`database_storage.md` and README entry). No further gate report is named in the Log.
  STATUS: done

- orchestrator 2026-12-22 commit d96dbd38: tester PASS on WC1, WC2, WC5; ASan/UBSan focused run clean (69 passed). Full gate `w3-team-c-f1` queued.
  STATUS: queued for full gate

- orchestrator 2026-12-22 commit 74831503: full gate `w3-team-c-f1` PASS (suite and unit tests, audit 0, byte-identical on 2181 inputs). Merging into port/integration.
  STATUS: done
