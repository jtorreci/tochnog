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
