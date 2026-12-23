# Wave 9, team B: developer manual structure and architecture pages

Branch `port/w9-team-b`, based on `port/integration`. Rules: `odd/factory/RULES.md` with the overrides below.
Spec: `odd/tasks/docs-audit-gnu-style.md` S1 (step 1 of the plan in
`ProjectDocs/report/documentation-audit-2026-12-23.md`, developer part, and its 2.3).

## Documentation overrides (wave 9)

This wave changes documentation and documentation tools only. These overrides replace the code rules of
`odd/factory/RULES.md`; every other rule there applies (surfaces, git, scratch, log protocol, STATUS line).

- Never change a `.cc`, `.h`, makefile, test input or `scripts/build_safe.sh`. The docs gate fails on any of them.
- Follow `ProjectDocs/style/documentation-style.md` exactly for every new or rewritten page.
- Every claim about the code must be checked against the source in this worktree (grep, or the codegraph index).
  Name files and functions, never line numbers.
- A reference Tochnog binary built from `port/integration` (commit in `~/dev/tochnog-factory/bin/COMMIT`) is at
  `~/dev/tochnog-factory/bin/tochnog`. Run examples with `python3 scripts/docs/run_examples.py <page.md>`, which
  applies the memory limit and timeout. Never build Tochnog.
- Check pages with `python3 scripts/docs/check_pages.py --strict <page.md>` (add `--architecture` for pages with a
  free structure).
- Figures follow the style guide: `fig/<name>.svg` plus `fig/<name>.pdf`, with their source (`.py` with
  matplotlib, or TikZ `.tex` built with `pdflatex`/`lualatex`) committed next to them.
## Unit

1. Architecture pages, new, free sections (`--architecture`), current state of the C++ code only:
   - `architecture.md`: the start-here page. Source layout (which `.cc` holds what), the main data structures
     (`tn::RunContext` and its parts, `tn::Database`), where to read next. Link the existing pages
     (`run_context.md`, `record_table.md`, `db_buffer_contract.md`, `embedded_lifecycle.md`, `error_path.md`,
     `worker_state.md`, `output_sink.md`, `linear_solver_interface.md`) instead of repeating them.
   - `control_flow.md`: from `main` / `run_main` through input, `top()`, the control loop and a timestep
     (step start, iterations, element loop, solve, step close) to the end of the run, naming each function and
     the module that plugs in at each point. A figure of the flow is welcome.
   - `database_model.md`: `db()` and its tasks, records and indexes, `VERSION_NORMAL`/`NEW`/`START`, data
     classes, the dof layout (`nuknwn`, `npuknwn`, `nder`) and the `*_indx` offsets, with small code examples.
   - `threading.md`: the rules for code that runs in the worker pool (`parallel_*` routines): which state is
     per thread and which per run, the data lock, what must not be written inside a parallel loop. Base it on
     `worker_state.md`, `multithread_correctness.md`, `error_path.md` and the code.
   - `build_and_test.md`: one guide to `scripts/build_safe.sh`, the unit tests (`tests/unit`), the validation
     suite, `scripts/output_baseline.sh` and the factory gate: what each proves and how to run it.
   - `adding_a_feature.md`: the end-to-end walk-through: record enum at the end before `LAST_DUMMY`,
     `kRecordNames` and `db_records_initialize()`, the parser, the consumer, a suite test, both manual pages,
     the convergence trackers.
2. `README.md`: rewrite it as a topic-ordered index. Start with the architecture pages, then group every existing
   page by topic (architecture and infrastructure, input, records and database, elements, boundary conditions
   and loads, materials, other fields, solvers, output, checks). Each entry is one line. No dates, task IDs or
   history in the index. Every page now listed must stay listed exactly once.
3. Contradictions between architecture pages (2.3 of the audit): bring `p3_database_plan.md`,
   `database_storage.md` and `record_table.md` up to date with the code (`run_context.md`, `solver_state.md`
   and `print_state.md` describe the current state), keeping their history in a closing `## History`.

## Shared pattern (wave 9)

Team A writes the user manual, team C the verification documents, team D the Texinfo generator. The
orchestrator will normalise headings and remove stale references (`tochnog-mod.h`) on all other pages by
script after this wave: do not touch other pages.

## Allowed edit surfaces

ProjectDocs/manual-developer/README.md
ProjectDocs/manual-developer/architecture.md
ProjectDocs/manual-developer/control_flow.md
ProjectDocs/manual-developer/database_model.md
ProjectDocs/manual-developer/threading.md
ProjectDocs/manual-developer/build_and_test.md
ProjectDocs/manual-developer/adding_a_feature.md
ProjectDocs/manual-developer/p3_database_plan.md
ProjectDocs/manual-developer/database_storage.md
ProjectDocs/manual-developer/record_table.md
ProjectDocs/manual-developer/fig/*
odd/factory/w9-team-b.md

## Gate commands

    python3 scripts/docs/check_pages.py --strict --architecture ProjectDocs/manual-developer/architecture.md ProjectDocs/manual-developer/control_flow.md ProjectDocs/manual-developer/database_model.md ProjectDocs/manual-developer/threading.md ProjectDocs/manual-developer/build_and_test.md ProjectDocs/manual-developer/adding_a_feature.md ProjectDocs/manual-developer/p3_database_plan.md ProjectDocs/manual-developer/database_storage.md ProjectDocs/manual-developer/record_table.md
    python3 -c "import re,os;d='ProjectDocs/manual-developer';r=open(d+'/README.md').read();L=re.findall(r'\]\(([\w\-]+)\.md\)',r);P={f[:-3] for f in os.listdir(d) if f.endswith('.md') and f!='README.md'};dup={x for x in L if L.count(x)>1};miss=P-set(L);print('dup',sorted(dup),'missing',sorted(miss));assert not dup and not miss"

## Acceptance criteria

- WB1: the six architecture pages exist, follow the style guide, and every file, function, type and record they
  name exists in the source (the tester checks each one).
- WB2: the README is ordered by topic, starts with the architecture pages, and lists every page exactly once.
- WB3: `p3_database_plan.md`, `database_storage.md` and `record_table.md` no longer contradict the code or
  `run_context.md`.
- WB4: no file outside the allowed surfaces changes, and the docs gate passes.

## Log

- coder 2026-12-23 23:47 commit 1ebb72e9, 6c9bd39d, 9b2cbc50, f3760c53: the unit is written and committed on
  `port/w9-team-b`, in four work-unit commits.
  - `architecture.md` (new): the start-here page. The source layout of the 131 translation units and the 24 headers, in
    eleven areas; every `.cc` file of the repository appears in exactly one row (checked with a script). The run context
    and its seven members, one per state family, with the page that documents each. The record schema and the links to
    the existing pages.
  - `control_flow.md` (new): `main()` and `tn::run_main()`, the input, the control loop, a time step (step start, the
    equilibrium iteration, the element loop, the solve, the passes after the solve, step close) and the end of the run,
    with a table of the module that plugs in at each point and the figure `fig/control_flow.svg` (source
    `fig/control_flow.py`, matplotlib; the `.pdf` is the print version).
  - `database_model.md` (new): the records, the metadata and the defaults, the name lookup and the alias table, `db()`
    and its four tasks, the dense and long storage with its sentinels, the versions and the layout of the unknowns
    (`nuknwn`, `npuknwn`, `nder`, the `*_indx` offsets), with two small code examples.
  - `threading.md`, `build_and_test.md`, `adding_a_feature.md` (new): the worker-pool contract, the build and the
    verification layers, and the walk-through of a new keyword.
  - `README.md`: rewritten as a topic-ordered index. The six architecture pages first, then the input, the records and
    the database, the elements, the boundary conditions and the loads, the materials, the other fields, the solvers, the
    output and the checks. 551 entries, every page of the directory exactly once, one line each, without dates, task
    identifiers or history. The 36 truncated lines of the generated base were rewritten by hand.
  - `p3_database_plan.md`: no longer "paper only". It states the contract, what the code does now (one row per stage
    with the page that documents it), the rules the design requires, the second-run acceptance matrix and the risks. The
    state inventory by file and line number is gone; its history moved to a closing `## History`.
  - `database_storage.md`: the "reset boundary" section no longer says that the solver state, the output counters and
    the thread state are still globals; it names the owner of each family and points at the acceptance matrix.
  - `record_table.md`: the schema arrays are not waiting for an owner; they are the shared interface of the schema
    (`db_records.h`) and `tn::Database` owns the values, not the description.
  - Evidence I ran myself: `python3 scripts/docs/check_pages.py --strict --architecture` on the nine pages of the gate
    command reports `pages: 9 checked, 0 errors`; the README coverage command of the gate reports `dup [] missing []`;
    `python3 scripts/docs/check_pages.py` on the ten changed pages reports `0 errors` (only the "non-canonical heading"
    warnings of the free architecture pages). No gate was run by me: the quick and the full gate are the orchestrator's.
  - What the tester should look at: every file, function, type, record, script and environment variable named in the
    nine pages against the source of this worktree (WB1); that the README lists the 551 pages exactly once and starts
    with the six architecture pages (WB2); that the three database pages no longer contradict `run_context.md`,
    `solver_state.md` and `print_state.md` (WB3); and that the diff touches no file outside the allowed surfaces
    (WB4). Two claims of the delegated pages were wrong and were corrected: `parallel_new_dof_diagonal` is not called
    from `bounda.cc`, and the `external` metadata of a record means that it also belongs to the data file.
  STATUS: done
- orchestrator 2026-12-23 23:48: reviewed the coder commits (5, 14 files). Docs gate `w9-team-b-q1` on `e20df8de`: PASS (report ~/dev/tochnog-factory/reports/w9-team-b-q1.txt; 9 pages strict-clean, README lists every page once). Tester launched.
  STATUS: done
- tester 2026-12-23 23:56 progress (not the final verdict): the diff is inside the allowed surfaces and the quick report is
  `GATE PASS`. WB2 passes the independent coverage/order check: 551 links for 551 pages, no duplicates, missing or
  extra pages, one link per line and the requested topic order. The WB1 source audit found incorrect claims in all six
  new pages; WB3 also found stale ownership/history wording in `record_table.md` and `database_storage.md`. Corrections
  are in progress. No gate was run by the tester.
- tester 2026-12-24 00:02 commit ef1c61bc: completed the independent review and corrected the source claims that failed
  it. The fixes cover the makefile's explicit object list and header roles, conditional/nonlocal element-loop and
  `control_system_call()` ordering, alias resolution, `db_len()`, long-record keys, dof-array ownership, worker
  dispatch/locking and vector sizing, the `tslv_override` exception, and the accepted-differences path. Added the
  missing status lines and normalised the architecture titles. No source, script, test input or figure changed.
  - WB1: PASS. The read-only source audit covered the files, functions, types, records, constants, scripts and
    environment variables named by all six pages, with direct source readback of the reported defects. After the
    corrections, `check_pages.py --strict --architecture` reports `pages: 9 checked, 0 errors`; the source-layout
    table has 131 unique root `.cc` entries with no duplicate, missing or extra file, and the 24 root headers and
    three figure artifacts were checked.
  - WB2: PASS. The README starts with the six architecture pages and uses the requested topic order. The independent
    check found 551 links for 551 pages, no duplicates, missing or extra pages, one page link per entry line and no
    date/task/history markers.
  - WB3: PASS. `p3_database_plan.md`, `database_storage.md` and `record_table.md` were checked against
    `run_context.md`, `solver_state.md`, `print_state.md`, `run_context.h` and `db_storage.h`. `record_table.md` no
    longer assigns value-storage ownership to `database.cc`; the historical P5/P6 and differential-probe text is in
    its closing History, and `database_storage.md` now opens with the current ownership contract.
  - WB4: PASS. The complete base-to-working-tree scope check found 14 changed paths and none outside the allowed
    surfaces. Latest gate report `~/dev/tochnog-factory/reports/w9-team-b-q1.txt`: `GATE PASS` on `e20df8de`, before
    these tester corrections. The tester ran no gate; the orchestrator's full gate on the corrected HEAD remains the
    next verification step.
  - Other checks run: the unit's README command prints `dup [] missing []`; `git diff --check` passes. An initial
    source-layout probe counted prose mentions as table entries and was corrected to parse only the file column; the
    valid rerun passed. Native assessment: passive/non-executable, structural readback only, no independent verifier.
  STATUS: done
- orchestrator 2026-12-24 00:04: tester PASS (WB1-WB4). Final docs gate `w9-team-b-f1` on `6f461d22`: PASS (report ~/dev/tochnog-factory/reports/w9-team-b-f1.txt). Merged into port/integration.
  STATUS: done
