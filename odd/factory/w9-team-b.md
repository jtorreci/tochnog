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
