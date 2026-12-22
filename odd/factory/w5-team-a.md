# Wave 5, team A: P3.3b initialization switches and dof layout in the run context (compiler-driven codemod)

Branch `port/w5-team-a`, based on `port/integration`. Rules: `odd/factory/RULES.md`. Spec:
`odd/tasks/cpp-port-factory.md` T7g (S4, S7); plan: `ProjectDocs/manual-developer/p3_database_plan.md` (sections 1,
2.2, 3, 4 row P3.3, 6). Background: `run_context.md`, `input_state.md` (P3.3a, wave 4). Line numbers in the plan
predate waves 2-4: locate code by name.

Hard constraint: outputs stay byte-identical to the frozen C oracle on 2181 inputs (full gate), the CLI keeps its
stdout, stderr and exit status, `scripts/audit_db_buffers.py` exits 0. Tests never read Git history or a fixed
commit. Work in bounded chunks, commit after each, report progress in the Log.

## Owner decision (2026-12-22)

The 179 file-scope globals of `initia.cc` have about 8200 uses in 116 files (`ndim` alone about 2700). The owner chose
a **mechanical rename**: every function that uses them takes one alias at entry and writes `ini.ndim`. No macro
facade (`#define ndim ...` is forbidden), no accessor per use, no `reset()`.

## Unit

1. **State struct.** New header `init_state.h`, `struct tn::InitState`, context member `InitState init;` in
   `struct RunContext` (`run_context.h`: one include and one member line, nothing else). It holds every file-scope,
   non-`thread_local` variable defined in `initia.cc`: the switch block (`echo` ... `nonlocal_first_set`), the layout
   block (`any_runtime`, `nder`, `npuknwn`, `nuknwn`, `npointmax`, `nprinc`, every `*_indx`), `data_file`,
   `data_file_base`, `initialization_names`, `map_version_from/to`, `map_always`, the `post_*` workspaces,
   `calcul_*`, `geometry_ent`, `nodes_in_geometry`, `parallel_active`, `eigen_active`, `hyper_active`,
   `timestep_decrease`, `solve_*`, `options_element_dof`, `element_dof_only`, `tn_print_precision`,
   `options_nonlocal_softvar`, every `check_*`. Initializers copied verbatim (`nder=1`, `npointmax=27`, `-1` indices,
   `maxei_indx=0`, `-YES`, precision 12); a static zero becomes an explicit `= 0` / `{}` / `nullptr`. Raw owning
   pointers stay raw pointers with their current allocation/free sites (RAII is a later stage; list them in the page).
   The `thread_local` `swit_*` stacks stay in `initia.cc` untouched. The `post_calcul_name*` functions stay as they are.
2. **Remove the globals** from `initia.cc` and their `extern` declarations from `tochnog.h`.
3. **Codemod, compiler-driven.** Write `scripts/codemod_init_state.py` and let it do the rewrite; do not edit
   thousands of sites by hand. Method:
   - compile each translation unit with `g++ -std=gnu++17 -fsyntax-only -iquote .` plus the `-D`/`-I` flags that
     `scripts/build_safe.sh` uses for the canonical build (read them from that script), one job;
   - for each error "'<name>' was not declared in this scope" whose name is a moved member, rewrite exactly that
     token (file, line, column) to `ini.<name>`;
   - in each enclosing function body that received a rewrite, insert once, as its first statement,
     `auto &ini = tn::current_run().init;` (include `run_context.h` in that file if missing);
   - repeat until every TU compiles. Locals and parameters that shadow a moved name (for example `ndim` in
     `interface.cc`, `nuknwn` in `map.cc`) compile and stay untouched, which is correct;
   - the script must be **idempotent and rerunnable on another base**: the orchestrator will rerun it on
     `port/integration` after merging teams B and C of this wave instead of resolving textual conflicts. It fails
     loudly (non-zero exit, file:line) if a function already declares an identifier `ini`, if an error points into a
     macro definition, or if it cannot find the enclosing function;
   - macros that read a moved name (known: `CONV_IP_PATCH` in `map.cc`) are fixed by hand so every expansion site
     has `ini` in scope; list them in the page;
   - after the build is clean, the script scans every `.cc`/`.h` for a remaining bare use of a moved name that is not
     a local/parameter declaration or `ini.`/`.`/`->` access (code under `#if` branches the canonical build does not
     compile); list each in the page and convert it by hand.
   - static initializers in other files that read a moved name would now run before any `RunScope`: report them.
4. **Commits.** Keep two kinds of commits apart: (a) hand-written: `init_state.h`, `run_context.h`, `initia.cc`,
   `tochnog.h`, the script, macro fixes, tests, pages; (b) one commit holding only the script's output, message
   `refactor(port): apply codemod_init_state to the init-state consumers`. The orchestrator cherry-picks (a) and
   reruns the script for (b) at integration.
5. **Hot paths.** One alias per function, never per loop iteration. `tn::current_run()` is an out-of-line call; the
   alias keeps it out of inner loops. Lambdas in this code capture `[&]`, which keeps the alias a reference; a `[=]`
   capture would copy the struct: the script fails loudly on one.
6. **Tests.** New `tests/unit/init_state_test.cc` (shared pattern item 8: documented defaults including the non-zero
   ones; two fresh contexts independent). Fix any existing unit test that now needs a `RunScope` (install it, change
   nothing else).
7. **Pages.** New `ProjectDocs/manual-developer/init_state.md` (what moved, the codemod and how to rerun it, macros
   and `#if` sites fixed by hand, raw pointers left for RAII, static-init findings); update `run_context.md`; README
   index entry.

## Shared pattern (wave 5)

Teams B (P3.5 worker scratch) and C (P5 strings in `calcul.cc`/`input.cc`) work in parallel on other files; they do
not touch the moved names' declarations. Your codemod output will touch their files: that is why it is rerun at
integration.

1. Run state moves into one struct in its own header inside `namespace tn`; member initializers only, no
   constructor logic, no `reset()`.
2. `run_context.h`: exactly one `#include` and one member line.
3. Access through `tn::current_run().<member>`, one alias at function entry. Never bind a file-scope or `static`
   reference or pointer to context state.
4. `thread_local` scratch is team B's this wave: leave it untouched.
5. Byte identity: keep evaluation order and every message schedule.
6. Checks you may run yourself, one job, AGENTS.md limits: `g++ -std=gnu++17 -fsyntax-only` as above (the codemod
   needs it). After the orchestrator names a gate report in this Log, you may compile and run unit tests against the
   objects in `~/dev/tochnog-factory/work/<label>/src` the way `scripts/unit_tests.sh` does. Never report a test as
   passing unless you ran it.

## Allowed edit surfaces

init_state.h
run_context.h
initia.cc
tochnog.h (removal of the moved `extern` declarations only; never the record enum)
scripts/codemod_init_state.py
*.cc (codemod output only, plus hand fixes for macros, `#if` branches and missing includes)
*.h (codemod output only, plus hand fixes for macros)
tests/unit/*.cc (new init_state_test.cc; existing tests only to install a RunScope)
ProjectDocs/manual-developer/init_state.md
ProjectDocs/manual-developer/run_context.md
ProjectDocs/manual-developer/README.md
odd/factory/w5-team-a.md

## Acceptance criteria

- WA1: every non-`thread_local` file-scope variable of `initia.cc` lives in `tn::InitState`, defaults verbatim; no
  macro facade; no file-scope binding to context state.
- WA2: `scripts/codemod_init_state.py` is idempotent (a second run changes nothing) and rerunnable; it fails loudly
  on the cases of item 3.
- WA3: hand-written and generated changes are in separate commits (item 4).
- WA4: unit tests pass; audit exits 0 (count changes explained); full gate PASS.
- WA5: page and README index present, with the hand-fixed sites listed.

## Log
