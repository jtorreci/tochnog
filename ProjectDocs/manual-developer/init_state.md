# Initialization state (P3.3b)

`init_state.h` declares `tn::InitState`, and `run_context.h` embeds one instance
as `tn::RunContext::init`. The 182 members are all file-scope, non-`thread_local`
variables formerly defined in `initia.cc`:

- initialization and material/unknown switches from `echo` through
  `nonlocal_first_set`;
- runtime and degree-of-freedom layout (`any_runtime`, `nder`, `npuknwn`,
  `nuknwn`, `npointmax`, `nprinc`, and every `*_indx` belonging to that block);
- input file names, initialization record names and map version switches;
- postprocessing and `calcul` workspaces, geometry selection, parallel/eigen/
  hyper/timestep flags, and solver views;
- element-dof and nonlocal-softvar options, print precision, and every
  `check_*` setting/result.

The old definitions and their `extern` declarations are gone. The
`thread_local` `swit_element_stack`, `swit_node_stack` and
`swit_routine_stack` remain in `initia.cc`; the `post_calcul_name*` functions
also remain unchanged and continue to use the database's name vectors.

## Defaults and ownership

Member initializers preserve the former static storage defaults. In particular,
`ndim=-1`, `nder=1`, `npointmax=27`, the dof indices are `-1` except
`maxei_indx=0`, `options_element_dof=-YES`, `tn_print_precision=12`, and the
`check_*` switches retain their distinct `-YES`/`-NO` values. Formerly implicit
static zero initialization is explicit with `= 0`, `{}` or `nullptr`. There is
no constructor logic or whole-state `reset()`.

Four pointer members remain raw pointers. `nodes_in_geometry` is the owning
allocation: `bounda.cc` still allocates it with `get_new<long int>()` and
releases it with `delete[]` at the existing site. `solve_global_local`,
`solve_b` and `solve_x` are non-owning views of the automatic `std::vector`
workspaces in `so.cc`; `solve()` still resets those views to null before return.
Changing the owning allocation to RAII is deferred, not silently mixed into
this mechanical migration.

`tests/unit/init_state_test.cc` checks every scalar default, every zeroed array
element, all null pointers and the empty vector. It also checks that a second
fresh `RunContext` retains its defaults after the first is modified, and that
nested `RunScope` objects select the corresponding `InitState`.

## Access pattern

Consumers use one function-local reference:

```cpp
auto &ini = tn::current_run().init;
```

It is the first statement of the migrated calculation body. If a unit test or
worker callback installs a `RunScope` internally, the alias immediately follows
that guard in the same brace block; binding it earlier would call
`current_run()` without an active context. The same rule applies after an
`active_run()` null guard. Sibling blocks that install different contexts each
receive their own alias; an alias in one sibling is not visible in the other.
An alias in an enclosing block is reused. No file-scope or function-static
reference or pointer is bound to context state. The alias is outside loops, so
the out-of-line `current_run()` call does not move into a hot inner loop.

Locals and parameters that shadow a former global retain their names and
meaning. Lambdas must not copy the large state through a captured reference;
the codemod rejects a rewritten use inside a `[=]` lambda. No such capture was
present in the migrated sources.

## Compiler-driven codemod

`scripts/codemod_init_state.py` performs the mechanical rewrite after the
hand-written declaration removal is present:

```sh
PYTHONDONTWRITEBYTECODE=1 python3 scripts/codemod_init_state.py
```

With no arguments it checks every canonical production `.cc` (the `sysposix`
backend) and every `tests/unit/*.cc` translation unit. It mirrors the default
solver/include detection in `scripts/build_safe.sh`; in a linked worktree it
finds `external-downloads` beside the main checkout just as
`scripts/factory/gate.sh` does for its exported build. Optional source
arguments bound a diagnostic run, and `--check` performs no writes.

For each translation unit the script runs one-job
`g++ -std=gnu++17 -fsyntax-only -iquote .` with JSON diagnostics. It rewrites
the reported byte-exact moved-name token to `ini.<name>`, inserts the function
alias and `run_context.h` include, and recompiles that unit until it is clean.
GCC reports an undeclared name only once per function, so several passes are
expected. Secondary type errors are deferred while moved-name diagnostics
remain, because they can be cascades of those missing declarations; any error
left after that is fatal.

The tool preserves source bytes through a one-to-one latin-1 mapping and uses
GCC `byte-column`, not tab-expanded display columns. For `assert()` macro
arguments, where GCC points at `assert` instead of the argument, it accepts
only one unambiguous whole-token occurrence on the diagnosed line. It fails
with file and line when a diagnostic is in a project macro definition, a token
is ambiguous, no enclosing function exists, an unrelated identifier `ini`
already exists, or a default-copy lambda would copy `InitState`. Existing
`auto &ini = tn::current_run().init;` and guarded `auto &ini = run->init;`
aliases are recognized and reused only where their lexical scope is visible.

After compilation, a lexical scan covers root `.cc`/`.h` and unit tests,
including inactive preprocessor branches. It ignores comments, literals,
member access, and the lexical scopes of local/parameter declarators (including
multi-declarator lists). Any other bare moved name is an error. A successful
second invocation performs no writes, which is the idempotence/rerun contract
used when this unit is replayed on an integrated base.

## Hand-fixed macro and inactive sites

- `tochnog.h`: `TN_PRECISION` expands to
  `(tn::current_run().init.tn_print_precision)`. The script adds
  `run_context.h` to its consumers that did not already include it; no alias is
  needed at each precision call.
- `map.cc`: `CONV_IP_PATCH` reads `ini.ndim`; every expansion is in a function
  receiving the alias.
- `tn.cc`: `main` has a hand-written alias immediately after its `RunScope`.
  Both the inactive `MPI_USE` `strcpy(ini.data_file, "tn.dat")` branch and the
  canonical argument branches therefore work without depending on a generated
  alias from another commit.
- `miscel.cc`: `exit_gid_error_print` binds `auto &ini = run->init` after its
  `active_run()` null guard, preserving context-free error-handler returns.
- `sysother.cc`: `parallel_sys_next_of_loop` and `parallel_sys_routine` use
  `ini.parallel_active` in the noncanonical serial backend; Team B's
  `WorkerState::inext` access remains in the same functions.
- `syssgi.cc`: the same two functions use `ini.parallel_active` in the
  noncanonical SGI backend.

No other macros reading a moved name were found. No file-scope/static
initializer in another source file reads a moved name; the apparent `tn.cc`
finding was its function-try-block `main`, not static initialization.

## Verification boundary and remaining lifecycle work

The coder may run syntax-only compilation and, after the quick gate supplies
reference objects, focused unit binaries compiled in the factory scratch area.
The factory orchestrator owns every clean build, buffer audit and
byte-identical suite/corpus gate. Test source compilation alone is not reported
as a passing test.

This stage establishes ownership and independent fresh state objects. It does
not by itself certify a complete second in-process calculation: other global
state, per-run worker teardown, error-handler lifetime and the P3.8 second-run
matrix remain downstream work. Numerical operation order, messages, record
enums, dense database layout and `.dbs` serialization are intentionally
unchanged.
