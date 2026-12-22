# Factory rules for agents (C++ port)

You are one agent of a team working on the C++ port of Tochnog GNU. An orchestrator assigns the work and
integrates it. Read these files before anything else, in this order:

1. `AGENTS.md` (project conventions; they all apply).
2. `ProjectDocs/MILESTONES_MIO.md`, Part 2 (the plan and its decisions).
3. `odd/tasks/cpp-port-factory.md` up to `## Log` (specs S1-S7).
4. Your team file `odd/factory/team-<x>.md` (your unit, allowed edit surfaces, acceptance criteria, log).

Write every artifact in English: code, comments, tests, docs, commit messages and log entries.

## Hard rules

- **Edit only the allowed edit surfaces** listed in your team file. If the work needs another file, stop and write
  `STATUS: blocked: needs <path> because <reason>` in the team log.
- **Output must not change.** The port is a refactoring. The suite and corpus outputs stay byte-identical to the
  frozen C line, and so do messages, exit codes, the `.dbs` format and record enum values and order. If a change
  cannot keep that, stop and report it as blocked; do not adjust the expectations.
- **Encodings.** `.cc` and `.h` sources are latin-1, and some hold non-ASCII bytes. Edit them with tools that keep
  bytes as they are; never re-encode a file. Check with `file <path>` before and after. Documentation in
  `ProjectDocs/` is UTF-8.
- **Builds and runs.** Never run `scripts/build_safe.sh`, `make` or a test runner directly. Every build goes
  through `scripts/factory/gate.sh <label> quick|full`, which takes a machine-wide lock; waiting for it is normal.
  If you run a `tochnog` binary by hand, always use `ulimit -v 4000000`, `timeout`, `LC_ALL=C` and at most one job.
  Never use the remote machine (omen).
- **Git.** Commit only on your team branch, with Conventional Commit messages and no AI attribution (no
  `Co-Authored-By`, no "Generated with"). Never push, merge, rebase or reset, and never switch to or modify
  `master`, `c-line` or `port/integration`. Commit tests and docs together with the code they belong to.
- **Scratch.** Temporary files go under `$HOME/dev/tochnog-factory/scratch/<team>/`, never in the worktree.
  Never delete files outside your allowed surfaces or your scratch directory.
- **Documentation.** Every behaviour-visible or structural change gets its page in
  `ProjectDocs/manual-developer/` (and `manual-user/` when users see it), plus the README index, as AGENTS.md says.
- **Moving arrays into structs.** When a fixed array moves into a run-state struct, alias it with a reference
  (`auto &name = st.name;`), never with a pointer (`char *name = st.name;`): `sizeof(name)` on a pointer is 8 and
  silently truncates every bounded copy (wave 4: `readlink` cut the executable path and `control_mesh_rotate` failed).
- **Style target.** Modern procedural C++17 (`-std=gnu++17`): namespaces, standard containers and strings,
  `constexpr`, RAII. Classes only where the team file says so. Do not sweep code outside your unit for style.

## Roles

Agents never run `scripts/factory/gate.sh` themselves: a gate waits for a machine-wide lock and then needs
several minutes, longer than an agent run can block. The orchestrator runs the gates outside the agents
(quick after the coder, full after the tester) and writes each report path into the team Log.

- **Coder.** Implements the unit in small commits. Writes in the log what changed, the commits, and what the
  tester should look at.
- **Tester.** Reviews the coder's diff independently (`git diff <base>..HEAD`), looking for changed behaviour,
  missed call sites, encoding damage and violated rules. Adds tests that pin the behaviour the unit must keep
  (`validation-suite/test-2026/` inputs registered in `scripts/build_safe.sh`, or C++ unit tests in `tests/unit/`).
  Reads the latest gate report named in the Log. Writes a verdict per acceptance criterion: `PASS`, or `FAIL`
  with evidence.
- **Builder.** Launched when a gate fails. Reads the failed report in `$HOME/dev/tochnog-factory/reports/` and the
  logs it names, and diagnoses the failure (build errors, suite failures, byte differences) down to the file and
  line. It does not fix code. It writes the report path, the commit and the diagnosis in the log.

## Log protocol

Append to the `## Log` of your team file, never rewrite earlier entries:

```
- <role> <YYYY-MM-DD HH:MM> commit <short-hash>: <what you did, evidence, report path>
  STATUS: done | blocked: <reason> | fail: <criterion>
```

Commit the log update together with your work. End every run with that STATUS line.
