# C++ port: final report before the master merge (T8)

Date: 2026-12-23. Candidate: `port/integration` @ `48349d0a`, plus the documentation commits after it.
Base: the frozen C line, tag `c-freeze-2026-12-22` = `1ec62f2f`.
Requested by the owner (`odd/tasks/cpp-port-factory.md` S3): "un informe exhaustivo de reproducibilidad, calidad
de código y deuda técnica" before the final merge into master.

## 1. Summary

- Seven waves of agent teams ported Tochnog from the frozen C line to modern procedural C++, from M15 step P1
  through P7 plus P3.0-P3.9. Every merged step passed the byte-identical gate against the frozen C outputs.
- Final gate `integration-w7` on `48349d0a`: clean build, suite 1996 OK / 0 FALLO / 0 SKIP, 226/226 runs,
  22 unit-test programs (6409 checks) passing, buffer audit rc=0, and outputs identical to the C oracle on
  2181 inputs. Two output files differ, and the owner accepted both (section 2.4).
- A second run in the same process now works (`tn::run_main`). The buffers were moved into `std::string` and
  `std::vector`, the error path is one path with no `exit()`, and the threads use `std::thread`.
- The merge into master is a fast-forward: master `e1b99eaa` is an ancestor of `port/integration`.
- Open debt is small and recorded (section 4). None of it blocks the merge.

## 2. Reproducibility

### 2.1 The oracle

- The oracle holds the outputs of the frozen C line, `c-freeze-2026-12-22` (`1ec62f2f`), on 2181 inputs: the
  suite inputs and the corpus. It lives in `~/dev/tochnog-factory/oracle/` (`inputs/`, `out/`, `COMMIT`).
- It is outside the repository, because the corpus includes private material. It can be regenerated from the
  tag with `scripts/output_baseline.sh run`.
- Regeneration check (T8): the full gate was rerun on a clean worktree at the tag (`t8-cfreeze-repro`).
  Result: PASS, identical on 2181 inputs (section 2.5).

### 2.2 The gate

- Script: `scripts/factory/gate.sh <label> quick|full`. It builds the committed state (`git archive HEAD`),
  never the working tree, so every report names the exact commit it checked.
- `full` runs these steps in order: a clean build (`scripts/build_safe.sh`) with the suite and the unit tests,
  then `scripts/audit_db_buffers.py`, then `output_baseline.sh run` on the oracle inputs, then
  `output_baseline.sh compare` against the oracle outputs.
- Builds are serialized machine-wide by a `flock` on `build.lock`. Runs keep the AGENTS.md caps: `ulimit -v 4000000`,
  at most 4 jobs, and `LC_ALL=C`.
- Reports are written to `~/dev/tochnog-factory/reports/<label>.txt`. The last line of each report is
  `GATE PASS` or `GATE FAIL: <step>`.

### 2.3 Gate history

- 65 reports before T8: 54 PASS, 10 FAIL, and 1 (`w7-team-a-f2`) cut off by a power cut and rerun as `w7-team-a-f3`.
- The failures by step:
  - `build`: 8 times. 6 were unit-test failures in a team's full gate (`w3-team-a-f1`, `w4-team-b-f1`,
    `w4-team-b-f2`, `w6-team-b-f1`, `w7-team-a-f1`, `w7-team-b-f1`), each one fixed in the next tester or coder
    round. 1 was a compile error in a quick gate (`w2-team-b-q1`, `time.cc`).
  - The other `build` failure is the only one that reached the integration branch. `integration-w4` failed to
    compile because two merged units each declared `auto &st` in the same function. It was fixed in
    `integration-w4-2` (`830b02a1`, PASS) before the next wave started.
  - `audit`: once (`team-a-q1`).
  - `byte-identical compare`: once (`w6-team-a-f1`). That case was the rotate3d error files, which the owner
    then accepted.
- No unit was merged on a failing gate. Every merge cites a passing full gate in its unit log
  (`odd/factory/w*-team-*.md`).
- Sanitizers (wave 6 close, `75f9ca28`): a clean ASan/UBSan build ran the whole unit suite with no sanitizer
  report. It needed `allocator_may_return_null=1`, which is now in AGENTS.md.

### 2.4 Accepted output differences

- Listed in `odd/factory/accepted-diffs.txt` and in DIVERGENCES class A as `ROTATE3D-ERROR-FILES`.
- `mesh_rotate_force_error1_rotate3d.dat` and `mesh_rotate_sweep_error1_rotate3d_mesh.dat`: C left both at
  0 bytes, because `std::exit` dropped the unflushed `ofstream`. C++ writes 190 and 3976 bytes.
- Owner decision L27: "si únicamente es un problema de salida o de que un flujo quede ahora mejor resuelto que
  antes, a mi me resulta válido".
- No numerical result differs anywhere.

### 2.5 Oracle regeneration from the tag

- Gate `t8-cfreeze-repro` (2026-12-23 17:19-17:34): a full gate on a clean detached worktree at
  `c-freeze-2026-12-22` (`1ec62f2f`).
- Result: PASS. Suite 1993 OK / 0 FALLO / 0 SKIP, 226/226 runs, audit rc=0, and outputs identical to the stored
  oracle on 2181 inputs.
- The tag has no `accepted-diffs.txt`, so this comparison was strict, with no accepted differences.
- Conclusion: the oracle can be rebuilt bit for bit from the tag. The C build and its runs are deterministic on
  this machine.

### 2.6 Process reproducibility

- Every unit has its spec, its model assignments, its verdicts and its gate labels in `odd/factory/`. The
  decisions are logged in `odd/tasks/cpp-port-factory.md` (L1-L31).
- Model routing is in `scripts/factory/run_role.sh`, and token accounting in `~/dev/tochnog-factory/budget.tsv`.
- Two power cuts on 2026-12-23 were recovered without lost commits. Work that was not committed was saved to
  `~/dev/tochnog-factory/salvage/` before each relaunch.
- Known environment hazard: on the NAS, the git metadata of finished worktrees turns mode 000, and `git fetch`
  and `git worktree add` then fail. Check with `find .git ! -perm -u=r`; repair with `chmod u+rw`.

## 3. Code quality

### 3.1 Size of the change since the freeze

- 335 commits, 31 of them merges.
- 254 files: +38758 / −22533.
- Source (`*.cc`, `*.h`): 166 files, +26461 / −18768. Tests: 23 files, +6014. Docs and odd: 71 files, +10669 / −3692.

### 3.2 What changed, by step

| Step | Content | Evidence |
|---|---|---|
| P1 | Vendored SuperLU headers moved to `third_party/superlu/`; `time.h` became `tn_time.h`; `constexpr` constants | `452e4dc1` |
| P2 | One error path (`tn_error.h`) instead of `exit()` / `exit_tn_on_error`; messages and exit codes unchanged | `67d14d7f` |
| P4 | `std::thread` / `std::mutex`; the `pthread.h` shim was removed | `67d14d7f` |
| P5 | Text building in `std::string` (`tn_format.h`, `tn::capped`, `tn::format`); printf-style number formatting kept | waves 2-7 |
| P6 | Record table out of `database.cc` as static data (`db_records.cc`); one output sink (`tn_output.cc`) | `da4c9fb4`, `49170a4a` |
| P7 | Small enum blocks as `enum class`; record enums stay plain integers | `34238a60` |
| P3.0-P3.2 | Characterization harness, `tn::RunContext` shell, database ownership | `4ffaab0c` |
| P3.3-P3.7 | Input, init, dof layout, serial, solver, worker and print state moved into the context (`*_state.h`) | `830b02a1`, `2aac7e1c` |
| P3.8 | Embedded entry `tn::run_main` (`tn_run.h`), teardown order, second-run matrix (181 cases) | `75f9ca28` |
| P3.9 | Narrow explicit parameters in `polynom.cc`, `group.cc`, `miscel.cc` | `2cdbde6b` |
| M14, M16 | Python API design on paper; documentation in English, README and build pages checked against the scripts | `0f43086b`, `633e2406` |

### 3.3 Measured indicators (freeze → now)

| Indicator | `c-freeze-2026-12-22` | `port/integration` |
|---|---|---|
| `extern` globals in `tochnog.h` | 42 | 12 at T8; 9 after T9, all `thread_local` scratch |
| `strcpy` / `strcat` / `sprintf` calls in `*.cc` | 2352 | 48 (25 in production, 23 in tests) |
| `exit(` calls in `*.cc` | 305 | 0 (one match is a comment) |
| `goto` | 43 | 43 (untouched by design: "no repository-wide sweeps") |
| Unit-test programs | 3 | 22 (6409 checks) |
| f2c symbols in the binary | 0 | 0 |

The counts come from `git grep` over `*.cc` and `tochnog.h` at each ref.

### 3.4 Compiler warnings

- The last clean build of the merged code (gate `w7-team-b-f2`, `82e8b16e`) had 18 warnings: unused variables,
  set-but-unused variables, and 3 `-Wmaybe-uninitialized` on `tcohesion`. They are in `macro.cc` (5),
  `geometry_moving.cc`, `so.cc` and `print_beam_force_moment.cc` (2 each), and `data.cc`, `interface.cc` and
  `project.cc` (1 each). That tree has the same source as `48349d0a`.
- The warning count at the freeze was not measured, so this report does not claim the port added or removed any.

### 3.5 Speed and binary size (added after T8)

- Measured on 2026-12-23 against the C freeze binary. Thirty distinct inputs, each taking 4 to 70 s of CPU, were
  run 3 times per binary, one run at a time, alternating the binary order, pinned to the same 4 cores, each from a
  fresh copy of its input directory. The five inputs above 70 s were left out to keep the run short.
- The port as merged at T8/T9 was 7.0 % slower in wall time than C (geometric mean), 8.3 % in CPU time, and
  2.5 % higher in peak memory. 24 of 30 inputs were slower, up to 28 %.
- `gprof` located the cause: `tn::current_run()` was an out-of-line call (1.4 billion calls in `ho_mech1`), where C
  read a global directly. T10 (`7a537c8c`) inlined it and its `thread_local` pointer in `run_context.h`.
- After T10 the port is 1.1 % slower than C in wall time and 2.3 % slower in CPU time (sums over the 30 inputs:
  168 s for C, 169 s for C++). 13 inputs are still more than 2 % slower and 6 are more than 2 % faster. The worst
  is `nonlocal_name_law1`, at +16 % (it was +28 %). The remaining gap is not profiled.
- Binary size (`size`), C freeze against C++: the file grows from 3.30 to 3.40 MB and `text` by 2.8 %. `bss`
  falls from 1.94 MB to 0.40 MB, because the global arrays moved into `RunContext` and are now allocated per run.

### 3.6 Review

- Every unit had a coder and an independent tester on a different model. The tester read the diff against the
  unit spec, wrote or repaired tests, and gave a verdict per criterion.
- The orchestrator spot-checked each tester fix before the gate.

## 4. Technical debt

### 4.1 Recorded open items

| Id | Item | Severity / effort | Where |
|---|---|---|---|
| C223 | `element_volume_set()` 2D area reads the context through `triangle_area()` (`math.cc`) | LOW / cheap | BACKLOG |
| C224 | Caller data lock host contract in embedded runs (wave 6 F7); decide in M19 | LOW / medium | BACKLOG |
| C225 | `make asan` overwrites the caller's `ASAN_OPTIONS` (`makefile:261-266`) | LOW / cheap | BACKLOG |
| P3 rest | 9 `thread_local` `extern` scratch globals left in `tochnog.h` after T9 (C227); three function-static warning flags in `so.cc` (`p3_database_plan.md`) | LOW / medium | plan |
| P5 rest | 25 production `str*` calls, kept on purpose: parser tokens, stack shifts, name-table writes (`string_building.md` inventory) | LOW / cheap each | inventory |
| Warnings | 18 compiler warnings (section 3.4) | LOW / cheap | this report |
| `goto` | 43 `goto`, left for the steps that touch their code | LOW | M15 rule |

### 4.2 Not done yet in the milestone plan

- T2 Forgejo remote: still pending a token (`odd/tasks/cpp-port-factory.md` T2).
- M15 "later, not blocking": strategic encapsulation in classes, case by case.
- M17 public repository (licence, history scan, what stays private).
- M18 email to the original developers.
- M19 Python interface (implementation of M14). C224 belongs here.
- M20 graphical front end.

### 4.3 Process debt

- Gemini through `agy` ran out of quota twice in one day, and one run lost its token record at a power cut. The
  wave 7 C coder cost is unknown.
- The NAS mode-000 metadata issue (section 2.6) has no root cause yet.

## 5. Budget

| Wave | Nominal USD | Real pay-per-token USD |
|---|---|---|
| 1 | 10.47 (+0.24 PCC receipts) | included |
| 2 | 5.97 | 0.05 |
| 3 | 5.31 | 0 |
| 4 | 12.88 | 3.15 |
| 5 | 15.57 | 1.10 |
| 6 | 11.92 | 0.91 |
| 7 | 5.66 | 0.62 |
| Total | about 68 | about 6 (DeepSeek) |

"Nominal" is the list price reported by pi. Most runs were on quota plans (Kimi, MiniMax, Alibaba, Gemini)
with no marginal cost. Nemotron was free. MiniMax runs through opencode in wave 1 are not metered.

## 6. Merge recommendation

- Merge `port/integration` into master as a fast-forward. Keep `c-freeze-2026-12-22` as the C line published
  as an option (S4).
- Before or right after the merge: push `port/integration` and master (owner decision), then start M17.
- Risk of the merge: low. It changes no data format: record enum values, dense storage and the `.dbs` format are
  unchanged (S7). Every output is identical to the C line except the two accepted error files.
