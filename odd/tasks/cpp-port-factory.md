# C++ port through a software factory (milestones M12-M20)

Objective: freeze the C line and port Tochnog to modern procedural C++ (`ProjectDocs/MODERNIZATION-MILESTONES.md` Part 2),
with parallel agent teams orchestrated from this session. Branches: frozen `c-line` (tag at the freeze),
integration `port/integration`, one branch per team unit. Delivery: team branches merge into `port/integration`
after their checks without owner approval; the final merge into master needs the owner and an exhaustive report.
Runner: `scripts/build_safe.sh --clean` (suite + unit tests), `scripts/audit_db_buffers.py`, and the byte-identical
gate against the frozen C outputs (`scripts/output_baseline.sh`).

## Specs

- S1 (L1) "Quiero que aproveches pcc y que despleguemos una software factory con varios pi abiertos. Tú los
  orquestas, y todos pueden ir giteando."
- S2 (L1) "Nos hace falta descomponer el trabajo en unidades lo más independientes posibles, asignar cada unidad a
  un equipo que puedan trabajar en paralelo. Cada equipo debe tener un codificador, un testeador y un builder, al
  menos." Assumption, proposed in L2 and not objected to: builds and suites are serialized machine-wide (one clean
  build at a time, at most 4 tochnog jobs of 4 GB locally, omen through `scripts/remote_run.sh` for corpus runs);
  each team keeps its own builder agent, but every build goes through one lock.
- S3 (L3) "cada equipo va en su rama y mergeamos tras probarlas. Eso va sin autorización hasta el merge final, para
  el que espero un informe exhaustivo de reproducibilidad, calidad de código y deuda técnica."
- S4 (L4, 2026-12-22) "efectivamente C se congela. La publicaremos como opción. A partir de ahí derivamos C++. En
  principio vamos a C++ moderno procedural. Esta no es una estrategia de diseño que bloquee. Cuando avancemos
  podremos ir viendo qué partes podemos encapsular estratégicamente en clases y avanzar en el paradigma POO".
- S5 (L3) "Puedes ir eligiendo en cada caso [los modelos]. [...] Con que me vayas actualizando presupuesto es más
  que suficiente." Every model is on a paid quota except DeepSeek, which bills per token. The orchestrator reports
  the budget used at each checkpoint.
- S6 (L3) "Tienes un forgejo corriendo por si quieres hacer contra él los git (lee su nodo)". Forgejo:
  `https://git.nas.jtorrecillapinero.es` (PCC `toolkit/forgejo/README.md`), HTTPS with a personal access token.
- S7 (invariant, MILESTONES Part 1 rule): every port step keeps the suite and unit tests passing, the buffer audit
  at exit 0, and the suite and corpus outputs byte-identical to the frozen C line. Dense `int_data` / `dbl_data`
  storage, record enum values and the `.dbs` format do not change.

## Tasks

| ID | Specs | Unit | Route | Status | Evidence |
|---|---|---|---|---|---|
| T0 | S4, S7 | M12: remove the unused scaffolding headers on `c-line` | inline | done | `1ec62f2f`; suite 1993 OK / 0 FALLO, 226/226; audit 0; identical on 2181 inputs vs `serC221` |
| T1 | S4, S7 | M13: freeze `c-line` (tag), store the frozen C outputs durably as the port oracle | inline | done | tag `c-freeze-2026-12-22` = `1ec62f2f`; oracle `~/dev/tochnog-factory/oracle/{inputs,out,COMMIT}` |
| T2 | S1, S2, S5 | Factory setup: playbook and rules for agents, worktrees, build lock, launch scripts, Forgejo remote | inline | in progress (Forgejo pending a token) | `odd/factory/`, `scripts/factory/` |
| T3 | S4, S7 | Team A: P1 (vendored headers out of the root, `constexpr` constants) | team | done | merge `452e4dc1`; full gates `team-a-f1` and `integration-w1` PASS (identical on 2181 inputs) |
| T4 | S4, S7 | Team B: P2 (single error path instead of `exit()`) + P4 (`std::thread`) | team | done | merge `67d14d7f`; full gates `team-b-f1` and `integration-w1` PASS |
| T5 | S4 | Team C: M14 Python API design on paper | team | done | merge `0f43086b`; tester C1-C4 PASS |
| T6 | S4 | Team D: M16 documentation translation + ElmerStudio feasibility study (M20 input) | team | done | merge `96758581`; tester D1-D3 PASS (D1 after an orchestrator heading fix); docs only |
| T7a | S4, S7 | Wave 2 team A: P5 + P6 record table out of `database.cc` as static data (`odd/factory/w2-team-a.md`) | team | done | `da4c9fb4` |
| T7b | S4, S7 | Wave 2 team B: P6 output sink (`odd/factory/w2-team-b.md`) | team | done | `49170a4a` |
| T7c | S4, S7 | Wave 2 team C: P7 small enums (`odd/factory/w2-team-c.md`) | team | done | `34238a60` |
| T7d | S4 | Wave 2 team D: P3 plan on paper (`odd/factory/w2-team-d.md`) | team | done | `037348d8` |
| T7e | S4, S7 | Wave 3 (P3 stages 3.0-3.2 + P5 strings in print modules), split in T7e-a..d | team | done | `4ffaab0c` |
| T7e-a | S4, S7 | Wave 3 team A: P3.0 characterization harness (`odd/factory/w3-team-a.md`) | team | done | `a1f4c3f0` |
| T7e-b | S4, S7 | Wave 3 team B: P3.1 run context shell (`odd/factory/w3-team-b.md`) | team | done | `196c6d82` |
| T7e-c | S4, S7 | Wave 3 team C: P3.2 database ownership (`odd/factory/w3-team-c.md`) | team | done | `40953b0f` |
| T7e-d | S4, S7 | Wave 3 team D: P5 strings in `print*.cc` (`odd/factory/w3-team-d.md`) | team | done | `4ffaab0c` |
| T7f | S4, S7 | Wave 4: database in `RunContext`, P3.3a, P3.4, P3.6, P3.7; split in T7f-a..d | team | done | `830b02a1` |
| T7f-a | S4, S7 | Wave 4 team A: database in the context, P3.3a input state (`odd/factory/w4-team-a.md`) | team | done | `aa70dc0e` |
| T7f-b | S4, S7 | Wave 4 team B: P3.6 solver and derived-cache state (`odd/factory/w4-team-b.md`) | team | done | `d92a8c09` |
| T7f-c | S4, S7 | Wave 4 team C: P3.4 serial control and assembly state (`odd/factory/w4-team-c.md`) | team | done | `e81cc38b` |
| T7f-d | S4, S7 | Wave 4 team D: P3.7 print and error-snapshot state (`odd/factory/w4-team-d.md`) | team | done | `310bcbae` |
| T7g | S4, S7 | Wave 5: P3.3b initia switches and dof layout, P3.5 worker scratch, P3.8 lifecycle, P5 in `calcul.cc`/`input.cc` ; split in T7g-a..c, P3.8 in T7h | team | done | `2aac7e1c` | |
| T7g-a | S4, S7 | Wave 5 team A: P3.3b initia globals into `InitState` by a rerunnable compiler-driven codemod (`odd/factory/w5-team-a.md`) | team | done | `2aac7e1c` |
| T7g-b | S4, S7 | Wave 5 team B: P3.5 worker and material scratch, per-run worker pool (`odd/factory/w5-team-b.md`) | team | done | `641c30d6` |
| T7g-c | S4, S7 | Wave 5 team C: P5 strings in `calcul.cc` and `input.cc` (`odd/factory/w5-team-c.md`) | team | done | `6edb9eba` |
| T7h | S4, S7 | Wave 6: P3.8 embedded lifecycle closeout and the second-run matrix, P5 rest; split in T7h-a..c | team | done | `75f9ca28` |
| T7h-a | S4, S7 | Wave 6 team A: P3.8a `tn::run_main` (`tn_run.h`), direct exits through the boundary, teardown order (`odd/factory/w6-team-a.md`) | team | done | `ef4b49cc` |
| T7h-b | S4, S7 | Wave 6 team B: P3.8b second-run acceptance matrix, plan section 5, tests only (`odd/factory/w6-team-b.md`) | team | done | `75f9ca28` |
| T7h-c | S4, S7 | Wave 6 team C: P5 strings in `db_records.cc`, `calcul_force.cc`, `bounda.cc`, `initia.cc`, `database.cc` (`odd/factory/w6-team-c.md`) | team | done | `a8212e5e` |
| T7i | S4, S7 | Wave 7: P3.9 narrow explicit parameters, P5 rest, M16 documentation; split in T7i-a..c | team | done | 48349d0a |
| T7i-a | S4, S7 | Wave 7 team A: P3.9 in `polynom.cc`, `group.cc`, `miscel.cc` (`odd/factory/w7-team-a.md`) | team | done | 2cdbde6b |
| T7i-b | S4, S7 | Wave 7 team B: P5 strings in the remaining modules (`odd/factory/w7-team-b.md`) | team | done | 48349d0a |
| T7i-c | S4, S7 | Wave 7 team C: M16 inventory and translation, README and build check, convergence report (`odd/factory/w7-team-c.md`) | team | done | 633e2406 |
| T8 | S3 | Final report (reproducibility, code quality, technical debt) and owner merge into master | inline | done (master fast-forwarded and pushed with T9 at `2f6b12db`) | `ProjectDocs/report/cpp-port-final-report.md`; oracle regeneration gate `t8-cfreeze-repro` PASS |
| T9 | S4, S7 | Wave 8 small unit: drop the stale `npoint`/`ei_indx` externs, move `disp_primary_reference` and `print_gid_error_db_ready` into `RunContext`, report unit tests as their own gate step | inline | done | `58b9f038`, `432adb05`; gate `w8-small-f1` PASS |
| T10 | S4 | Inline `tn::current_run()` and the active run pointer (benchmark: the port was 7 % slower than C) | inline | done | `7a537c8c`; gate `w8-inline-f1` PASS; benchmark in the report, section 3.5 |

## Budget

| Checkpoint | Runs | Models | Cost |
|---|---|---|---|
| Wave 1 via PCC receipts (until `ff2adc68`) | 10 | Kimi k3.1-pro, GPT-6.x (Codex), DeepSeek flash | USD 0.24 |
| Wave 1 via pi usage (`~/dev/tochnog-factory/budget.tsv`) | 5 | Kimi k3.1-pro (USD 10.26), GPT-6.1-terra (USD 0.21) | USD 10.47 nominal |
| Wave 2 via pi usage | 10 | Kimi k3.1-pro (USD 4.43), GPT via Codex before its limit (USD 1.50), DeepSeek flash (USD 0.05), Qwen4-max / GLM-5.4 on the Alibaba token plan (reported 0) | USD 5.97 nominal |
| Wave 3 via pi usage | 9 | Kimi k3.1-pro / k3 (USD 5.09), Codex gpt-6.1-terra (USD 0.22), Qwen4-max / GLM-5.4 on the Alibaba token plan (reported 0) | USD 5.31 nominal |
| Wave 4 via pi usage | 11 | Kimi k3.1-pro (USD 9.21 nominal, quota plan), DeepSeek v4 pro (USD 3.15, pay per token), Codex gpt-6.1-terra (USD 0.52), Qwen4-max / GLM-5.4 before the Alibaba quota ran out (reported 0) | USD 12.88 nominal |
| Wave 5 via pi and agy usage | 12 | Kimi k3.1-pro (USD 14.06 nominal, quota plan, 52.7M tokens), DeepSeek v4 pro (USD 1.10, pay per token), Codex gpt-6.1-terra (USD 0.41, two rounds stopped early), Gemini 4 Carbon via agy (0.8M tokens, plan quota, booked 0) | USD 15.57 nominal |
| Wave 6 via pi and agy usage | 11 | Kimi k3.1-pro (USD 7.62 nominal), MiniMax-M3 (USD 3.39, plan), DeepSeek v4 pro (USD 0.91, pay per token), Nemotron (free), Gemini via agy (0.3M tokens, no verdict) | USD 11.92 nominal |
| Wave 7 via pi and agy usage | 9 | Kimi k3.1-pro (USD 4.34 nominal), MiniMax-M3 (USD 0.70, plan), DeepSeek v4 pro (USD 0.62, pay per token), Nemotron (free), Gemini via agy (r1 tokens lost) | USD 5.66 nominal |
| Not metered | 4 | MiniMax-M4 via opencode (quota plan, no receipt) | unknown |

## Log

- L1 (2026-12-22) owner: "Este es un trabajo amplio. Quiero que aproveches pcc y que despleguemos una software
  factory con varios pi abiertos. Tú los orquestas, y todos pueden ir giteando. Nos hace falta descomponer el
  trabajo en unidades lo más independientes posibles, asignar cada unidad a un equipo que puedan trabajar en
  paralelo. Cada equipo debe tener un codificador, un testeador y un builder, al menos. ¿ves posible esta
  organización?¿quieres que especifiquemos modelos o agentes a emplear, skills que conviene que instalemos, o algún
  otro punto?"
- L2 (2026-12-22) orchestrator proposal: a shared build service (one clean build at a time), first wave of four
  independent units (A: P1+P4, B: P2, C: M14, D: M16 + ElmerStudio study), wave 2 after integration; coder and
  tester from different model families; a project rule set for agents before any launch.
- L3 (2026-12-22) owner: "tienes configurado tanto GLM como Qwen, además de deepseek 4.1, kimi, minimax y
  nemotron. Puedes ir eligiendo en cada caso. También cuentas con los modelos de openai y gemini. Todos los modelos
  tienen cuota pagada salvo deepseek que va por token pero tiene saldo amplio. Con que me vayas actualizando
  presupuesto es más que suficiente. Efectivamente, cada equipo va en su rama y mergeamos tras probarlas. Eso va sin
  autorización hasta el merge final, para el que espero un informe exhaustivo de reproducibilidad, calidad de código
  y deuda técnica. Los agentes están configurados tanto en opencode como en pi. Abre una pestaña u otra sesión tmux
  si es necesario. Tienes un forgejo corriendo por si quieres hacer contra él los git (lee su nodo)"
- L4 (2026-12-22) owner decision recorded in S4. The C line freezes on branch `c-line` so that master stays
  untouched until the final merge.
- L5 (2026-12-22) Forgejo reachable (`/api/healthz` 200); no token stored on this machine, no repository yet.
  Untracked suite leftovers with mode 000 (428 files in `validation-suite/`, 21 in `.ai/`) break rsync (rc 23);
  scratch copies exclude them by list.
- L6 (2026-12-22) owner: "prueba los modelos antes de lanzarlos, para comprobar que responden y que están bien
  configurados" and "en alibaba debes tener los modelos de deepseek, kimi y openai incluidos". One-line prompt per
  model, no tools. Answer OK: pi `kimi-coding/k3.1-pro`, pi `openai-codex/gpt-5.6-sol`, `gpt-6-astra`,
  `gpt-6.1-terra`, `gpt-6.2-sol`, pi `deepseek/deepseek-flash` (per token), opencode
  `minimax-coding-plan/MiniMax-M4`, opencode `opencode/nemotron-3.5-super-vl-free`. Fail: Alibaba token plan
  (pi `qwen-token-plan`, pi `alibaba-openai`, opencode `alibaba-token-plan`: "Invalid API-key provided", including
  its DeepSeek, Kimi, GLM and Qwen models); Google (402 prepay credits exhausted); Z.ai / Zhipu coding plan
  (insufficient balance); MiniMax API in pi (insufficient balance); OpenAI API (no credits); `openai-codex/gpt-5.5`
  (not supported with a ChatGPT account). New profiles PROFILE-TOCHNOG-FACTORY-PI (pi) and
  PROFILE-TOCHNOG-FACTORY-OC (opencode); PROFILE-TOCHNOG-FACTORY (r1) is unused. Assignment: A coder Kimi k3.1-pro,
  tester GPT-6.2-sol; B coder GPT-6.2-sol, tester Kimi k3.1-pro; C coder GPT-6.1-terra, tester MiniMax-M4;
  D coder MiniMax-M4, tester GPT-6.1-terra; every builder DeepSeek flash.
- L7 (2026-12-22) owner: "cuando termine el oráculo, continúa con el plan. Saca un .md con la auditoría de los
  modelos que no funcionan y voy corrigiéndolos". Model audit in `~/dev/tochnog-factory/MODELS-AUDIT.md` (outside the
  repository: it names local credential files), re-test script `scripts/factory/ping_models.sh`. M12 committed
  (`1ec62f2f`) and frozen as tag `c-freeze-2026-12-22`; the oracle outputs were produced with that binary.
- L8 (2026-12-22) Gate self-test: quick PASS in 142 s on `d5bf055a` (the NAS does not keep file modes: the scripts'
  executable bit is set with `git update-index --chmod=+x`). Wave 1 coders launched in tmux session
  `tochnog-factory` (windows a-coder .. d-coder). PCC defect: its opencode adapter passes `--pure`, which opencode
  2.0.15 rejects ("Unrecognized flag: --pure"), so the team D coder failed at once (exit 1, no detail in the
  receipt). The two opencode roles (C tester, D coder) now run opencode directly from `run_role.sh` and keep the
  JSON event stream as artifact, without a PCC receipt (`1466a264`). Roles are launched with the
  `port/integration` copy of `run_role.sh`.
- L9 (2026-12-22) Two protocol changes. (1) Agents ended their runs while a gate waited for the build lock (Kimi
  coder A, GPT tester A), even when told to wait: the orchestrator now runs every gate outside the agents and writes
  the report path into the team Log; builders are launched only to diagnose a failed gate (`9d722a67`). (2) opencode
  needed `--auto` to write the scratch directory, then the MiniMax coding plan hit its quota ("Token Plan usage limit
  reached", 429, code 2056) during the D coder round 2. The C tester moved to DeepSeek flash and the D coder to Kimi
  k3.1-pro, all on pi through PROFILE-TOCHNOG-FACTORY-PI2. Team B round 1 blocker (exception unwinding flushes
  `ofstream` bytes that `exit()` leaves buffered, e.g. `quad6_interface_vtk_error1` VTK) resolved by the
  orchestrator: `tn::fatal()` keeps calling `exit()` in command-line mode and throws only in an opt-in mode for M19.
- L10 (2026-12-22) Wave 1 integration. Teams C (`0f43086b`), B (`67d14d7f`) and A (`452e4dc1`) merged into
  `port/integration` after their full gates; the combined tree passed the full gate `integration-w1` on `452e4dc1`
  (clean build, suite, unit tests, audit 0, outputs identical to the frozen C oracle on 2181 inputs). Team D (docs)
  is in coder round 6 after a tester FAIL on D1. The PCC 900 s runtime limit cut long roles; roles now run `pi -p
  --mode json` directly with no time limit (`ff2adc68`) and report progress in the team Log; cost per run is summed
  from pi's usage into `~/dev/tochnog-factory/budget.tsv`. A `--timeout` option and an imported-receipt `record`
  command were added to PCC on its branch `feat/execution-timeout-and-record` (owner's decision).
- L11 (2026-12-22) Wave 1 closed. Team D merged (`96758581`, README index conflict with team C resolved by
  listing both design pages under one section); D changed no code or scripts, so `integration-w1` still covers the
  outputs. Costs are nominal list prices computed by pi; Kimi and Codex run on paid quota plans, DeepSeek per token.
  The long Kimi documentation rounds (USD 1.8-4.8 nominal each, mostly cache reads) dominate the spend.
- L12 (2026-12-22) owner: "arranca y ve informándome" (start wave 2). Wave 2 split by edit surface: P3 touches
  almost every file and P5/P6 both rewrite `database.cc`, so wave 2 runs four disjoint-enough units in parallel (A:
  record table out of `database.cc` as static data, P5 names + P6 split; B: P6 console output sink; C: P7 small
  enums; D: P3 plan on paper) and wave 3 implements P3 in the stages D plans, then P5 `std::string` buffers.
  `run_role.sh` takes `TN_FACTORY_WAVE=<n>` (worktrees/branches/team files `w<n>-team-<t>`).
- L13 (2026-12-22) Codex (ChatGPT plan) reached its usage limit for every GPT model ("Codex error: The usage
  limit has been reached") during the wave 2 team B coder round 2, which ended without work. The Alibaba token plan
  works again (qwen4-max, glm-5.4 answer): B coder moves to qwen4-max, A tester / C coder / D tester to glm-5.4.
- L14 (2026-12-22) Editing `run_role.sh` while roles ran broke the running launchers after pi returned (bash reads
  a script as it executes: "EOF inesperado", exit 2), losing the cost row of the wave 2 team A coder (the work
  itself was committed). The launcher body is now one function parsed before it runs, and accounting moved to
  `scripts/factory/account_run.sh`, which also backfills a lost row.
- L15 (2026-12-22) Wave 2 closed. Full gates PASS, byte-identical on 2181 inputs: A `w2-team-a-f1` (`d2fa1a81`),
  B `w2-team-b-f1` (`23f6f55a`), C `w2-team-c-f1`; D is documentation only. Merged into `port/integration`
  (C `34238a60`, D `037348d8`, A `da4c9fb4`, B `49170a4a`; README index conflicts resolved by keeping both entries).
  Integration full gate `integration-w2` on `49170a4a`: PASS, identical on 2181 inputs. Wave 2 spend USD 5.97
  nominal (10 runs); total pi-metered USD 16.44. Next: wave 3 (T7e), waiting for the owner.
- L16 (2026-12-22) Owner: "arranquemos la ola 3". Wave 3 runs four units with disjoint surfaces: A P3.0
  characterization (tests only), B P3.1 run context shell (`run_context.*`, `tn.cc`, `sys*.cc`), C P3.2
  `tn::Database` storage in `database.cc` reached through `tn::current_database()` (wired into the context in wave 4,
  after B and C merge), D P5 strings in `print*.cc`. Later P3 stages are sequential on shared files and go to wave 4.
  Pings: kimi k3.1-pro and k3, qwen4-max, glm-5.4, deepseek flash and Codex gpt-6.1-terra all answer (Codex is back).
  Models: A glm-5.4 / kimi, B Codex / kimi, C kimi / glm-5.4, D qwen4-max / kimi k3; builders DeepSeek flash.
- L17 (2026-12-22) Wave 3 closed. Full gates PASS, byte-identical on 2181 inputs: B `w3-team-b-f1`, C `w3-team-c-f1`
  (tester ASan/UBSan focused run clean, 69 checks), A `w3-team-a-f2` (f1 failed: three characterization tests written
  without running them; coder round 2 fixed the tests, the program was right), D `w3-team-d-f1`. Merged: B `196c6d82`,
  C `40953b0f`, A `a1f4c3f0`, D `4ffaab0c` (README index conflict kept both entries). Integration full gate
  `integration-w3` on `4ffaab0c`: PASS, identical on 2181 inputs. Incident: a hung test of the failed A gate inherited
  the gate's lock fd and blocked the next gates until killed; `gate.sh` now closes fd 9 for every step (`b9aa2adb`).
  Wave 3 spend USD 5.31 nominal (9 runs); total pi-metered USD 21.75. Next: wave 4 (T7f), waiting for the owner.
- L18 (2026-12-22) Owner: "sí, arrancá la ola 4". Also: the Kimi plan (Allegretto) is a quota plan with no marginal
  cost (19.17% of the 7-day and 7.67% of the monthly quota used; monthly reset 2027-01-13), so Kimi USD in the budget
  are nominal; rebalance to DeepSeek if the quota tightens. Wave 4 runs four units on disjoint files with one shared
  pattern (one state struct per unit in its own header, one member line in `RunContext`, access through
  `tn::current_run()`, no static-init bindings, `thread_local` scratch untouched): A database in the context plus
  P3.3a `input.cc`/`range.cc` state, B P3.6 solver and caches, C P3.4 serial control, D P3.7 print state and the GiD
  exit handler guarded by `tn::active_run()`. The `initia.cc` switch/dof globals (consumers in every file), P3.5
  worker scratch, P3.8 and P5 in `calcul.cc`/`input.cc` go to wave 5 (T7g). Coders may now syntax-check their files
  and must not report unrun tests as passing (lesson of wave 3 team A). All six models pinged OK. Models: A Codex /
  kimi, B kimi / glm-5.4, C qwen4-max / kimi, D glm-5.4 / kimi k3; builders DeepSeek flash.
- L19 (2026-12-22) The Alibaba token plan exhausted its monthly quota at 19:05 ("Your token-plan 1-month quota has
  been exhausted. The quota will reset at 12-29 16:00:00 UTC."): the wave 4 C (qwen4-max) and D (glm-5.4) coders
  stopped without committing, and pi still exited 0. Remapped and pinged: C coder DeepSeek v4 pro, D coder Kimi
  k3.1-pro, B and D testers DeepSeek v4 pro. C and D coders relaunched as round 2 on their uncommitted trees.
- L20 (2026-12-22) Wave 4 integration. A `w4-team-a-f1`, C `w4-team-c-f1` and D `w4-team-d-f1` full gates PASS,
  identical on 2181 inputs; merged A `aa70dc0e`, C `e81cc38b`, D `310bcbae` (`run_context.h` member lines resolved by
  keeping every unit's member). The P3.0 in-process tests need the RunScope team A installs, so B, C and D took
  `port/integration` (with A) before their full gates; B f1 failed only on its own test calling `db_initialize`
  without a context (orchestrator seam fix `c707b016`). Audit: moved buffers were invisible to
  `scripts/audit_db_buffers.py` (array_* 1636 -> 1634 on integration); the script now reads the run-state headers and
  local member aliases, which restores exactly the two hidden calls (array_* 1636, ok 3503, unresolved 275; the +2 ok
  / -2 unresolved are team C `post.cc` scalars now resolved), and a scratch probe with both members shrunk reports two
  HITs and exit 1.
- L21 (2026-12-22) Wave 4 closed. B needed three full gates: f1 its own test called `db_initialize` without a
  context (seam fix `c707b016`); f2 six `mesh_rotate_*` suite failures because a `char[PATH_MAX]` moved into
  `SolverState` was aliased through a `char *`, so `sizeof` became 8 and `readlink` truncated the executable path
  (fix `ce64f7d4`; a scan of all wave 4 diffs found no other case; rule added to `odd/factory/RULES.md`, `d8733273`);
  f3 PASS. Merged B `d92a8c09`. Integration gate `integration-w4` failed to build: C and D each declared `auto &st` in
  the same `data.cc` function, a textually clean but semantic merge conflict (fix `830b02a1`, D's alias renamed
  `print_st`; a syntax pass over every source found no other). `integration-w4-2` on `830b02a1`: PASS, 1996 suite
  checks OK, identical on 2181 inputs, audit `array_* 1639, ok 3507, unresolved 274`, no HIT (the +3/+4 over the wave 3
  baseline are calls the audit now resolves through the state headers, all ok). Wave 4 spend USD 12.88 nominal
  (11 runs), of which USD 3.15 real pay-per-token DeepSeek v4 pro; total pi-metered USD 34.63. Next: wave 5 (T7g),
  waiting for the owner.
- L22 (2026-12-22) Owner: "sí, arrancá la ola 5". Kimi after wave 4: 24.97% of the 7-day and 9.99% of the monthly
  quota (wave 4 used about 6 and 2.3 points). The `initia.cc` globals are 179 names with about 8200 uses in 116 files
  (`ndim` about 2700); asked how to move them, the owner chose "Renombre mecánico": one alias
  `auto &ini = tn::current_run().init;` per function, no macro facade. Team A writes a compiler-driven, idempotent
  codemod and keeps hand-written and generated commits apart, so the orchestrator reruns it on `port/integration`
  after merging B and C instead of resolving conflicts. Parallel: A P3.3b (Codex / Kimi), B P3.5 worker scratch and
  per-run pool (Kimi / DeepSeek v4 pro), C P5 strings in `calcul.cc`/`input.cc` (DeepSeek v4 pro / Kimi). P3.8 shares
  `sysposix.cc`, `miscel.cc` and `hypo.c` with B and needs every state moved, so it becomes wave 6 (T7h).
- L23 (2026-12-22) Wave 5 team A: Codex stopped coder rounds 2 and 3 after a few minutes with the codemod unwritten
  (USD 0.33); the coder moved to Kimi k3.1-pro (round 4). Gemini via pi fails (AI Studio prepay exhausted, 402;
  pi 0.71.0 removed the Google subscription login). Owner: the Gemini plan is reachable through the Antigravity
  CLI `agy` ("el CLI de gemini ahora es antigravity"); "sí, integralo y poné Gemini de tester de A".
  `run_role.sh` runs models named `agy/<id>` with `agy -p --output-format json --dangerously-skip-permissions`
  (a status other than SUCCESS fails the run) and `account_run.sh` books agy tokens at USD 0 (plan quota).
  Ping and accounting checked. Team A tester: `agy/gemini-4-carbon-high`. Not yet checked: the plan's terms for
  automated use.
- L24 (2026-12-22) Providers added during wave 5: Gemini through the Antigravity CLI (`agy/<id>` roles, plan quota),
  MiniMax M3 / M3.1-Flash through pi (coding-plan key now in the PCC master and synced to pi), NVIDIA Nemotron 3
  Ultra / 3.5 Super VL / 3.5 Lightning through pi and opencode (free build.nvidia.com API: prototyping, research,
  development and testing only; rate limits unpublished; third-party NVIDIA-hosted models answer 410 end of life).
  Kimi at 32.7% of the 7-day quota mid wave 5 (about 0.2 points per million tokens). Owner, on spreading wave 6 roles
  over these models: "pues venga, así probamos también cuál va mejor". Wave 6 assigns different model pairs per unit
  and records per model: coder rounds to a passing tester verdict, tester findings later confirmed by a gate, gate
  failures the tester missed, tokens and wall time.
- L25 (2026-12-23) Wave 5 closed. C `w5-team-c-f1` PASS, merged `6edb9eba`. B: the tester found that a worker failure
  ran `parallel_sys_unlock` after the worker `RunScope` was unwound (null context abort in `error_path_test` and
  `p3_worker_failure_test`); coder round 2 fixed it, `w5-team-b-f1` PASS, merged `641c30d6`. A: Codex stopped two
  rounds early and the coder moved to Kimi; the codemod dropped the audit to array_* 798 because the length
  evaluator could not read `ini.<name>` (audit fix `041a98f9`, counts back to the baseline, shrink probe HIT);
  Gemini (first non-pi role, via `agy`) found the alias placed before the `active_run()` guard in
  `exit_gid_error_print` and a codemod replay that failed at `tn.cc`; round 5 rebuilt the branch on integration
  with the generated output alone in `e12ffaf6`; `w5-team-a-f1` PASS, tester round 2 PASS, merged `2aac7e1c`.
  Integration gate `integration-w5` on `2aac7e1c`: PASS, 1996 suite checks OK, 226/226 runs, identical on 2181
  inputs, audit at the baseline (array_* 1639, ok 3507, unresolved 274). Wave 5 spend USD 15.57 nominal (12 runs),
  of which USD 1.10 real DeepSeek; total pi-metered USD 50.20. Next: wave 6 (T7h, P3.8), model comparison per L24.
- L26 (2026-12-23) Owner: "dale, arrancá la ola 6". Wave 6 (T7h) split in three units with disjoint surfaces. The
  orchestrator fixes the embedded entry contract first in `tn_run.h` (declaration only, `int tn::run_main(int, char*[])`):
  team A implements it and routes every direct exit (`exit_tn`, `rotate3d.cc`, `print_vt.cc`, `hypo.c`, the GiD
  `on_exit` handler) through it; team B writes the plan section 5 matrix against it (tests only; its gate runs after
  A's merge, production defects come back as `FINDING:` lines routed to A); team C finishes P5 in five files. Model
  pairs for the L24 comparison (all pinged OK): A Kimi k3.1-pro / Gemini 4 carbon-high (agy); B MiniMax M3 /
  DeepSeek v4 pro; C Nemotron 3 Ultra / Kimi k3.1-pro. After the merges the orchestrator also runs the matrix once
  under ASan/UBSan (plan row P3.8: "full byte gate and sanitizers").
- L27 (2026-12-23) `w6-team-a-f1`: suite 1996 OK, 226/226, audit rc=0; compare: 2 differing paths of 2181, the generated
  3D inputs `mesh_rotate_force_error1_rotate3d.dat` and `mesh_rotate_sweep_error1_rotate3d_mesh.dat` of the two
  `control_mesh_rotate` error inputs. Status, stdout, GiD error files and `tn.log` of both cases are identical. The
  frozen C line left them at 0 bytes because `std::exit` skipped the `ofstream` destructor (content under the 4 KiB
  buffer was lost; a larger file would have been cut at a buffer boundary); the C++ line returns through the boundary
  and writes everything generated before the error. Owner: "si únicamente es un problema de salida o de que un flujo
  quede ahora mejor resuelto que antes, a mi me resulta válido". Accepted as a deliberate divergence from the frozen C
  line: `odd/factory/accepted-diffs.txt` lists it, the gate reports it as accepted instead of dropping it.

- L28 (2026-12-23) W6 team A tester: round 1 with Gemini (agy) gave no verdict twice. First run: hung from 08:23 on its
  own background task until a power cut. Second run (09:55): `429 RESOURCE_EXHAUSTED`, individual quota reached, reset in
  about 2h20m. Owner: "pásalo a minimax y así comprobamos qué tal va". The 6-A-TESTER row now uses `minimax/MiniMax-M3`.
  Both partial Gemini patches are saved in `~/dev/tochnog-factory/salvage/`. For L24 metrics: Gemini tester, 0 verdicts
  in 2 attempts.
- L29 (2026-12-23) Wave 6 (T7h) closed. Integration gate `integration-w6` on 75f9ca28: GATE PASS. Build clean; suite
  1996 OK; 226/226 runs; audit rc=0; output identical on 2181 inputs, with the two L27 paths reported as accepted. Unit
  tests: `p3_lifecycle_test` 14 cases, `p3_second_run_test` 181/181. ASan/UBSan clean build of 75f9ca28 plus the whole
  unit suite: 0 sanitizer reports, all pass. The first run failed the two SuperLU memory-budget tests only because ASan
  aborts on a failed `malloc`. With `allocator_may_return_null=1` they pass (now in AGENTS.md).
  Per unit:
  - A: 3 coder rounds (Kimi). 3 tester rounds with MiniMax M3, after 2 Gemini attempts with no verdict (a hang, then a
    quota 429). The testers found F1, F4 (a `sysother` link break no gate builds) and F5; F7 is accepted as a host
    contract. Full gates: f1 FAIL resolved by L27, f2 PASS, f3 PASS.
  - B: 1 coder round (MiniMax M3) and 1 tester round (DeepSeek). The tester found and fixed the harness's run-dependent
    bytes; there was no production finding for A. Full gates: f1 FAIL on that defect (it was caught there, and the
    tester found the same thing independently), f2 PASS.
  - C: 2 coder rounds (Nemotron 3 Ultra) and 2 tester rounds (Kimi). The tester found `%d` with `long` arguments (UB)
    and a missing names test. Full gate f1 PASS.
  Tokens and nominal USD per model:
  - Kimi: 25.4M, 7.62 (quota plan);
  - MiniMax M3: 47.8M, 3.39 (coding plan);
  - DeepSeek: 10.3M, 0.91, the only real spend;
  - Nemotron: 32.4M, 0 (free);
  - Gemini: 0.3M, 0 (plan).
  Next: wave 7 (P3.9, the rest of P5, M16), then T8.
- L30 (2026-12-23) Owner: "vamos con los pendientes. Registra la divergencia, comitea y pushea y lanzamos ola 7".
  - Pendientes done: the DIVERGENCES row ROTATE3D-ERROR-FILES is class A (64, total 263; ed26b4a7);
    `port/integration` is pushed to origin (new remote branch); the PCC skill change is on PCC main as b36b782 and
    pushed. Before the wave, the orchestrator renamed `MILESTONES_MIO.md` to `MODERNIZATION-MILESTONES.md` and updated
    the live references (dddfd90f); the old unit logs keep the old name as history.
  - Wave 7 (T7i) has three units with disjoint surfaces:
    - A: P3.9, at most 8 leaf functions get an explicit narrow reference, plus the 2 P5 sites of `miscel.cc`;
    - B: P5 in the last 8 modules, plus the repository-wide inventory;
    - C: M16, docs only.
  - Models, all pinged OK on 2026-12-23:
    - A: Kimi coder, MiniMax M3 tester;
    - B: Nemotron 3 Ultra coder, DeepSeek tester;
    - C: Gemini (agy) coder, which gets a docs seat after wave 6's tester failures, and Kimi tester.
  - In `.git/worktrees` and `.git/logs/refs/heads`, 117 metadata files of finished branches and worktrees are mode
    000, made on 2026-12-21..23. Their ctime matches the branch merge or finish, so this looks like the NAS or Dropbox
    sync, not the power cut. The cause is not known, so nothing was chmodded. `git fetch` fails on them; `git push`
    works.
- L31 (2026-12-23) Wave 7 closed. Gate `integration-w7` on `48349d0a`: PASS (unit tests pass, audit rc=0, output identical on 2181 inputs, the 2 rotate3d diffs accepted).
  - A (P3.9, merged `2cdbde6b`): Kimi coder 6.8M tokens / 2.02 USD nominal; MiniMax tester 10.0M / 0.70. The tester repaired a test defect (missing run-time length, impossible assertion) with 6 mutations as proof. Residual C223.
  - B (P5 rest, merged `48349d0a`): Nemotron coder 4.7M / 0 (free, 28 NVIDIA 503 retries, cut once by the power cut); DeepSeek tester 6.0M / 0.62 real. The tester fixed a wrong test assertion (argv0 basename) and a `so_linear.cc` `char*` boundary; gate f2 PASS.
  - C (M16, merged `633e2406`): Gemini coder r1 tokens unknown (jsonl lost at the power cut), r2 0.17M then a 429 quota error before its log entry; Kimi tester r1 5.2M / 1.63, r2 2.0M / 0.69.
  - Backlog: C223 (`triangle_area()` context read), C224 (caller data lock host contract, wave 6 F7, M19), C225 (`make asan` overwrites `ASAN_OPTIONS`).
  - Model notes: MiniMax and DeepSeek are reliable testers; Nemotron finishes but is slow under NVIDIA 503s; Gemini gave useful docs work but hit quota twice in one day.
  - Next: T8 final report before the master merge, then M17-M20.
- L32 (2026-12-23) Owner: "pues adelante con T8". Report written to `ProjectDocs/report/cpp-port-final-report.md`. The full gate was rerun on a clean worktree at `c-freeze-2026-12-22` (`t8-cfreeze-repro`): PASS, identical on 2181 inputs with no accepted diffs, so the oracle can be rebuilt from the tag. Merge into master (fast-forward) waits for the owner.
- L33 (2026-12-23) Owner (after T8): "si" (fast-forward master to `1dbace9b`, local only, done). Then: "anota el pendiente para la modernización del parser. Anota también tratar las variables globales. Arma la unidad chica en todo caso". Recorded as BACKLOG C226 (parser) and C227 (remaining global state). T9 is the small unit, written inline on `port/w8-small`: no writer trigger, about 100 lines.
  - T9 gate `w8-small-f1` on `432adb05`: PASS. Suite 1996 OK, 226/226, new `unit` line: 22 programs ran and 0 failed, audit rc=0, identical on 2181 inputs (the 2 rotate3d diffs accepted), 18 warnings (unchanged). Merged into `port/integration`, and master fast-forwarded (local).
- L34 (2026-12-23) Owner: "sí, pushea master y port/integration" (pushed, both at `2f6b12db`). Then: "¿hemos corrido la suite completa? ¿tenemos una medición de si la velocidad ha mejorado o empeorado?¿el tamaño del binario es mayor o menor?", "sí, corre el benchmark", "pues si" (profile) and "sí, implementalo y repetí el benchmark".
  - Benchmark (30 inputs, 3 reps, cores 4-7): C++ at `432adb05` was 7.0 % slower in wall time than C. `gprof` (no `perf` on this machine: `perf_event_paranoid=3`, no sudo) showed `tn::current_run()` as an out-of-line call made 1.4e9 times in `ho_mech1`.
  - T10 inlines it, written inline on `port/w8-inline-run` (no writer trigger, 40 lines). Gate `w8-inline-f1` on `7a537c8c`: PASS. Suite 1996 OK, 226/226, 22 unit programs and 0 failed, audit rc=0, identical on 2181 inputs (2 rotate3d diffs accepted).
  - Rerun benchmark with three binaries: C++ after T10 is 1.1 % slower in wall time than C (it was 7.0 %). The worst input is `nonlocal_name_law1`, at +16 %.
