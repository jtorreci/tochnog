# C209: containers, typed database access and small templates (maintainability), CLOSED 2026-12-22

Objective: replace fixed caller buffers and twin int/double code with typed, dynamically sized access where it brings
readability, scalability or efficiency, without changing any result (BACKLOG C209). Branch `feat/c209-modernization`.
Delivery: ask-on-risk, chain strategy stacked-to-main (owner L8): each slice is merged into master on its own. Runner: `scripts/build_safe.sh` (suite) plus a byte-identical
baseline of the suite and corpus outputs (T1); `scripts/audit_db_buffers.py` must exit 0.

## Specs

- S1 (L1) "habría que ver si hay otros sitios en el código donde std::vector, std::map, ... pueden aportar ventajas en
  legibilidad, escalabilidad, eficiencia..." Map done 2026-12-20 (Log L4); the plan F0-F5 below was accepted by the
  owner (L3: "¿Montamos el documento?").
- S2 (L1) "También me interesaría saber si podríamos tener ventaja en el uso de plantillas (por ejemplo, db, pri, ...)".
  Templates or plain overloads only where the same code runs on two types: typed `db` access, `get_new`, `array_set` /
  `array_move`, the vector and matrix bodies of `pri`. Not for shape functions, material laws or the `database.cc`
  tables (functions, switches or data tables there).
- S3 (L3) "los 300 pares de post_calcul, si pueden tener asignación dinámica y no cambian el comportamiento, podemos
  adaptarlos sin problema". The `post_calcul` buffers (`MCALCUL`, `MCALCUL_PAIRS`) become dynamically sized; the
  behaviour does not change. Assumption: the 300-pair limit stays as an input check with its current error message
  (C138, = Professional); removing it would change behaviour and needs a separate owner decision.
- S4 (invariant of every phase, from S3 "no cambian el comportamiento" and the C209 backlog entry "keep dense nodal
  storage"): output byte-identical to the T1 baseline for the suite and the corpus; dense `dbl_data` / `int_data`
  storage, record enums and the `.dbs` format unchanged; `[MDIM]` / `[MSTRAIN]` / `[MNOL]` stack arrays in hot
  kernels stay.
- S5 (plan, accepted L3) Phases:
  - F0: pin the C++ standard (`-std=gnu++17`, today only the g++ 14 default) and record the byte-identical baseline.
  - F1: typed layer over `db()`: `db_get` / `db_put` overloads for `long int` and `double` that check `db_type` at run
    time, and `db_get_vec` returning `std::vector` (including C129 long records); migrate callers module by module;
    `db()` stays for generic code.
  - F2: dynamic buffers behind the compile-time limits users hit (`MCALCUL`, `DATA_ITEM_SIZE` buffers, `MCALCUL_ITEM`,
    `MTENDON`, `MRANGE`, `MSTRING`, `SAFETY_SLIP_MPOINT`). Raising or removing a limit itself (accepting larger input)
    is a behaviour change: one owner decision per limit.
  - F3: hot paths, measured before / after: a dependency index built once for `get_group_data`; per-element
    `new` / `delete` in `interface_element` and `materi.cc` replaced by stack arrays or per-thread reused vectors.
  - F4: RAII (`std::vector`) for long-lived work arrays (`elem.cc`, `nonloc.cc`, `so*.cc`); `get_new<T>`; one
    `array_set` / `array_move` template; `pri` vector / matrix bodies merged with byte-identical output (integer
    variants print `db_name` for negative values; only `pri(const char*)` filters Error / Warning).
  - F5: hash lookup for `db_number` / `db_calcul_name_code`; optionally a static table or X-macro for the
    `db_initialize` name / type / length tables (owner decision).
- S6 (L12) T5 scope: "si, MCALCUL y MRANGE, documentá los descartes, pero no los descartamos del todo. Me gustaría
  hacer un análisis más profundo de porqué no cambiamos estos límites, para intentar no tener mezcla de estilos en el
  código, salvo que sea mejor". T5 makes the `MCALCUL` generic buffers and the `MRANGE` range buffers dynamic (limits
  and messages unchanged). `DATA_ITEM_SIZE` caller buffers, `MTENDON`, `SAFETY_SLIP_MPOINT`, `MSTRING` and
  `MCALCUL_ITEM` are deferred, not discarded: T12 analyses them for one consistent style.
- S7 (L15) owner adopts the T12 rule ("si, adelante"): one buffer rule per case (`ProjectDocs/manual-developer/
  buffer_style.md`); `DATA_ITEM_SIZE` stays as storage stride, `MTENDON` / `MCALCUL_ITEM` stay, `SAFETY_SLIP_MPOINT`
  cap unchanged; tasks T13 (cold code) and T14 (`MSTRING`), output byte-identical.

## Tasks

| ID | S# | Phase | Route | Status | Commit / evidence |
|---|---|---|---|---|---|
| T1 | S4, S5 | F0: `-std=gnu++17` in the build scripts; baseline script that stores the suite and corpus outputs and compares byte by byte | inline | done | `d9f4dbe` (L5) |
| T2 | S2, S5 | F1: `db_get` / `db_put` / `db_get_check` overloads and `db_get_vec`; typed C129 long-record store; developer manual `db_buffer_contract.md` | inline | done | `1925c3d`, fix `d3417b4` (L6, L7) |
| T3 | S3, S5 | F1+F2: migrate `post_calcul` (`calcul.cc`, `post.cc`, `print_*`, `initia.cc` `post_calcul_names`) to the typed layer and dynamic buffers; 300-pair check kept | inline | done | RED/GREEN L9, commit below |
| T4 | S5 | F1: migrate the remaining modules to the typed layer | inline | done, verified | `563001f` `3e5b689` `ab246e7` `a9cbd40` `6801f86` `20246bd` `a7c44de` `4667c27` |
| T5 | S5, S6 | F2: dynamic `MCALCUL` generic buffers and `MRANGE` range buffers; limits and messages unchanged | inline | done | see L13 |
| T6 | S5 | F3: `get_group_data` step values frozen per assembly (measured: an index would not pay off), timing before / after | inline | done | 42f8d9a |
| T15 | S5 | F3: `print_gid_6` mesh loop (types x groups x elements) sorted in one pass, measured | inline | done | 28781e4 |
| T7 | S5 | F3: per-element allocations in `interface_element`, `materi.cc`, `group.cc` | inline | discarded (measured < 1 %, L19) | |
| T8 | S2, S5 | F4: `get_new<T>`, `array_set` / `array_move` templates, RAII work arrays | inline (T8a), delegated writer (T8b, context backstop) | done, verified | `775b8d7`, `b2620ad` |
| T9 | S2, S5 | F4: `pri` vector / matrix bodies merged, byte-identical | inline | done | see L20 |
| T10 | S5 | F5: hash lookup in `db_number` / `db_calcul_name_code` | inline | done (`db_number` only) | see L21 |
| T11 | S5 | F5: `db_initialize` tables as a static table or X-macro (only on owner decision) | inline | discarded (L22) | |
| T12 | S6 | Analysis (read-only): why `DATA_ITEM_SIZE` caller buffers, `MTENDON`, `SAFETY_SLIP_MPOINT`, `MSTRING`, `MCALCUL_ITEM` stay fixed; style consistency against dynamic buffers; recommendation per limit for the owner | delegated explorer (mapping trigger: ~650 uses in 67 files) | done, rule adopted (L15) | `buffer_style.md` |
| T13 | S6, S7 | Apply the `buffer_style.md` rule in cold code: exact-size arrays / scalars for short fixed records, `db_get_vec` for variable records (input, setup, mesh, print, once per step); hot buffers untouched | delegated writer | done | `9e7293e`, `bfcc9f1`, see L17 |
| T14 | S6, S7 | `MSTRING` define strings: per-define growing storage instead of 200 x 800 start-up allocations; `mstring` limit and messages kept | inline | done | see L16 |

Route evidence: no writer trigger (units are sequential, each depends on T2); an independent verifier for any task
whose Risk line names item 6 (no test would catch a regression) or item 4 (thread-pool loops in T6 / T7).
Forecast: well above 400 authored changed lines in total (T4 alone touches ~2580 `db()` calls); the chain strategy is
asked before the first commit that crosses the budget.

## Slices (stacked-to-main)

| Slice | Tasks | Commits | Changed lines | Status |
|---|---|---|---|---|
| 1 | T1 | `d9f4dbe` | 453 | merged `3c10ad4` |
| 2 | T2 | `1925c3d`, `d3417b4` | 414 | merged `a9a14ab` |
| 3 | T3 | `613ca53` | about 650 (size exception: names and records change together in `calculate()`) | verified, no blockers; awaiting approval |
| 4 | T4 | `563001f`..`4667c27` | mechanical, about 8200 (size exception: one mechanical rewrite per module group, reviewed by group commit) | verified, no blockers; awaiting approval |

## Log

- L1 (2026-12-20, owner) "vamos a planificar tranquilamente C209, pero para hacerlo bien, habría que ver si hay otros
  sitios en el código donde std::vector, std::map, ... pueden aportar ventajas en legibilidad, escalabilidad,
  eficiencia... También me interesaría saber si podríamos tener ventaja en el uso de plantillas (por ejemplo, db,
  pri, ...)"
- L2 (2026-12-20, owner) "utiliza graphiphy si aún no está hecho el grafo". The September graph was stale; rebuilt
  with `graphify update . --force` (code only, AST, no LLM): 9849 nodes, 19405 edges, 890 communities. Most
  connected: `db()` 444, `db_active_index()` 352, `db_max_index()` 243, `pri()` 242, `array_set()` 206.
- L3 (2026-12-20, owner) "los 300 pares de post_calcul, si pueden tener asignación dinámica y no cambian el
  comportamiento, podemos adaptarlos sin problema. ¿Montamos el documento?"
- L4 (2026-12-20) Map (two read-only explorers, spot-checked):
  - `db()` (`database.cc:10749`) selects the int or double buffer from `db_type` at run time; callers pass `idum` /
    `ddum` dummies; ~2580 calls (GET ~1036, GET_IF_EXISTS ~923, PUT ~598, GET_AND_CHECK ~22); GET copies `db_len`
    values with no capacity check and refuses C129 long records (`db_dbl` returns them).
  - The C129 long-record store copies from `dval` whatever the type; both `variable_length` items (`BOUNDA_TIME`,
    `ELEMENT_INTPNT_H`) are double (checked, `database.cc:335/340/342/7228`), so it is a hazard, not a live bug.
  - `get_group_data` (`group.cc:629`) scans every `DEPENDENCY_ITEM` record and does three `db()` GETs per call, called
    per integration point from `plasti.cc`; `interface_element` does ~20 `new` / `delete` pairs per element inside
    the thread-pool loop; `db_number` is a linear `strcmp` over ~2000 names (parse time).
  - The build sets no `-std` flag (`scripts/build_safe.sh:205`, g++ 14 default C++17). `raii_resources.h`,
    `templates_modernization.h`, `concurrency_modernization.h` are not included by any production file.
- L5 (2026-12-21) T1 done. `scripts/build_safe.sh` builds C++ with `g++ -std=gnu++17` (COMPILER_CPP only, the C
  sources stay with gcc). Clean build: binary byte-identical to the master binary (`cmp`, 3270328 bytes, sha256
  f374e418...), as expected (gnu++17 is the g++ 14 default). New `scripts/output_baseline.sh` (run / compare /
  snapshot / normalize), developer page `output_baseline.md`. Measured run-dependence on 2181 inputs (suite +
  sfnet): clock records in `.dbs` (`time_at_start`, `time_calculation`), `.frd` date / time, gzip headers
  (normalized); untracked leftovers in the suite dirs that the NAS copy once missed (frozen snapshot with hash);
  with all processors, interleaved thread messages in 10 stdouts and a round-off parallel sum in
  `post_materi_inertia_summed1` (pre-existing). Gate for C209: `TN_BASELINE_PROCESSORS=1` with a frozen snapshot:
  old vs new binary identical on 2181 inputs, except the always-skipped stdout of `pool_nested_exit_error1`
  (its own `options_processors 4`, exit race in a pool worker). About 12 min per run with one thread.
- L6 (2026-12-21) T2 done. `tochnog.h` / `database.cc`: `db_get`, `db_get_if_exists`, `db_get_check`, `db_put`
  (overloads `long int` / `double`) and `db_get_vec<T>`, `db_get_vec_if_exists<T>` (explicit specializations),
  run-time value-type check (`Program error: wrong value type in a database access of <item>`). `db()` PUT of a
  long record (C129) stops for an integer item (unreachable today). New C++ unit-test harness: `tests/unit/*.cc`
  linked with the build objects except `tn.o` (`scripts/unit_tests.sh`), run by `build_safe.sh` after the build
  (`TN_SKIP_UNIT=1` skips). RED: `db_api_test` against the T1 objects fails to link (9 undefined API functions).
  GREEN: 16 / 16 (values = `db()`, long record whole, absent records, every stop in a child: exit 1 and message).
  Baseline gate: one thread, snapshot `snap1`: identical on 2181 inputs (after adding `tochnog_version`, the
  build date, to the normalized `.dbs` records, and normalizing already unzipped `.gz` content).
  `audit_db_buffers.py` exit 0.
- L7 (2026-12-21) Independent verifier of `1925c3d` (risk item 5: CI calls `build_safe.sh`): claims 1, 2
  confirmed; blocker: `scripts/unit_tests.sh` committed as mode 100644 (the NAS has `core.fileMode=false`), so a
  fresh clone (CI) stops with "Permission denied" at the new step. Fixed: mode 100755 for `unit_tests.sh` and
  `output_baseline.sh`, `build_safe.sh` calls `bash scripts/unit_tests.sh`, the work dir is removed by a trap.
  Recheck with the runner at mode 644: 16 / 16, build exit 0. With the bit set the verifier passed default,
  ASan + UBSan (`TN_MEMLIMIT_KB=unlimited`, non-default `TN_BIN`), `TN_SOLVERS=minimal`, `TN_CHECK_ONLY=1`
  (step not run), `TN_SKIP_UNIT=1`, failing and non-compiling tests. Advisories kept: a sanitizer build without
  `TN_MEMLIMIT_KB=unlimited` now fails at the unit step (documented misuse); the runner links every `*.o` of the
  root (today only `sysposix.o` beyond the binary's list).
- L8 (2026-12-21, owner) "encadenados hacia master". Slices: slice 1 = T1 (453 changed lines: the baseline
  script is one cohesive tool, 266 of them, plus its page and this document; no cohesive split under 400),
  slice 2 = T2 (414, API + unit-test harness + their docs, also not splittable without separating tests from
  the code they test). Both slightly over the 400 budget: size exception noted, not split further. This repo
  merges branches locally (no GitHub pull requests): each slice is a `--no-ff` merge into master after owner
  approval; later tasks start from master after the previous slice is merged.
- L9 (2026-12-21) T3 done on `feat/c209-t3-post-calcul` (from master `a9a14ab`). Names: `post_calcul_names`
  arrays -> `initia.cc` vectors behind `post_calcul_name()`, `post_calcul_name_without_extension()`,
  `post_calcul_name_set()`, `post_calcul_names_clear()` (never named / out of range reads "", never shrink, as the
  arrays). `calculate()`: 20 registration blocks -> one helper `calcul_add_item`; `POST_CALCUL*` and
  `*_DOF_CALCUL` records through `db_get_vec*` / `db_put`, no `MCALCUL` stack buffer left (also in the thread
  loop `parallel_calcul_node`). Readers in 13 print files, `top.cc`, `post.cc` (`post_node_result` vector sized
  by the summed record, filled under the existing lock). Kept: 300-pair input check and message, record
  `data_length`s, `MCALCUL` caps of `print_node` / `print_dx` / `miscel` slot search. Generic any-record buffers
  (`data.cc`, `error.cc`, `print_da`, `print_hi`, `print_el`, `repeat.cc`, `print_node` `dval`, `post_integrate`)
  left for T5. RED: `tests/unit/post_calcul_names_test.cc` does not build against the T2 objects
  (`post_calcul_names_clear` not declared). GREEN: 8 / 8, `db_api_test` 16 / 16. Clean build exit 0, audit exit 0.
  Baseline gate: one thread, snapshot `snap1`: identical on 2181 inputs. Risk item 4 (thread loops
  `parallel_calcul_node`, `parallel_post_node` changed): independent verifier.
- L10 (2026-12-21) T3 verifier: no blockers (thread safety, read semantics, 4-thread old / new equal up
  to run-to-run noise, ASan clean). Pre-existing `post_node -moment` read before the record filed as C213.
  T4 on `feat/c209-t4-migrate` (stacked on T3): about 2300 `db()` calls moved to `db_get` /
  `db_get_if_exists` / `db_get_check` / `db_put` in six module groups (scratch converter, unused dummies
  removed). Kept on `db()`: `database.cc`, `sysother.cc` / `syssgi.cc` (not built here), generic calls with
  both buffers live, PUTs inside expressions. First baseline: 475 differing paths; cause: an item never
  defined (`OPTIONS_SKIP_GROUNDFLOW_MATERIDIVERGENCE`, no type) read through the typed check. Fix
  `4667c27`: reads check the type only of an existing record (RED: new `db_api_test` cases fail on the
  committed API; GREEN 19 / 19). Audit extended to the typed calls (`a7c44de`). Clean build exit 0, audit
  exit 0, baseline one thread `snap1`: identical on 2181 inputs. Risk item 4 (element and solver loops
  run in threads): independent verifier.
- L11 (2026-12-21) T4 verifier: no blockers. All 2499 converted calls keep item, index, buffer, length,
  version and task (paired per file against `613ca53`); removed dummies unused; no shared state added;
  4 threads, 495 inputs, two runs per binary: differences only in stdout warnings that also differ
  between two baseline runs, output files and exit codes identical. Advisory applied: tests for
  `db_get_if_exists` / `db_get_check` with the wrong type on an existing record (21 / 21).
- Slices 3 and 4 merged (`06956eb`, `4071dd5`, owner "si, adelante").
- L12 (2026-12-21) owner on T5 scope: "si, MCALCUL y MRANGE, documentá los descartes, pero no los descartamos del
  todo. Me gustaría hacer un análisis más profundo de porqué no cambiamos estos límites, para intentar no tener mezcla
  de estilos en el código, salvo que sea mejor". Map: `DATA_ITEM_SIZE` 637 uses in 67 files (stack buffers already
  sized to the record cap, many in hot loops), `MTENDON` / `SAFETY_SLIP_MPOINT` are stored record lengths (dense
  storage, `.dbs`), `MSTRING` input defines, `MCALCUL_ITEM` a growth step. Deferred to T12.
- L13 (2026-12-21) T5 on `feat/c209-t5-generic-buffers`. `range_scan()` / `range_expand()` fill a growing
  `std::vector<long int>` (callers input, bounda, data, filter, post, rotate3d; `MRANGE` checks and messages kept).
  Generic `MCALCUL` buffers (data.cc, error.cc, print_da, print_hi, print_el, print_node, repeat.cc, post_integrate)
  became record-sized vectors. Four off-by-one checks (`number>length`) let `number==length` read an uninitialised
  value (write a dropped one in `change_dataitem`); now an input error (RED: the four `*_number_beyond_error1` tests
  ran rc 0 without error on T4; GREEN on T5). Baseline found `creset_geom` flipping: pre-existing uninitialised
  `coord[2]` in 2D `geometry()` brick test (C214), fixed in its own commit. Clean build and suite 226 / 226, audit
  exit 0, baseline one thread `snap1`: identical on 2181 inputs. Risk item 6 for C214-type latent reads; no thread
  loop touched by T5 (`parallel_*` unchanged).
- Slice 5 merged (`0a233b1`, owner "si").
- L14 (2026-12-21) T12 analysis (read-only explorer, spot check `input.cc:145-150`): `ProjectDocs/manual-developer/
  buffer_style.md`. `DATA_ITEM_SIZE` is the storage stride of 305 records and a caller-buffer size; 210 stack buffers
  (about 81 hot), about 80 heap. Proposed rule: exact size for short fixed records, `db_get_vec` for variable records in
  cold code, `[DATA_ITEM_SIZE]` stack only in hot code. `MTENDON`, `MCALCUL_ITEM` stay (storage); `SAFETY_SLIP_MPOINT`
  already dynamic storage (cap only); `MSTRING` candidate (160000 start-up allocations).
- L15 (2026-12-21) owner on the T12 rule and the two new tasks: "si, adelante". T13 and T14 added.
- L16 (2026-12-21) T14 on `feat/c209-t14-mstring` (stacked on the T12 docs branch): `define_strings[MDEFINE]` is a
  `std::vector<std::string>` per define, filled with `push_back`; start-up no longer allocates 200 x 800 `new char[60]`.
  `mstring_limit` / `MSTRING` check and messages unchanged (tests `mstring1`, `mstring_error1/2` pass). Clean build,
  suite 1983 OK / 226 runs, audit exit 0, baseline identical on 2181 inputs. Risk: none.
- L17 (2026-12-21) T13 on `feat/c209-t13-cold-buffers` (`9e7293e`, `bfcc9f1`). Rule 1 (exact size): 30 buffers
  (`ELEMENT` `[1+MNOL]` in `post_element_force_calculate` and `renumbering`, the 11 `tendon_distribute` buffers
  `[MTENDON]` / `[MTENDON*2*MDIM]` / `[MTENDON*MDIM]` / `[2]` / `[2*MDIM+1]`, `GROUP_TYPE` `[MTYPE]`, records of 2, 3, 6
  and 24 values, `DOF_LABEL` `[MUKNWN]`). Rule 2 (`db_get_vec` / `db_get_vec_if_exists`): 78 buffers in 30 files; the
  defaults the old code left in the buffer are explicit (`bounda_factor` padded with zeros, `-all` filter, factor 1,
  `n_sub` 1, the one-value `control_mesh_extrude` GNU extension). 4 dead `get_new_*(DATA_ITEM_SIZE)` removed
  (`create_element`, `data()` `reset_value_dof`, `print_gid_6` intersections). Left on purpose: hot code (`msf_*` per
  node in `parallel_calcul_node`, `general()`, the `groundfl.cc` group-type helpers called from `interface.cc` /
  `polynom.cc`); put / scratch buffers indexed by group or loop bound (`post.cc` summed items, `bounda.cc` `bf_sum`,
  `mpc.cc` `vals`, `so.cc` `node_eigen`); truncation to `DATA_ITEM_SIZE` (`post.cc` force edge `values`); buffers
  shared by run-time records (`data.cc` copy / clone / spatial, `mesh_gid.cc`, `top.cc` print `ival`, `filter.cc`,
  `print_interface_stress.cc` `values`, `change.cc` `dval`); writes past the stored length before the put
  (`tendon_split_element`, `element_distribute_values`, `print_dl.cc` `coordinates`); default-filled eigen buffers
  indexed by computed offsets (`print_te`, `print_pl`, `print_gm`); the `print.cc` / `print_db.cc` filter (absent record:
  length 0 with `-all` in `[0]`); geometry pairs handed to `geometry()` (reads two values whatever the stored length);
  `mesh_remove.cc` `list` (`list[1]` read with a one-value record); `calcul_force.cc` validate `ival` (the `ELEMENT`
  read overwrites the group list inside the element loop and the first buffer leaks: a latent bug, kept as is, to be
  fixed in its own task); static per-set state (`print_hi.cc`, `print_gi.cc`). Checks: syntax and warning counts per
  file equal to the base; clean build and suite 1983 OK / 226 runs; audit exit 0; baseline one thread `snap1`:
  unit 1 and HEAD identical on 2181 inputs (a first HEAD run filled `/tmp`; rerun after freeing it). Risk: item 6 (no test pins a buffer size; covered by
  the byte-identical baseline).
- L18 (2026-12-21) owner before merging slice 6: "antes, intentemos arreglar C217 e incremental.cc". C217 fixed
  (`change_dataitem` with fewer than 4 values is an input error; RED: `change_dataitem_short_record_error1` rc 0 on the
  T13 binary, GREEN on the fix). `incremental_driver_stress` with fewer than 6 values is already rejected by the input
  reader ("Number of data values expected : 6"); no change. Clean build, suite 1984 OK / 226 runs, audit exit 0,
  baseline identical on 2181 inputs.
- Next: owner push/merge of slice 6 (T12, T14, T13, C217).
- 2026-12-21: slice 6 merged (b6d46f1, "ahora si"); C215/C216 merged (cd5a86a); Professional-corpus A/B on omen
  (330 inputs): status vs the Professional unchanged by C209; it found C218 (dbs printer read past name[] for
  negative node numbers), fixed and merged (f147bb0, "si, adelante").
- 2026-12-21 T6 ("si, arrancá con T6"): gprof (one thread, 5 models): get_group_data 0.3-16.4 % inclusive, ~75 % of
  it re-reading ICONTROL, the dependency_apply switch and the highest dependency_item index; the dependency loop is
  cheap, so the planned dependency index would not pay off. Done instead: get_group_data_freeze() around the
  parallel element loop (group.cc, elem.cc). Wall time (median of 3): mohr_coul_direct5 -7.3 %, large2 -2.8 %,
  others within noise. New finding: print_gid_6 is 92 % of safety1 and 20 % of the foundation step (candidate task).
  Docs: manual-developer/hot_paths.md.
- T6 verifier (risk item 4): no blockers; 47 .dbs byte-identical vs master incl. options_processors 4 and control_dependency_apply switching; pool handoff under pool_mutex gives the happens-before edge.
- 2026-12-21 T15 ("si, arrancá con print_gid_6"): the GiD mesh loop read every element for each of 12 types x
  (max_group+1) pairs, max_group being the highest element index with an element_group record; one pass into a
  (type, group) map, same order. safety1 9.3 -> 0.76 s, GiD files identical; mixed-type probe (tria3, quad4, truss,
  unsorted groups, -separate) identical. Found C219 (pre-existing): elements with a group number above max_group are
  not written to the GiD mesh.
- T15 checks: clean build, suite 1987 OK / 226 runs, baseline identical on 2181 inputs (1518 GiD meshes), foundation first step 24.4 -> 20.1 s with identical GiD files.
- L19 2026-12-21 owner on T7: "si, descartalo y segu� con T8. Si volvemos sobre esto ser� por un tema de coherencia en
  el estilo de codificaci�n, pero no por rendimiento". Measurement: gprof (T6 runs) plus an allocation microbenchmark
  (gprof does not count libc malloc). materi() / elem(): one buffer per element call, 1.04 M in mohr_coul_direct5 =
  ~0.015 s of 15 s. filter() (filter.cc, 4 buffers per call, from print_database): 19 M allocations in the foundation
  model = ~0.2 s of ~24 s. interface_element (interface.cc): 200 calls. T7 discarded as performance work; any later
  change to these buffers is a style-consistency item (T12 rule), not performance.
- T8a (get_new<T>, array_set / array_move templates): tochnog.h holds get_new<T> and one inline template each for
  array_set / array_move; get_new_int / get_new_dbl / get_new_char / get_new_int_short and the math.cc overloads
  removed, 600 call sites renamed mechanically. Checks: clean build, unit tests 33 + 8 passed (4 new helper checks),
  suite 1988 OK / 226 runs, audit exit 0, baseline: 61 differing paths, all .flavia.msh, the C219 meshes (serA
  predates C219); nothing else differs.
- T8b (RAII work arrays, delegated writer, context backstop): elem.cc 6, nonloc.cc 15, so.cc 32, so_bicg.cc 22,
  so_linear.cc 3 arrays now owned by std::vector; thread-read globals point at function-local owners and are reset to
  NULL where they were deleted. Left raw: per-element elem() int_array / dbl_array and Bi-CG element_matrix_unknowns
  (a vector would zero 0.1-1 MB per element and iteration), materi_ip_stress, bicg_csr_*, LinearSolver members,
  std::nothrow SuperLU retry arrays. Fixes leaks (solve_b_temp, nonlocal_jelem_info, early return in solve).
  Checks: suite 1988 OK / 226 runs, unit tests OK, audit 0, baseline identical to T8a on 2181 inputs; p4 check on 3
  inputs: 2 identical, nonlocal_softvar_dense1 already non-deterministic at T8a (3 hashes in 5 runs).
  Risk item 4 (concurrency): independent verifier.
- T8b verifier (risk item 4): no blockers. Checks 1-5 pass (thread-read globals set before the threads and owned for
  the whole call, parallel_sys_routine is synchronous; no pointer kept across a resize; dropped fills were 0; minimum
  size 1 where needed; scope). Probes: 8 inputs x 2 binaries x 3 runs at options_processors 4 (nonlocal, SuperLU
  disp-primary, Bi-CG band retry, iterative Bi-CG, LAPACK, eigen, node_inertia, restart): identical, or the same set of
  hashes as T8a where the input already varies at p4. Advisories: zero-length nonlocal vectors only in a model with
  no elements; solve_b / solve_x are NULL after the early return (safer than before).
- L20 2026-12-21 owner: "si, arranc� con T9". `pri.cc`: the int / long / double scalar, the three vector and the two
  matrix overloads share file-static templates `pri_value` (negative integer = `db_name`), `pri_scalar`, `pri_matrix`
  (a vector is one row); public signatures unchanged. `pri( s )` and `pri( s, string )` keep their bodies. Test
  `tests/unit/pri_test.cc` (15 checks: every overload, negative names, empty vector, matrix without rows) passes on the
  base build (characterization) and after the change. Clean build: suite 1990 OK / 0 FALLO, runs 226/226, unit tests
  33 + 8 + 15, audit 0, baseline identical to T8a on 2181 inputs. Risk: none (output pinned by the unit test and the
  corpus baseline).
- L21 2026-12-21 owner: "si, arranc� con T10", then after the measurement "si, implementalo". Measured on a synthetic 2D
  input (40401 `node` + 40000 `element` records, no step): `db_number` scans `name[MDAT]` for every input word (value
  words included, to detect the next record); a hash prototype took 4.2 s to 2.8 s. Implemented: `database.cc`
  `db_name_index_build()` at the end of `db_initialize()`, file-static `std::unordered_map` name -> first data number,
  linear search kept before `db_initialize()`; aliases and translations unchanged. `db_calcul_name_code` not changed
  (one caller, short table). Test: `tests/unit/db_api_test.cc` +6 checks (every name = first data number, record
  names, `mesh` alias, `force_edge` translation, unknown words). Clean build: suite 1990 OK / 0 FALLO, runs 226/226,
  unit 39 + 8 + 15, audit 0, baseline identical to T8a on 2181 inputs; big input 4.00 / 4.06 s -> 2.75 / 2.72 s, same
  output. Risk: none (the index is checked against the linear search for every name; corpus output identical).
- L22 2026-12-22 owner on T11: "si, descartalo y cerr� C209". T11 discarded: `db_initialize()` runs once per run (no
  performance gain); a table or X-macro rewrite of about 2500 records would lose the per-record comments, leave the
  dof / derivative / `ndim` registration as code, and a translation slip in a rarely used record would only show in the
  corpus baseline. Feature closed: T1-T6, T8-T10, T12-T15 done and merged; T7 and T11 discarded. BACKLOG C209 resolved.
