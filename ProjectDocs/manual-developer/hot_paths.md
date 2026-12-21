# hot_paths — profiling and measured hot paths (C209 F3)

## How to profile

`perf` is not available on the development machine
(`perf_event_paranoid` 3). Use `gprof`:

- build a scratch copy with
  `TN_EXTRA_FLAGS="-pg -fno-omit-frame-pointer -fno-inline-functions-called-once"`
  (`scripts/build_safe.sh --clean`, `TN_SKIP_SUITE=1 TN_SKIP_UNIT=1`);
- run the model with `options_processors 1` (gprof only samples the main
  thread), `ulimit -v 4000000` and `timeout`;
- `gprof -b -p <binary> gmon.out` (flat) and `gprof -b -q` (call graph,
  inclusive time per function and the callers of `db_active_index`).

Timings for a change: `-O2` binaries of master and of the branch run at
the same time on the same model (shared machine noise), three repetitions,
median of the wall time.

## Measured profile (2026-12-21, master `f147bb0`, one thread)

Models of the Professional corpus (`f4q_corpus/pro_other`) plus the first
step of `foundation_consolidation_settlement`. Inclusive share of the run:

| Model | element loop `elem` | solver `bicg_csr_rows` | `get_group_data` | `print_gid_6` |
|---|---|---|---|---|
| foundation (1 step) | 29.2 % | 30.2 % | 7.4 % | 20.4 % |
| large2 | 47.4 % | 35.8 % | 4.8 % | 0.6 % |
| mohr_coul_direct5 | 48.8 % | 19.9 % | 16.4 % | 0 % |
| safety1 | 2.4 % | 0.2 % | 0.3 % | 91.9 % (T15: removed) |

The database access itself (`db_active_index`, `db`, `db_len`,
`db_get`) is called 10^8 to 10^9 times per run.

## get_group_data (T6)

About 75 % of `get_group_data` went into reading three values that do not
change during one assembly: `ICONTROL`, the `dependency_apply` /
`control_dependency_apply` switch and the highest `dependency_item`
index. The dependency loop itself is cheap (an index of dependencies by
record, the original F3 idea, would not pay off). `group.cc`
`get_group_data_freeze()` stores them once; `elem.cc` freezes them before
`parallel_sys_routine( &parallel_element_loop )` and releases them after
the join. No thread writes these records inside the loop. Outside a
frozen window (post-processing, area, safety, ...) every call reads the
database as before.

Wall time, master vs T6 (median of 3, one thread): mohr_coul_direct5
16.22 -> 15.03 s (-7.3 %), large2 26.61 -> 25.85 s (-2.8 %), foundation
first step, safety1, hypo11 within noise. Output byte-identical.

## print_gid_6 (T15)

`print_g6.cc` `print_gid_6()` writes the GiD mesh per (element type,
element group) pair. It looped over the 12 types times every group number
up to `max_group`, which is the highest ELEMENT index with an
`element_group` record (not the highest group number), and read every
element again for each pair: about 7 * 10^8 `db_get` / `db_active_index`
calls for 5389 elements (`safety1`, 92 % of the run). The elements are now
sorted into the pairs in one pass (`std::map` keyed by (type, group), in
the same type / group / element order) and only pairs with elements are
visited. Output byte-identical. `safety1` 9.3 -> 0.76 s.

Pre-existing (BACKLOG C219): an element whose group number is larger
than `max_group` is not written to the GiD mesh (before and after T15).

## Per-element allocations (T7, discarded)

Measured on the T6 profiles plus an allocation microbenchmark (gprof does
not count the time spent in libc `malloc`; the microbenchmark repeats the
same number and size of `new[]` / `delete[]` pairs and gives the upper
bound of what removing them could save):

| Allocator | Calls (model) | Upper bound saved |
|---|---|---|
| `materi()` / `elem()`, one work buffer per element call | 1.04 M (mohr_coul_direct5) | ~0.015 s of 15 s |
| `filter()` (`filter.cc`), 4 buffers per call from `print_database` | 4.7 M calls, 19 M allocations (foundation) | ~0.2 s of ~24 s |
| `interface_element` (`interface.cc`) | 200 (foundation) | negligible |

Below 1 % in every model, so these buffers stay as they are. A later change
would be for style consistency (`buffer_style.md`), not performance.

## db_number name index (T10)

`db_number()` (`database.cc`) turns an input word into a data number. The
input reader calls it for every word, also for every data value, to see
whether the word starts the next record (`input.cc`
`last_data_value = ( db_number(str)>=0 )`). It compared the word with every
name of the `name[MDAT]` table, so a value word cost a full scan.

- Since T10 `db_initialize()` ends with `db_name_index_build()`: a
  file-static `std::unordered_map<std::string,long int>` from name to
  data number, built once (the names do not change after
  `db_initialize()`, which runs once per run). `emplace` keeps the first
  data number of a repeated name, the one the linear search returned.
- Before `db_initialize()` (`db_name_index_ready` 0) the linear search is
  kept. The aliases before and the translations after the table lookup
  (`mesh`, `nonlocal`, `force_edge_*`, ...) are unchanged.
- `db_calcul_name_code()` (post_calcul names, one caller) was not changed:
  it runs only for `-calcul` words and scans a short table.

Measured (2026-12-21) on a 2D input of 40401 `node` and 40000 `element`
records and no time step: 4.00 / 4.06 s before, 2.75 / 2.72 s after (about
16 us saved per record; same output). The corpus inputs (at most 43 KB) do not show it.
The test `tests/unit/db_api_test.cc` checks that `db_number` of every name
gives the first data number of that name, plus the aliases and unknown
words.

## Pending

- The remaining per-call cost of `get_group_data` is the final `db()`
  read and the `ELEMENT_DISTRIBUTE` check.
