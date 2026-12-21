# mrange and mstring — developer

- Names only (initialization keywords): enums
  `MRANGE_MAXIMUM_RANGE_LENGTH`, `MSTRING_MAXIMUM_NUMBER_OF_STRINGS`
  (`tochnog.h` / `tochnog-mod.h` after `MATERI_WORK`; the short enum names
  are taken by the `MRANGE` / `MSTRING` macros), names `mrange` /
  `mstring` in `database.cc` after `materi_work` (so `db_number()` and the
  keyword probe accept them).
- Parsing: `input()` initialization loop (`input.cc`), branches `mrange`
  and `mstring` through `input_initia_limit()` (integer > 0, at most the
  compiled `MRANGE` / `MSTRING-1`, error naming the constant). The value is
  stored in `initialization_values`, so the `.dbs` repeats the record.
- Limits: file-static `mrange_limit` / `mrange_given`, `mstring_limit` /
  `mstring_given` in `input.cc`.
  - `input_mrange_check()` (only when `mrange` is given): after
    `range_scan()` of an index range with its words including the two
    `-ra` markers (`range_length`, = Professional), after `range_expand()`
    with the expanded length,
    and when a value range `-ra ... -ra` closes in the value loop with its
    word count (`value_range_words`).
  - The define reader (`input_read_string()`) stops at `mstring_limit`
    strings; without `mstring` the limit is `MSTRING-1` and the message is
    the original one (byte-identical).
- Hardcoded: `MRANGE` 500000 (`tochnog.h`, checked in `range.cc`
  `range_test_scan()` / `range_test_expand()`), `MSTRING` 800 (`input.cc`,
  limit of the strings per define block).
- Define strings (C209 T14, 2026-12-21): `define_strings[MDEFINE]` is an
  array of `std::vector<std::string>` filled with `push_back` as the define
  block is read; before, start-up allocated 200 x 800 `new char[60]`
  (160000 allocations, about 9.6 MB) whether the input used a define or
  not. The `mstring_limit` / `MSTRING` check and its messages are unchanged.
- Range buffers (C209 T5, 2026-12-21): `range_scan()` and `range_expand()`
  fill a `std::vector<long int>` that grows with the range (callers
  `input.cc`, `bounda.cc`, `data.cc`, `filter.cc`, `post.cc`,
  `rotate3d.cc`); before, every caller allocated `MRANGE` integers (4 MB)
  per call. The `MRANGE` checks and their messages are unchanged, so raising
  or removing the limit is now a change of the constant or of the two check
  functions only.
- Pending: the run-time expansion of value ranges (`bounda.cc`,
  `data.cc`, `filter.cc`) is checked against `MRANGE` only (BACKLOG C95).

## Differences with the Professional version

See the user page: `MSTRING-PRO` (class D), `MRANGE-COMPILED` (class C);
BACKLOG C95 (value-range expansion against `mrange`).

## Value ranges checked on the expanded length (C95, 2026-12-08)

- `range.cc` `range_expand()`: after the expansion, `range_length >
  mrange_run_limit` (global, 0 = no `mrange`, set by `input.cc` when
  `mrange` is read) stops with "Error: mrange exceeded.". Every run-time
  expansion (bounda.cc, data.cc, filter.cc, rotate3d.cc) and the input
  index-range expansion go through it.
- `input.cc`: the word count of a value range at input
  (`value_range_words`) was removed; a value range in a record that is
  never expanded through `range_expand` (`geometry_set`) is not checked,
  as in the Professional.
- `bounda.cc` `bounda()`: a plain node list (leading non-negative values,
  `bounda_dof 1 4 5 6 7 8 -velx`) is copied into `integer_range` and used
  as a range (`use_range`), without the mrange check (Professional
  02-08-2026). Before, the second node was read as a dof and stopped with
  a `bounda_unknown` error.
- Professional probes (scratch "c95", 7 bar2 elements): 11 cases, velx of
  every node and the error equal.
