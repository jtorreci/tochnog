# Value number of a record: bounds check (C209 T5)

- Where: `post.cc` `post_integrate()`, `error.cc` `error()`
  (`post_error_item`), `data.cc` `data()` (`change_dataitem` without
  geometry), `repeat.cc` `repeat()` (`control_repeat_until_item`).
- What changed: the generic `MCALCUL` buffers (4800 doubles, heap or
  stack) became `std::vector<double>` read with `db_get_vec<double>` or
  sized to the record before the read (`data.cc`). The old checks were
  off by one (`number>length` / `number<=length`) and let `number==length`
  read an uninitialised buffer value (or, in `change_dataitem`, write a
  value the following `db_put` of `length` values dropped). With
  record-sized buffers that access is out of bounds, so the checks are now
  `number>=length` (`post_integrate` had no check at all and gets one).
  All stop with `db_error()` on the naming record.
- Tests: `validation-suite/test-2026/*_number_beyond_error1.dat`
  (expected-error tests in `scripts/build_safe.sh`); they ran with rc 0 and
  no error before T5.
- Same pattern converted without a semantic change: `print_da.cc`,
  `print_hi.cc` (history and smoothed history), `print_el.cc`,
  `print_node.cc`, `data.cc` (`data_copy_apply`, `control_data_put_double_node`,
  `control_data_arithmetic`, group clone): their checks were already exact.
- Side fix found by the T5 baseline (BACKLOG C214): `geometry.cc`
  `geometry()` zeroes its `coord[MDIM]` before reading the `ndim` node
  coordinates; in 2D the brick test read a stale `coord[2]`.
- C217 (2026-12-21): `data.cc` `data()` stops with `db_error(CHANGE_DATAITEM)`
  when the record has fewer than 4 values (name, index, number, operat);
  before, a one-value record read `change_dataitem[1]` past the record (a
  stale stack slot before C209 T13, past the heap vector after it). Test
  `change_dataitem_short_record_error1` (rc 0 without error before).
  `incremental_driver_stress` needs no such check: the input reader already
  demands its 6 values ("Number of data values expected : 6").
- Pending: none.
