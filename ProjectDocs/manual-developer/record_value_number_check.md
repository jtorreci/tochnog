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
- Pending: none.
