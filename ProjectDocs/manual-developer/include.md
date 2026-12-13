# include

## Archivos y funciones

- `input.cc` → globals `include_file_stream` (`std::ifstream`) and
  `include_reading` (`long int`) — the stream and the active flag of the
  file being included.
- `input.cc` → `input_read_string()` — the whole `include` handling (C129,
  2026-11-27). It reads the next word from `include_file_stream` while
  `include_reading` is set, otherwise from `cin`. When the word is
  `include` it reads the file name (raw, case kept), opens the file, sets
  `include_reading` and reads the next word from the file. When the word is
  `end_data` while `include_reading` is set, it closes the file, resets the
  flag and reads the next word from `cin`. The caller never sees `include`
  nor the `end_data` of an included file.
- `input.cc` → `input()` — the data-part loop has no `INCLUDE` branch any
  more; the included words reach it like typed words, also in the middle of
  a record (`bounda_time 40 include acc.txt`).
- `database.cc` — keyword registration `strcpy(name[INCLUDE],"include")`
  (the enum stays so the word is a keyword).

## Detalles de implementación

- Before C129 the `INCLUDE` branch of `input()` opened the file, and the
  `end_data` of the included file reached the data-part loop condition
  `while ( strcmp(str,"end_data") )`, which ended the data part: the
  records after the `include` were silently lost, and `include` inside a
  record ended the record (`bounda_time 40` with no values stopped with
  `Error detected for data item : bounda_time`). The Professional
  02-08-2026 reads both (measured: `include_continue1`,
  `bounda_time_long1`).
- Nesting is blocked: an `include` read while `include_reading` is set
  stops with "include files cannot contain an include".
- An included file without `end_data` stops with "Unexpected end of include
  file detected."
- `input_read_string()` is only called in the data part (input.cc and
  range.cc), so `include` in the initialization part is still an unknown
  word.
- Long records (C129): the record buffers `ival` / `dval` of `input()`
  start at `MLENGTH` (10000) and double when full; `bounda_time` keeps
  records longer than `DATA_ITEM_SIZE` in `db_long` (database.cc, see the
  `variable_length` comment there).

## Dependencias externas

None beyond the C++ standard library (`<fstream>`).

## Parámetros hardcodeados / refactorizaciones pendientes

- One include level only; deeper nesting would need a stack of streams.
- Comments inside an included file were not measured again after C129;
  the user page keeps the restriction.
