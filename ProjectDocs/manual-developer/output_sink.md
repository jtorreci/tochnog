# output_sink

P6 console output sink (M15, wave 2 team B). Every console write in Tochnog goes
through one sink that an embedding host can redirect. This is a refactoring: the
bytes written to the console, their order and their flushing are unchanged from
the former direct `std::cout` / `printf` writes.

## What it does and why

Before P6, console output was scattered: `pri()` and about 229 `cout` insertions
in 36 `.cc` files wrote to `std::cout`, and the C sources `so_suplu.c` and
`hypo.c` wrote with `printf`. An embedding host (M19 Python) that runs Tochnog
in-process could not capture that output, because it went straight to the
process stdout from many independent sites.

The sink gives the host one redirection point. By default it writes to the
process stdout exactly as before; a host can redirect it to a buffer or a
callback and restore it afterwards. File output (`.dbs`, `.flavia`, `.vtk`,
`.gmsh`, tabular, ...) is **not** console output and does not go through the
sink.

## Where it is implemented

- `tn_output.h` — public API. C-compatible: the C sources include it and see
  only the C entry points; C++ translation units also see the `tn::` API.
- `tn_output.cc` — the sink implementation.
- `tochnog.h` — includes `tn_output.h` so every C++ unit sees `tn::out()`.
- `pri.cc` and the 36 console-writing `.cc` files — `cout` replaced by
  `tn::out()`.
- `so_suplu.c`, `hypo.c` — `printf` replaced by `tn_out_printf`.
- `scripts/keyword_probe.cc` — standalone developer probe, `printf` replaced by
  `tn_out_printf` (not part of the gate build).
- `makefile`, `makefile - Windows-Mingw64` — build and link `tn_output.o`.
- `tests/unit/output_sink_test.cc` — redirection, restoration and default
  stdout behaviour.

### API

C++ (`namespace tn`):

- `std::ostream& out()` — the single console output stream.
- `std::streambuf* set_out_buffer(std::streambuf* buf)` — redirect the sink to a
  caller-owned streambuf; returns the previous streambuf. The sink does not take
  ownership of `buf`.
- `std::streambuf* out_buffer()` — the streambuf the sink currently writes to.
- `void reset_out()` — restore the default stdout sink.

C (also callable from C++):

- `int tn_out_printf(const char* fmt, ...)` — printf-style console write.
- `int tn_out_vprintf(const char* fmt, va_list ap)` — va_list form.
- `void tn_out_flush(void)` — flush the console sink.

## How the default stays byte-identical

The default console stream **is** `std::cout`. Tochnog never disables
`sync_with_stdio`, never imbues a locale and never changes `cout`'s formatting
flags, so `cout` is synchronised with stdio, tied to `std::cin`, and uses the
classic "C" locale with default precision. Reusing it keeps three observable
properties exactly:

1. **Formatting.** `tn::out() << x` is the same insertion as the former
   `cout << x`; no format string or number conversion changed. The C bridge
   keeps its printf format strings unchanged.
2. **Interleaving.** In default mode `tn_out_printf` calls `vfprintf(stdout, ...)`,
   the same `FILE*` that the synchronised `cout` writes to. C and C++ output
   therefore share one stdio buffer and keep their observable order.
3. **Flushing.** `endl` / `flush` / `tn_out_flush` synchronise the streambuf,
   which flushes stdout, exactly as before.

The sink captures `cout`'s original streambuf on first use (a function-local
static, so it is initialised after `std::cout` is ready) and never closes it.

## How a host redirects it

```cpp
std::ostringstream capture;
std::streambuf* prev = tn::set_out_buffer(capture.rdbuf());
// ... run Tochnog; tn::out(), pri() and tn_out_printf all write to capture ...
tn::reset_out();           // or: tn::set_out_buffer(prev);
std::string log = capture.str();
```

A host may pass any `std::streambuf`: a string buffer (capture to memory), a
file buffer, or a custom streambuf whose `overflow`/`xsputn` invoke a callback.
When redirected, `tn_out_printf` formats with `vsnprintf` and pushes the bytes
through the **same** streambuf `tn::out()` uses, so C and C++ writes keep their
call order in the captured output too. `tn_out_flush` synchronises that buffer.

The redirection is process-global (it swaps `cout`'s streambuf), matching the
single-console model; it is not thread-local.

## What stays direct, and why

File output stays on its own `FILE*` and never goes through the sink:
`print_gm.cc` (gmsh), the `.dbs` / `.flavia` / `.vtk` / tabular writers, and any
`fprintf(fp, ...)`. Those are data files, not console messages; redirecting the
console must not redirect them. `stderr` is not used by first-party console
code, so there is no error sink; if a later step writes to stderr it should
extend the sink then.

## Hardcoded parameters and pending refactorings

- No hardcoded limits: the redirected C bridge sizes its temporary buffer with
  `vsnprintf(NULL, 0, ...)` and allocates exactly.
- The sink reuses `std::cout` rather than owning a separate `std::ostream`. This
  is deliberate (it guarantees the formatting, tie and synchronisation above).
  A future P3 run-context step may move the sink into the run context so two
  runs in one process can capture independently; the API here is the seam.
- `scripts/keyword_probe.cc` is a standalone probe with its own `main`; it is not
  compiled by the gate. It includes `tn_output.h` and uses `tn_out_printf` for
  consistency, and must be linked with `tn_output.o` if built by hand.

## Verification

`tests/unit/output_sink_test.cc` (run by `scripts/unit_tests.sh` in the gate):
default mode writes to fd 1 (captured with `dup2` to a temporary file); a
redirected sink captures `tn::out()`, `pri()` and `tn_out_printf` in call order
with unchanged bytes; the sink restores and re-redirects. Additional assertions
cover the `va_list` bridge, nested capture restoration, `pubsync()` on a custom
callback buffer, and a 10,000-byte formatted write without truncation. The
byte-identical suite/corpus gate (2181 inputs) confirms the console logs are
unchanged.
