Decisions and future criteria

Memory
- Keep get_new_* wrappers with validations and explicit delete[]. Avoid mixing malloc/free with new/delete.
- Keep db_close() on nominal paths. On errors, preserve immediate exit; enable optional cleanup under DEBUG for tools.

Strings
- Standardize use of snprintf/strncat with MCHAR-1 limits; prohibit strcpy/strcat in new contributions.
- Verify the required size before concatenating; fail with a clear message if it exceeds the limit.

Parallelism
- Do not allocate memory or modify DB metadata during parallel_active; use per-thread local buffers. Protect every shared write with a mutex.

Build/Quality
- Targets with sanitizers and strict warnings mandatory in CI. Allow disabling them via flags when third-party dependencies do not support them.
- Implemented 2026-09-06: make audit/asan/ubsan + CI workflow (see QUALITY-CI.md). Third-party libraries are precompiled (they do not require sanitize exclusion); escape hatch: point SUPERLU_A to a library without sanitize.

Records
- Keep audit reports under ProjectDocs/ with their date and scope.
