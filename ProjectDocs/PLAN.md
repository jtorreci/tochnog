Work plan (audit and hardening)

Objective: Reduce memory, string-overflow and race-condition risks; facilitate future audits.

1) Harden string handling
- Replace strcpy/strcat with snprintf/strncat in: bounda.cc, calcul.cc, print_*.cc, database.cc (names). Add length checks (MCHAR).

2) Sanitizers and warnings
- Add make targets: audit/asan/ubsan with: -fsanitize=address,undefined -fno-omit-frame-pointer -g -O1, and -Wall -Wextra -Wpedantic.
- Document execution and exclusions when optional dependencies are missing.
- STATUS (2026-09-06): implemented. `make audit` / `make asan` / `make ubsan`
  in the makefile (linux-gcc section) + `.github/workflows/ci.yml` workflow
  (build-test and sanitize jobs). Documentation and verification: QUALITY-CI.md.
  Pending from item 2: run the representative examples under ASan and
  record reports (item 5 below).

3) Parallelism
- Review functions invoked inside parallel_sys_routine: calcul, contact, elem, post, map, geometry. Catalogue shared writes and wrap them in locks or use per-thread buffers where applicable.

4) Error/Exit
- Add a DEBUG option to call db_close() in exit_tn_on_error() and facilitate analysis with tools (without changing default behavior).

5) Validation
- Run representative examples with ASan/Valgrind and record reports in ProjectDocs/ (logs and summaries).
- Measure overhead and evaluate trade-offs.

Milestones
- Week 1: strings + make audit target. (2026-09-06: make audit target
  + asan/ubsan + CI implemented; string hardening continues)
- Week 2: review of critical parallelism (contact, elem, post) and fixes.
- Week 3: validation with sanitizers and final report.
