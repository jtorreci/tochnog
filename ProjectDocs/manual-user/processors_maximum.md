# processors_maximum

## Description

`processors_maximum switch` (manual Professional 6.1005): with `-yes` the
number of threads (the `processors` record) is set to every CPU the run
may use. It is not used when `processors` (or `options_processors`, or
the `TOCHNOG_OPTIONS_PROCESSORS` environment variable) is given.

## Usage

```
processors_maximum switch
```

- `switch`: `-yes` or `-no`. Default `-yes` (every CPU), as the
  Professional (since 2026-12-07; `-no` before). With `-no` and no
  `processors` record the run uses one thread.

The number of CPUs is the affinity mask of the process (so `taskset` and
container CPU limits are honoured), capped at 64 threads. With
`group_user_umat` the run always uses one thread. The threads used are
written to the `.dbs` as `options_processors`.

## Example

```
processors_maximum -yes
```

Tests: `validation-suite/test-2026/processors_maximum1` (absent: every
CPU), `processors_maximum2` (`-yes`: every CPU), `processors_maximum3`
(`processors 2` wins over `-yes`).

## When to use it

The default (every CPU) suits most runs since F6 (2026-12-07): the
threads are kept alive between parallel regions and the iterative solver
of a small model runs on one thread, so a small model is no longer slower
with threads (80 elements, 300 steps: 16.9 s on 1 thread, 12.5 s on 16;
14 400-element plastic block: 38.7 s / 21.3 s). Use `processors 1` (in
the data part) or `TOCHNOG_OPTIONS_PROCESSORS=1` for a run whose last
digits must not depend on the machine, for example a model near
collapse whose non-converged integration points amplify round-off.

## Results with several threads

A run with several threads gives the 1-thread results up to round-off
(F6, 2026-12-07; see [multithread_correctness](multithread_correctness.md)).
The element contributions are summed in another order, so the last digits
change; a model that amplifies round-off (a singular system, a plastic
collapse, automatic time stepping) can then drift further.

## Differences with the Professional version

- Default `-yes`, as the Professional, since 2026-12-07 (F6; the GNU
  default was `-no` from 2026-11-02 while the thread overhead was open,
  BACKLOG C92).
- The Professional writes the threads used as `processors_used`; the GNU
  writes `options_processors`.
