# multithread_correctness

Running with several threads (`processors`, `options_processors`,
`processors_maximum -yes`) gives the results of a 1-thread run up to
round-off (F6, 2026-12-07).

## What it means for the user

- The element loop, the post nodes and the iterative solver run on the
  threads. Their partial sums are added in another order than with one
  thread, so the last digits of the results change (typically 1e-12
  relative).
- A model that amplifies round-off can drift further: a singular system
  (a free rotation solved by the SuperLU fallback), a plastic collapse
  (Mohr-Coulomb footing near failure), automatic time stepping. This is
  not a thread error; the same model changes in the same way with any
  other small perturbation.
- The contact pass (`contact_target_element_group`,
  `contact_target_geometry`) runs on one thread: each contacter uses the
  node forces of the contacters before it.

## Fixed (2026-12-07)

- `node_mass`, `node_damping` and `node_stiffness` were also applied to
  the next nodes without such a record (also with one thread). Each node
  now gets only its own record.
- `node_support_edge_normal_force` is correct with several threads (it
  was single-thread only).
- Contact between bodies that are targets of each other gave other
  results with several threads.
- A `post_point` on a face shared by two elements takes the
  lowest-numbered element, as with one thread.
- `mesh_activate_gravity_time` with several threads could crash
  (segmentation fault) in the first step; fixed.
- Speed: the worker threads are now started once per run instead of once
  per element sweep or solver iteration. Results are unchanged; large
  models gain from several threads, very small models can still run
  faster on one thread.

## Example

```
processors 4
```

Tests (`validation-suite/test-2026`): `node_mass_per_node_threads1` /
`_threads4`, `support_edge_normal_force_threads1`,
`contact_both_targets_threads1`, `force_point_threads1`.

## Differences with the Professional version

The Professional default runs on every CPU (DIVERGENCES PROC-MAX); its
multithread results were not compared.
