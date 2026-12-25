# multithread_correctness

A run with several threads gives the result of a one-thread run up to round-off.

**Status:** complete

## Description

The element loop, the post nodes and the iterative solver run on the threads selected by `processors` or `options_processors`, or by `processors_maximum` when no thread count is given. Their partial sums are added in a different order than in a one-thread run, so the last digits of the results can change, typically by a relative 1e-12.

A model that amplifies round-off can drift further: a singular system (for example a free rotation solved by the SuperLU fallback), a plastic collapse (a Mohr-Coulomb footing near failure), automatic time stepping. This is not a thread error; the same model changes in the same way under any other small perturbation. For a run whose last digits must not depend on the machine, use `processors 1` or `TOCHNOG_OPTIONS_PROCESSORS=1`.

The contact pass `parallel_contact()` in `contact.cc` runs on one thread: each contacter uses the node forces of the contacters before it.

## Syntax

The page describes a property of any model; there is no record of its own. The thread count is set by these records:

```
processors nthread
options_processors nthread
processors_maximum switch
```

- `processors` is the Professional name of `options_processors`. Both store the number of threads in `OPTIONS_PROCESSORS` (INTEGER, one value, no index) in `db_records_initialize()` in `db_records.cc`; see [processors](processors.md).
- `processors_maximum` (INTEGER, one value, no index) sets the thread count to every CPU available to the process when no `processors` record is given; see [processors_maximum](processors_maximum.md).

`top()` in `top.cc` sets the thread count, caps it at `MTHREAD` (64) and sets it to one when `group_user_umat` is active. The thread pool is in `sysposix.cc`; the element loop is `element_loop()` in `elem.cc`, the post passes are in `post.cc` and the iterative solver is in `so_bicg.cc`.

## Parameters

None.

## Example

```tochnog
(
One quad4 run with two threads: processors sets the number of threads.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
geometry_line 1 0 0 1 0 0.01
geometry_line 2 0 0 0 1 0.01
geometry_line 3 0 1 1 1 0.01
bounda_dof 0 -geometry_line 1 -vely
bounda_dof 1 -geometry_line 2 -velx
bounda_dof 2 -geometry_line 3 -vely
bounda_time 2 0 0 1 0.02
control_timestep 0 0.1 0.2
processors 2
end_data
```

The `.dbs` file records `options_processors 2`; the result equals the one-thread result up to the last digits.

## Notes

- Each node gets only its own `node_mass`, `node_damping` and `node_stiffness` record.
- `node_support_edge_normal_force` is accumulated correctly with several threads.
- Contact between two bodies that are targets of each other gives the result of a one-thread run, because the contact pass is serial.
- A `post_point` on a face shared by two elements takes the lowest-numbered element.
- The threads are started once per run and kept alive between parallel regions.
- The CSR products of the iterative solver run on the threads only when the matrix holds at least `BICG_CSR_PARALLEL_NNZ` (200000) entries; a smaller matrix is multiplied on one thread.
- The results of the Professional version with several threads have not been compared.

## Differences with the Professional version

- `geometry_moving` excavation runs with several threads; the Professional stops with an error unless `processors_maximum -no`. Id: `GEOMETRY-MOVING-THREADS`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [processors](processors.md)
- [processors_maximum](processors_maximum.md)
- [geometry_moving](geometry_moving.md)

## History

- Thread-safe per-node `node_mass` / `node_damping` / `node_stiffness`, `node_support_edge_normal_force`, mutual-target contact, `post_point` on a shared face, `mesh_activate_gravity_time`, the serial contact pass and the persistent thread pool (`F6`, 2026-12-07).
- An input error inside the element loop now exits with the error message (`C165`, 2026-12-08).
