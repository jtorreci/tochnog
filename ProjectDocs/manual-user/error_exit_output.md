# error_exit_output

What Tochnog writes and returns when an error stop happens.

**Status:** complete

## Description

When the program stops on an error it returns exit status 1; a run that ends
normally returns 0. Depending on how the stop is raised, the program writes the
current database and a pair of GiD files with the error base name:

- A direct fatal stop (`tn::fatal( TN_EXIT_STATUS )`, for example `db_error()`
  for an unknown or invalid record, the duplicate-node stop of
  [check_element_node](check_element_node.md) or the NaN stop of
  [check_nan](check_nan.md)) does not write a database snapshot. The run
  boundary in `tn_run.cc` calls `exit_gid_error_print()` (`miscel.cc`), which
  writes `<name>_error_flavia.msh` and `<name>_error_flavia.res` when the GiD
  database is ready.
- A stop through `exit_tn_on_error()` (`miscel.cc`) prints the `Last routines:`
  stack, the last node and the last element, writes the complete database to
  `<name>.dbs` (`print_database( -1, VERSION_NORMAL, -EVERYTHING )`) and then
  the GiD error files. Examples are the illegal poisson ratio of
  `check_elasti_poisson()` (`check.cc`) and the `group_truss_memory`
  compatibility checks in `truss.cc`.

`exit_gid_error_print()` writes the GiD error files fresh through
`print_gid( -YES, -1 )`; `print_gid_6()` (`print_g6.cc`) uses the file base
`<name>_error` and always writes the mesh. When the start geometry does not
exist yet, `exit_gid_geometry_fill()` supplies `node_start_refined` from the
input `node` coordinates and sets `node_dof` and `node_dof_start_refined` to
zero, so an input check that stops before the initialisation prints the input
mesh with zero dofs.

The regular `<name>.flavia.msh` and `.res` files of the calculation are not
reused; when they exist they keep the prints of the calculation.

## Syntax

No record. Every error stop behaves this way: exit status 1 for an error stop,
0 for a normal end.

## Parameters

None.

## Example

A valid 3D model:

```tochnog
echo -no
number_of_space_dimensions 3
materi_velocity
materi_stress
end_initia
node 1 0 0 0
node 2 1 0 0
node 3 0 1 0
node 4 1 1 0
node 5 0 0 1
node 6 1 0 1
node 7 0 1 1
node 8 1 1 1
element 1 -hex8 1 2 3 4 5 6 7 8
group_type 0 -materi
group_materi_elasti_young 0 1
group_materi_elasti_poisson 0 0.3
group_materi_memory 0 -updated_linear
bounda_dof 0 1 -velx
bounda_dof 1 2 -velx
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0
control_timestep 0 1 1
end_data
```

This input finishes with `CPU time`, exit status 0 and the regular
`<name>.dbs` and `<name>.flavia.*` files. Changing
`group_materi_elasti_poisson 0 0.3` to `0 0.5` produces the illegal-poisson
error stop described under Notes.

## Output

- Exit status 1.
- `<name>_error_flavia.msh` and `<name>_error_flavia.res` for a non-1D stop
  whose GiD database is ready (GNU GiD layout: mesh and the state at the stop).
- `<name>.dbs` with the complete database for a stop through
  `exit_tn_on_error()`.
- The error message of the stopping routine on standard output or in `tn.log`.

`<name>` is the base name of the input file, the part before its first dot.

## Notes

- No `<name>_error_flavia.*` files are written when: the model is 1D
  (`print_gid_6()` returns at once when `ndim == 1`; the GNU has no GiD output
  for 1D at all); the stop happens in the initialisation part before `input()`
  sets `print_gid_error_db_ready` (after `db_initialize()`); no `node` record
  exists yet (`exit_gid_error_print()` skips when `max_node_exists()` is false,
  for example on a data-part error before the first `node`); the stop happens
  inside a parallel element loop (`ini.parallel_active`); the stop is a failed
  `target_item` / `target_value` check or an inactive target data item at the
  end of a normal run (`exit_tn()` clears `print_gid_error_db_ready` before the
  target loop, see [check_target](check_target.md)); or the database print of
  the stop itself fails first.
- Example of an illegal input value: `group_materi_elasti_poisson 0 0.5`. With a
  model like the example above (no `materi_displacement`) the stop prints
  `Error, illegal poisson ratio detected.` and
  `group_materi_elasti_poisson index : 0`, exits with status 1, and writes
  `<name>.dbs` plus `<name>_error_flavia.msh` / `.res` with zero dofs. When
  `materi_displacement` is initialised instead, `print_database()` in the stop
  path calls `element_intpnt_set()` (`polynom.cc`), which reads `node_dof`
  before the start geometry exists; the run then also prints
  `Error detected for data item : node_dof` and
  `Error detected for record : 1`, and writes neither `<name>.dbs` nor the
  error GiD files.
- A direct fatal stop writes no `<name>.dbs`; a stop through
  `exit_tn_on_error()` does, and its dump holds every record of the database,
  internal records included.
- The error message itself follows [check_error](check_error.md):
  `check_error -no` drops only single-string `pri()` messages that contain
  `Error`.
- Implementation: `exit_tn_on_error()`, `exit_gid_error_print()`,
  `exit_gid_geometry_fill()`, `exit_gid_geometry_ready()` and `exit_tn()` in
  `miscel.cc`; `print_gid()` in `print_gi.cc`; `print_gid_6()` in `print_g6.cc`;
  the run boundary `run_once()` and `fatal_boundary()` in `tn_run.cc`.
- The error print never writes or appends to the regular `<name>.flavia.*`
  files.

## Differences with the Professional version

- The GNU exits with status 1 on an error stop; the Professional exits with
  status 0. See `ERROR-EXIT-STATUS` in
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- The GNU also writes `<name>.dbs` for a stop through `exit_tn_on_error()`,
  where the Professional writes none. The GNU omits the GiD error files for 1D
  models, for stops before the GiD database is ready or before any `node` record
  exists, in a parallel element loop, and for a failed target check; the
  Professional writes
  `<name>_error_flavia.msh` / `.res` for its error stops. See
  `ERROR-EXIT-PRINT` in [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- The content of the GiD error files follows the GNU GiD writer, not the
  Professional layout.

## See also

- [check_error](check_error.md)
- [check_element_node](check_element_node.md)
- [check_nan](check_nan.md)
- [check_target](check_target.md)
