# data_family

The time-gated data records `data_activate` and `data_delete`, the input filter `data_ignore`, the data-related aliases, `control_solver_bicg_stop` and the `print_mesh_dof` dump.

**Status:** complete

## Description

`data_activate` and `data_delete` are the time-gated versions of [control_data_activate](control_data_activate.md)
and `control_data_delete`. They are not tied to a control index: `data()` in `data.cc`, called from `step_start()`
in `top.cc` at the start of every step, evaluates them when the current time has reached the time of the
`data_activate_time` or `data_delete_time` record of the same index. The time used is the end-of-step time, so
a gate at 0.1 already acts in the step that ends at 0.1. Without the time record the gate time is 0, so the
record acts from the first step.

- `data_activate` lists one or more data item names followed by a switch. With `-no` the program deletes every
  active record of the listed data items; the data items are given as negative record names, for example
  `-bounda_force`. Any other switch does nothing.
- `data_delete` takes a data item name followed by an index, by a range `-ra ... -ra`, or by `-all`. It deletes
  the record at that index, the records in the range or all records of the item. For `-node` and `-element` the
  nodes or elements are deleted together with their records. Unlike `control_data_delete` it has no geometry
  form.

`data_ignore` skips input records. The record is read in `input()` in `input.cc` while the input file is
processed, so it must appear before the records it ignores. Every record whose keyword is the listed data item
is skipped: the program consumes its values and continues at the next keyword.

The data-related aliases are resolved in `db_number()` in `database.cc`:

| Alias | Stored record |
|---|---|
| `control_solver` | `control_options_solver` |
| `control_solver_bicg_error` | `control_options_solver_bicg_error` |
| `axisymmetric` | `group_axisymmetric` |
| `bounda_print_mesh_dof*`, `control_print_mesh_dof*` | `print_mesh_dof*` (the suffix is kept, so `_geometry` works) |

`control_solver_bicg_stop` sets what the iterative Bi-CG solver does when it does not converge. The routine
`solve_iterative_bicg()` in `so_bicg.cc` reads, last one wins: `solver_bicg_stop`, then
`control_solver_bicg_stop` at index 0, then `control_solver_bicg_stop` at the running control index.

- `-yes` is the default. A solve that reaches the iteration limit, or breaks down, is retried with a direct
  solver: first SuperLU, then a band LU. When the retry succeeds the run continues with a warning; when the
  retry also fails the run stops with an error.
- `-no` keeps the current solution and continues with a warning, both at the iteration limit and at a
  breakdown.

`print_mesh_dof` writes a dump of the mesh at the first evaluation of `data()` in `data.cc`. Each line holds a
node number, the node coordinates of the start mesh (`node_start_refined`) and the `node_dof` values at the
positions listed in the record. The dump goes to `print_mesh_dof.dat`.

## Syntax

```
data_activate          index  -data_item_0 [-data_item_1 ...] -no|-yes
data_activate_time     index  time
data_delete            index  -data_item  record_index
data_delete            index  -data_item  -ra -from a -to b [-step s] -ra
data_delete            index  -data_item  -all
data_delete_time       index  time
data_ignore            -data_item
control_solver_bicg_stop index switch
solver_bicg_stop       switch
print_mesh_dof         position_0 [position_1 ...]
print_mesh_dof_geometry -geometry_name geometry_index
```

The record definitions are in `db_records_initialize()` in `db_records.cc`:

- `data_activate` and `data_delete`: INTEGER, variable length, CONTROL class, indexed.
- `data_activate_time` and `data_delete_time`: DOUBLE PRECISION, one value, CONTROL class, indexed; each
  requires the corresponding `data_activate` or `data_delete` record at the same index.
- `data_ignore`: INTEGER, one value, no index, CONTROL class. A second `data_ignore` record in the same input
  stops the run.
- `control_solver_bicg_stop`: INTEGER, one value, CONTROL class, indexed.
- `solver_bicg_stop`: INTEGER, one value, no index.
- `print_mesh_dof`: INTEGER, variable length, no index, PRINT class.
- `print_mesh_dof_geometry`: INTEGER, two values, no index, PRINT class.

`control_solver_bicg_restart`, `control_solver_matrix_save`, `control_solver_pardiso_ordering` and
`control_solver_pardiso_out_of_core` are registered as INTEGER CONTROL records of one value but have no
behaviour. `print_mesh_dof_values` is registered as a DOUBLE PRECISION record of variable length and is not
read either.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Index of the record. `data_activate_time` and `data_delete_time` use the index of their `data_activate` or `data_delete` record. |
| `-data_item_0 ...` | Data items to act on or to ignore, written as negative record names, for example `-bounda_force` or `-bounda_time`. |
| `switch` | For `data_activate`: `-no` deletes the records of the listed items; `-yes` does nothing. For `control_solver_bicg_stop` and `solver_bicg_stop`: `-yes` (default) stops when the iterative solver fails and the direct retry fails; `-no` continues with the current solution. |
| `time` | Time at which the `data_activate` or `data_delete` record of the same index starts to act, in time units. Default 0. |
| `record_index` | Index of the record to delete. |
| `-ra -from a -to b [-step s] -ra` | Index range to delete, with an optional step, see `range_expand()` in `range.cc`. |
| `-all` | Delete all records of the data item. |
| `position_i` | Position in the `node_dof` record to add to the dump, counted from 0. |
| `-geometry_name geometry_index` | Geometry record and its index; only nodes inside that geometry are written to the dump. |

## Example

```tochnog
(
A bar pulled by a boundary force that data_activate disables at
t = 0.15 through data_activate_time. The force acts in the first
step and is deleted before the second. The target checks that
displacement is 0.
)
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0
node 2 1
element 1 -bar2 1 2
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
bounda_dof 0 1 -velx -disx
bounda_time 0 0.
bounda_force 1 2 -velx
bounda_time 1 0. 1. 100. 1.
data_activate 0 -bounda_force -no
data_activate_time 0 0.15
control_timestep 0 0.1 0.2
target_item 0 -node_dof 2 -disx
target_value 0 0. 1.e-9
end_data
```

The target passes: the gate time 0.15 is compared with the end-of-step time, so the first step (ending at
0.1) runs with the force of 1 and the record is deleted before the second step (ending at 0.2); `disx` of
node 2 is 0 at the end. The printed database no longer holds the `bounda_force` record.

## Output

`print_mesh_dof` writes `print_mesh_dof.dat`, one line per selected node: node number, the `ndim`
coordinates and the requested `node_dof` values.

## Notes

- `data_activate` with `-yes`, and `control_data_activate` with `-yes`, do nothing in the GNU: input records are
  active by default and the deletion is destructive.
- Give `print_mesh_dof` at least one position. An empty `print_mesh_dof` record stops the run with "Error
  detected for data item : print_mesh_dof".
- The positions of `print_mesh_dof` are positions in `node_dof`. A negative dof label in the record is looked
  up in the dof label table, which is not loaded at the point where the dump is written, so a label prints no
  value; use the position numbers, with 0 for the first value.
- `print_mesh_dof` is written once per run.
- `control_solver_bicg_stop` has one value per control index. The index-0 record is used for every control
  index; a record at the running index overrules it.
- `data_activate` and `data_delete` run at the start of every step in `data()` in `data.cc`. `data_ignore` and
  the aliases are handled in `input()` in `input.cc` and `db_number()` in `database.cc`.

## Differences with the Professional version

- The GNU reads `control_solver_bicg_stop` at the index of the running control index, after the index-0
  record. The Professional reads only the index-0 record for every control index. Id: `C13`, see
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [control_data_activate](control_data_activate.md)
- [control_print_mesh_dof](control_print_mesh_dof.md)
- [solver](solver.md)

## History

- The iterative solver retries a failed solve with a direct solver (SuperLU, then band LU); a breakdown is no
  longer reported as success (A+B solver fix, 2026-08-28).
- `print_mesh_dof`, its geometry restriction and the solver and axisymmetric aliases were added in Sprint 9.
