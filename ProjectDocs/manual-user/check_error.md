# check_error

Suppresses messages that `pri()` prints as errors and skips the truss memory compatibility checks when set to `-no`.

**Status:** complete

## Description

`check_error -no` changes two things. First, `pri( const char * )` in `pri.cc`
drops a message whose text contains the substring `Error` (case sensitive).
Second, the compatibility checks of `group_truss_memory` in `truss.cc` are
skipped: `-updated` and `-updated_linear` are rejected when
`materi_displacement` is initialised, and `-total` and `-total_linear` are
rejected when it is not. With `-yes` (the default) the messages are printed and
the compatibility checks run.

The switch changes only the output and those two checks: a fatal error still
stops the run with exit status 1.

## Syntax

```
check_error -no
```

`check_error` is an `INTEGER` record of length 1 without an index
(`db_records.cc`). `top.cc` reads it into `check_error` with a default of `-yes`
(`init_state.h`).

## Parameters

| Parameter | Meaning |
|---|---|
| `-yes` | Print error messages and run the `group_truss_memory` compatibility checks (the default). |
| `-no` | Drop single-string `pri()` messages containing `Error` and skip those compatibility checks. Any value other than `-no` keeps both. |

## Example

A truss model with `materi_displacement` and an `-updated_linear` truss
memory. Without the switch this stops with an error; with `check_error -no` the
compatibility check is skipped and the run completes:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
end_initia
node 1 0 0
node 2 1 0
element 1 -truss 1 2
group_type 0 -truss
group_truss_area 0 1.
group_truss_elasti_young 0 1.
group_truss_memory 0 -updated_linear
check_error -no
bounda_dof 0 1 -velx
bounda_time 0 0 0 1 0
bounda_dof 1 2 -vely
bounda_dof 2 2 -vely
bounda_time 1 0 0 1 0
bounda_time 2 0 0 1 0
control_timestep 0 1 1
end_data
```

The run completes with `CPU time` and exit status 0 instead of stopping with
`Error: group_truss_memory -updated or -updated_linear is not allowed when
materi_displacement is initialised ...`.

## Output

With `-no`, a message passed as a single string to `pri( const char * )` is
omitted when its text contains `Error`. Other messages are not affected.

## Notes

- The filter is in `pri( const char * )` in `pri.cc` and tests the
  case-sensitive substring `Error`.
- The other `pri` overloads, for example the two-argument
  `pri( const char *, const char * )` used by `db_error()`, do not test the
  filter. Messages written directly with `tn::out()` are not filtered either:
  the duplicate-node error of [check_element_node](check_element_node.md), the
  NaN error of [check_nan](check_nan.md), the diagonal warnings of
  [check_solver](check_solver.md), and the [check_data](check_data.md) and
  [check_used](check_used.md) reports still appear.
- The `group_truss_memory` checks are in `truss()` (`truss.cc`) and run only
  when `check_error` is not `-no`.
- A fatal error still stops the run with exit status 1; see
  [error_exit_output](error_exit_output.md).
- Warnings have their own switch, [check_warning](check_warning.md).

## Differences with the Professional version

None known.

## See also

- [check_warning](check_warning.md)
- [error_exit_output](error_exit_output.md)
- [check_element_node](check_element_node.md)
- [check_nan](check_nan.md)
