# check_warning

Suppresses warning messages printed through `pri()` when set to `-no`.

**Status:** complete

## Description

`check_warning -no` makes `pri( const char * )` in `pri.cc` drop a message whose
text contains the substring `Warning` (case sensitive). With `-yes` (the
default) the messages are printed. The switch changes only the output, not the
calculation; records that print through a single-string `pri()` call honour it,
for example [check_element_shape](check_element_shape.md).

## Syntax

```
check_warning -no
```

`check_warning` is an `INTEGER` record of length 1 without an index
(`db_records.cc`). `top.cc` reads it into `check_warning` with a default of
`-yes` (`init_state.h`).

## Parameters

| Parameter | Meaning |
|---|---|
| `-yes` | Keep the warning messages (the default). |
| `-no` | Drop single-string `pri()` messages containing `Warning`. Any value other than `-no` keeps them. |

## Example

A distorted `-quad4` element with the shape warning switched off:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 2.0 1.5
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 1
group_materi_elasti_poisson 0 0
group_materi_memory 0 -total_linear
bounda_dof 0 1 -velx
bounda_dof 1 3 -velx
bounda_dof 2 1 -vely
bounda_dof 3 2 -vely
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0
bounda_time 2 0 0 1 0
bounda_time 3 0 0 1 0
control_timestep 0 1 1
check_element_shape 0.01
check_warning -no
end_data
```

The distorted-shape warning is not printed; the run completes with `CPU time`
and exit status 0. Without `check_warning -no` the same input prints
`Warning: element with distorted shape, distortion=0.164957 > factor=0.01`.

## Output

With `-no`, a message passed as a single string to `pri( const char * )` is
omitted when its text contains `Warning`. Other messages are not affected.

## Notes

- The filter is in `pri( const char * )` in `pri.cc` and tests the
  case-sensitive substring `Warning`; a lower-case `warning` is not filtered.
- The other `pri` overloads and messages written directly with `tn::out()` do
  not test the filter: the warnings of [check_data](check_data.md), the diagonal
  warnings of [check_solver](check_solver.md) and warnings printed as
  `pri( const char *, const char * )` still appear.
- The warning of [check_element_shape](check_element_shape.md) is printed
  through the single-string `pri()`, so it is hidden.
- Errors have their own switch, [check_error](check_error.md).

## Differences with the Professional version

None known.

## See also

- [check_error](check_error.md)
- [check_element_shape](check_element_shape.md)
- [check_data](check_data.md)
- [check_solver](check_solver.md)
