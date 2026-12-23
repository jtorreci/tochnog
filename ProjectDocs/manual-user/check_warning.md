# check_warning

Suppresses the warning messages printed through `pri()` when set to `-no`.

**Status:** complete

## Description

`check_warning -no` suppresses the warning messages printed by Tochnog: the
messages whose text contains `Warning`. With `-yes` (the default) the
warnings are printed.

The switch only affects the output, not the calculation. Features that print
their warnings through `pri()` honor it automatically, for example
[check_element_shape](check_element_shape.md).

## Syntax

```
check_warning -no
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `-yes` | Keep the warning messages (default). |
| `-no` | Suppress messages whose text contains `Warning`. |

## Example

A distorted `-quad4` element whose distortion warning would exceed the
tolerance, with the warning switched off:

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

With `check_warning -no` the distorted-shape warning is not printed; the run
completes with `CPU time` and no warning line. With `check_warning -yes`, or
without this record, the same input prints `Warning: element with distorted
shape, ...`.

## Output

With `-no`, warning lines printed through the single-string `pri()` overload
are omitted from the standard output.

## Notes

- The filter is a case-sensitive substring test on the text `Warning`,
  applied only to messages printed as a single string through
  `pri( const char * )` in `pri.cc`. Messages printed through the two-argument
  `pri( name, value )` overloads, and messages written directly to the
  standard output, are not filtered. For example the warnings of
  [check_data](check_data.md) and the diagonal warning of
  [check_solver](check_solver.md) are written directly and still appear.
- `warning` in lower case is not suppressed.
- The same mechanism for errors is [check_error](check_error.md).

## Differences with the Professional version

No known differences.

## See also

- [check_error](check_error.md)
- [check_element_shape](check_element_shape.md)
- [check_data](check_data.md)
- [check_solver](check_solver.md)
