# check_error

Suppresses the error messages printed through `pri()` when set to `-no`.

**Status:** complete

## Description

`check_error -no` suppresses the error messages that Tochnog prints: the
messages whose text contains `Error`. It is useful when probing variations of
an input file without the usual error lines in the output.

The switch only suppresses the message, not the behaviour: a fatal error
still stops the run with exit status 1. With `-yes` (the default) the error
messages are printed.

## Syntax

```
check_error -no
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `-yes` | Keep the error messages (default). |
| `-no` | Suppress messages whose text contains `Error`. |

## Example

A complete elastic model with the error messages suppressed:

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
node 4 1 1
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
check_error -no
end_data
```

The model has no error; the run completes with `CPU time` and no message.

## Output

With `-no`, error lines printed through the single-string `pri()` overload
are omitted from the standard output.

## Notes

- The filter is a case-sensitive substring test on the text `Error`, applied
  only to messages printed as a single string through `pri( const char * )`
  in `pri.cc`. Messages printed through the two-argument `pri( name, value )`
  overloads, and messages written directly to the standard output, are not
  filtered. For example the duplicate-node error of
  [check_element_node](check_element_node.md) and the NaN error of
  [check_nan](check_nan.md) are written directly and still appear.
- The run still stops wherever the error is fatal.
- The same mechanism for warnings is [check_warning](check_warning.md).

## Differences with the Professional version

No known differences.

## See also

- [check_warning](check_warning.md)
- [error_exit_output](error_exit_output.md)
- [check_element_node](check_element_node.md)
- [check_nan](check_nan.md)
