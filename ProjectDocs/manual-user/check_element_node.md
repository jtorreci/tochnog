# check_element_node

Stops the run when an element lists the same node more than once.

**Status:** complete

## Description

`check_element_node` compares the nodes in the connectivity of every active
element when the data part ends. If one element lists the same node number
twice, the program prints an error that names the element and exits with status
1. The check is on by default; disable it with `check_element_node -no` when an
input uses a repeated node on purpose.

## Syntax

```
check_element_node -yes
```

`check_element_node` is an `INTEGER` record of length 1 without an index
(`db_records.cc`). `input.cc` reads it with a local default of `-yes` when the
record is absent.

## Parameters

| Parameter | Meaning |
|---|---|
| `-yes` | Enable the duplicate-node check (the default). |
| `-no` | Skip the check. Any value other than `-no` enables it. |

## Example

A complete elastic model with the duplicate-node check enabled:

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
check_element_node -yes
end_data
```

The element has four different nodes, so the run completes with `CPU time` and
exit status 0.

## Output

When an element lists a node twice, the run prints on standard output:

```
Error: element <ielem> has duplicate nodes.
```

and stops with exit status 1. `<ielem>` is the index of the element record, not
a node number.

## Notes

- Implementation: `check_element_node()` in `check.cc`, called from `input()`
  in `input.cc` right after `end_data`, after `groundflow_phreatic_only_apply()`
  and `strain_volume_setup()` and before the other end-of-input checks.
- The routine visits every active element, reads its node list, and compares
  each pair of nodes in that list.
- The message is written with `tn::out()`, not through `pri()`, so
  `check_error -no` does not hide it. The stop is a direct
  `tn::fatal( TN_EXIT_STATUS )`: the error GiD files
  `<name>_error_flavia.msh` and `<name>_error_flavia.res` are written when the
  GiD database is ready, and no `<name>.dbs` snapshot is made; see
  [error_exit_output](error_exit_output.md).

## Differences with the Professional version

None known.

## See also

- [check_element_shape](check_element_shape.md)
- [check_error](check_error.md)
- [error_exit_output](error_exit_output.md)
