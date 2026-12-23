# check_element_node

Validates the mesh: no element may reference the same node more than once.

**Status:** complete

## Description

`check_element_node` verifies that no active element lists a node number
twice. It runs once, right after the data part is closed by `end_data`, before
the calculation starts. A duplicate node stops the run with an error that
names the offending element.

The check is active by default. Use `check_element_node -no` when duplicate
nodes are intentional, for example in a degenerate or periodic mesh.

## Syntax

```
check_element_node -yes
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `-yes` | Enable the duplicate-node check (default). A duplicate node stops the run. |
| `-no` | Disable the check; duplicate nodes are accepted. |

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

The mesh has no repeated node in its element, so the run completes with
`CPU time` and no error.

## Output

When an element lists a node twice, the run prints

```
Error: element <ielem> has duplicate nodes.
```

and stops with exit status 1.

## Notes

- The message is written directly to the standard output, not through
  `pri()`; `check_error -no` does not hide it, and the run still stops.
- The check looks at the connectivity of every active element, comparing each
  pair of nodes in the node list.

## Differences with the Professional version

No known differences.

## See also

- [check_element_shape](check_element_shape.md)
- [check_error](check_error.md)
- [error_exit_output](error_exit_output.md)
