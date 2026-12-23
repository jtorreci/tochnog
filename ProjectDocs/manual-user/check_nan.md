# check_nan

Checks the nodal results for NaN values and stops when one is found.

**Status:** complete

## Description

`check_nan -yes` inspects the `node_dof` results for NaN (Not A Number). The
check runs at the end of every time step, after the step has been solved. If a
NaN is found, the run stops and reports the node and the dof slot. A NaN in
the solution usually means that the analysis diverged or that there is an
error in the input. It is a diagnostic tool, disabled by default.

## Syntax

```
check_nan -yes
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `-yes` | Enable the NaN check. The run stops at the first NaN in `node_dof`. |
| `-no` | Disable the check (default). |

## Example

A complete elastic model with the NaN check enabled:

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
check_nan -yes
end_data
```

The solution is finite, so the run completes with `CPU time` and no error.

## Output

When a NaN appears in `node_dof`:

```
Error: NAN detected in node_dof of node <inod> dof <iuknwn>.
The solution may have diverged.
```

followed by a stop with exit status 1.

## Notes

- Only `node_dof` is scanned; element results (`element_dof`) are not checked.
- The check runs in `step_close()` at the end of every step, so it sees the
  values of the step just solved.
- The message is written directly to the standard output; `check_error -no`
  does not suppress it.

## Differences with the Professional version

No known differences.

## See also

- [check_target](check_target.md)
- [check_error](check_error.md)
- [check_element_node](check_element_node.md)
