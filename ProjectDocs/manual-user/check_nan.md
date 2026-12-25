# check_nan

Stops the run when a NaN appears in `node_dof` after a step.

**Status:** complete

## Description

`check_nan -yes` inspects the nodal dof values (`node_dof`) and stops the run
when one of them is NaN (not a number). The scan runs in `step_close()`
(`top.cc`) after every converged time step, after the prints of the step, and at
the end of a control index that has no `control_timestep`. A NaN usually means
that the solution diverged or that the input produced an invalid value. The
check is off by default.

## Syntax

```
check_nan -yes
```

`check_nan` is an `INTEGER` record of length 1 without an index
(`db_records.cc`). `top.cc` reads it with the default `-no` (`init_state.h`).

## Parameters

| Parameter | Meaning |
|---|---|
| `-yes` | Scan `node_dof` in every `step_close()` and stop at the first NaN. |
| `-no` | Do not scan (the default). Only the exact value `-yes` enables the check. |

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

The solution stays finite, so the run completes with `CPU time` and exit
status 0.

## Output

When a NaN appears in `node_dof`:

```
Error: NAN detected in node_dof of node <inod> dof <iuknwn>.
The solution may have diverged.
```

and the run stops with exit status 1.

## Notes

- Implementation: `check_nan_results()` in `check.cc`, called at the end of
  `step_close()` in `top.cc` when `check_nan` is `-yes`.
- The routine visits every active node and the `nuknwn` values of its
  `node_dof`, testing `x != x`. `<inod>` is the node record index and
  `<iuknwn>` is the position in the node's dof vector (`dof_label` order,
  including the interpolation components), counted from 0.
- Only `node_dof` is scanned; `element_dof` and `element_intpnt_dof` are not
  checked.
- Both lines are written with `tn::out()` and the stop is
  `tn::fatal( TN_EXIT_STATUS )`, so `check_error -no` does not hide them. The
  error GiD files are written when the GiD database is ready, and no
  `<name>.dbs` snapshot is made; see [error_exit_output](error_exit_output.md).

## Differences with the Professional version

None known.

## See also

- [check_target](check_target.md)
- [check_error](check_error.md)
- [check_element_node](check_element_node.md)
- [error_exit_output](error_exit_output.md)
