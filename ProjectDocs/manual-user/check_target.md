# check_target

Controls whether a `target_item` / `target_value` pair that is not met stops the run or only writes a note.

**Status:** complete

## Description

`check_target` controls how the `target_item` / `target_value` records are
handled at the end of the calculation. Each pair names a data item, an index
and a member (or value number), and a wanted value with a tolerance. The
calculated value must lie in `wanted - tolerance ... wanted + tolerance`.

By default (`-yes`) an unmet target writes an error entry to `tn.log` and the
run stops with exit status 1. With `check_target -no` an unmet target is
downgraded to a Note in `tn.log` and the run completes. This is useful while
probing variations of an input file, when the analysis should finish although
the target is not met. A result that is `nan` never meets its target, because
the comparison is written so that a NaN is not inside the tolerance band.

## Syntax

```
check_target -no
```

Together with the checked records:

```
target_item <index> <data_item> <item_index> <member>
target_value <index> <value> <tolerance>
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `-yes` | An unmet target stops the run with an error in `tn.log` (default). |
| `-no` | An unmet target writes a Note to `tn.log` and the run continues. |

## Example

A complete elastic model whose target is deliberately not met, with the stop
disabled:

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
check_target -no
target_item 0 -node_dof 4 -disx
target_value 0 100. 1.e-6
end_data
```

The model has no load, so `disx` of node 4 is far from 100. The run still
completes with `CPU time`, and `tn.log` contains the Note line shown below.

## Output

With `-no`, an unmet target appends to `tn.log`:

```
Note in calculation with data file <file>.
Target value (check_target -no) not met for: <data_item> index <index> (wanted <value>).
```

With `-yes` (the default) the same situation writes an `Error in calculation
with data file <file>.` entry with the wanted and actual values to `tn.log`
and stops the run with exit status 1.

## Notes

- Only pairs with both `target_item` and `target_value` active at the same
  index are checked.
- The target check runs at the end of a normal run, before the `check_used`
  and `check_memory` reports.
- The comparison is written so that a `nan` result is never within the
  tolerance band and therefore never met.

## Differences with the Professional version

No known differences.

## See also

- [check_used](check_used.md)
- [check_memory](check_memory.md)
- [check_error](check_error.md)
- [error_exit_output](error_exit_output.md)
