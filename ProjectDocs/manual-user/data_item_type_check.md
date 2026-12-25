# data_item_type_check

The rule that a record which names another data item at run time must name a DOUBLE PRECISION record.

**Status:** complete

## Description

Some records name another data item that the program reads while the calculation runs: a data item name, its
index and often a value number inside it. Those features work on floating-point values, so the named item must
be a DOUBLE PRECISION record, for example `node`, `node_dof`, `node_rhside`, `post_point_dof` or
`element_truss_force`.

When the named item is an INTEGER record, for example `node_bounded` or `element_group`, the run stops with an
error instead of reading the integer values as doubles.

For `post_node`, `post_integrate`, `control_repeat_save`, `control_repeat_until_item` and
`control_print_element` the run prints three error lines: the explanatory line, the data item line and the
record line. For `post_node` at index 0:

```
Error: a DOUBLE PRECISION data item is required here, not the INTEGER item: node_bounded
Error detected for data item : post_node
Error detected for record : 0
```

`db_error()` in `database.cc` prints the `Error detected for data item` line and, for an indexed record, the
`Error detected for record : <index>` line. `post_error_item` and `change_dataitem` print those two lines,
without the explanatory `Error: a DOUBLE PRECISION data item is required here` line.

## Syntax

```
post_node                  index  data_item_name -sum|-average|-moment selector
post_integrate             index  data_item_name data_item_index number
post_error_item            index  data_item_name data_item_index number
change_dataitem            index  data_item_name data_item_index number ... -use|-add
control_repeat_save        index  data_item_name data_item_index number ...
control_repeat_until_item  index  start criterium data_item_name data_item_index number
control_print_element      index  data_item_name
```

The data item name is written as a negative record name, for example `-node_rhside`. All these records are
INTEGER records; the name of the data item they refer to is an INTEGER value that the program translates to a
record number. The record definitions are in `db_records_initialize()` in `db_records.cc`.

The check is made in the routine that reads the named item:

| Record | Routine |
|---|---|
| `post_node` | `post()` in `post.cc` |
| `post_integrate` | `post_integrate()` in `post.cc` |
| `post_error_item` | `error()` in `error.cc` |
| `change_dataitem` | `data()` in `data.cc` |
| `control_repeat_save` | `control_repeat_save_data()` in `repeat.cc` |
| `control_repeat_until_item` | `repeat()` in `repeat.cc` |
| `control_print_element` | `print_element()` in `print_el.cc` |

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Index of the record. |
| `data_item_name` | Negative record name of the data item to read. It must be a DOUBLE PRECISION record. |
| `data_item_index` | Index of the named record. |
| `number` | Value number inside the named record, or a negative dof label. |

## Example

```tochnog
(
The valid form: post_node names node_rhside, a DOUBLE PRECISION record,
and sums it over all nodes.
)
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
element_group 1 0
group_type 0 -materi
group_materi_elasti_young 0 100.
group_materi_elasti_poisson 0 0.
group_materi_memory 0 -total_linear
bounda_dof 10 -ra 1 3 -ra -velx
bounda_time 10 0.
bounda_dof 11 1 -vely
bounda_time 11 0.
bounda_force 12 -ra 2 4 -ra -velx
bounda_time 12 5.
post_node 0 -node_rhside -sum -all
control_timestep 10 1. 1.
end_data
```

The run exits normally and stores the sum in `post_node_result`. With `post_node 0 -node_bounded -sum -all` the
same input stops with the three error lines shown above.

## Output

The records that pass the check write their results as usual: `post_node` to `post_node_result`,
`post_integrate` to `post_integrate_result`, `post_error_item` to `post_error_result`.

## Notes

- `post_error_item` and `change_dataitem` check the same condition in `error()` in `error.cc` and in `data()`
  in `data.cc`; they stop with the data item and record lines, without the explanatory
  `Error: a DOUBLE PRECISION data item is required here` line.
- An invalid name in one of these records leaves the stored records unchanged; the run stops at the check.

## Differences with the Professional version

- On an INTEGER record the Professional returns zeros for `post_node` and `post_integrate`, and stops on
  `control_repeat_save` with `Error detected for data item : node_bounded`. The GNU stops with an input error
  in every case. Id: `C54-TYPE`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [post_node](post_node.md)
- [control_repeat_save](control_repeat_save.md)

## History

- Before the type check, an INTEGER record named in one of these records was read into a one-value scratch
  buffer, so the integer values beyond the first overwrote memory. The check is input error since `C54`
  (2026-10-17).
