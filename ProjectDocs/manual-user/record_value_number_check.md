# Value number of a record (`post_integrate`, `post_error_item`, `change_dataitem`, `control_repeat_until_item`)

Several records name another record and one value inside it: a record
name, its index and a value number (0 is the first value, or a dof name
such as `-velx`). This page states which value numbers are accepted.

## Rule

The value number must lie inside the named record: from 0 to the number
of values of the record minus 1. Any other number stops the calculation
with

```
Error detected for data item : <record that names the value>
```

This holds for:

| Record | Syntax |
|---|---|
| `post_integrate index` | `post_integrate 0 -node 2 1` |
| `post_error_item index` | `post_error_item 0 -node 2 1` |
| `change_dataitem index` | `change_dataitem 20 -group_materi_elasti_young 0 0 -use` |
| `control_repeat_until_item index` | `control_repeat_until_item 10 10 -change -node 2 1` |

## Change (C209 T5, 2026-12-21)

Before, a number equal to the number of values (one past the last value)
was accepted by these four records: `post_integrate`, `post_error_item`
and `control_repeat_until_item` used an undefined value, and
`change_dataitem` changed nothing. It is now an input error like any other
illegal number. Valid input gives the same results as before.

A `change_dataitem` record must hold the data item name, its index, at
least one value number and the operat (`-use` or `-add`), so at least 4
values. A shorter record was accepted and read past its end (BACKLOG C217);
it is now an input error.

## Example

```
node 2 1 0
post_integrate 0 -node 2 2   ( node 2 has 2 values: 0 and 1 -> error )
```

## Differences with the Professional version

Not verified against the Professional (the case is an input error).
