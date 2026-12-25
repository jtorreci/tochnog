# control_mesh_keep_node

Deletes every node except those explicitly listed.

**Status:** complete

## Description

This record removes unlisted nodes and their node-class data. It does not rewrite element connectivity. Consequently, any retained element that references a deleted node has invalid connectivity; keep all nodes of every element needed by the subsequent calculation.

## Syntax

```
control_mesh_keep_node index node_0 [node_1 ...]
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer control index at which the selection is applied. |
| `node_n` | Integer number of a node to retain. At least one number is required. |

There is no default node list.

## Example

Remove an unused node while preserving the two nodes of a bar element.

```tochnog
echo -no
number_of_space_dimensions 1
end_initia
node 1 0.
node 2 1.
node 3 2.
element 1 -bar2 1 2
control_mesh_keep_node 0 1 2
end_data
```

Nodes 1 and 2 and their bar element remain; node 3 is deleted.

## Notes

The variable-length integer list is defined in `db_records.cc`; `mesh_delete_keep()` in `delete.cc` applies it.

## Differences with the Professional version

None known.
