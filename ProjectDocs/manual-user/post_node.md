# post_node

## Description

`post_node` sums or averages a nodal data item over a set of nodes
(manual Professional 6.947); with `-node_rhside -sum` it gives the total
reaction force on a boundary. The result goes to `post_node_result`
(same index), multiplied by [`post_node_factor`](post_node_factor.md).

## Usage

```
post_node index data_item operat nodes
```

| Parameter | Meaning |
|-----------|---------|
| `data_item` | A nodal DOUBLE PRECISION record (`-node_rhside`, `-node_dof`, ...). |
| `operat` | `-sum`, `-average`, or `-moment` (with `-node_rhside`: the moment around the origin). |
| `nodes` | A geometry entity (`-geometry_line 1`), `-all`, a node number, or a node range `-ra ... -ra` (`-ra 1 2 -ra`, `-ra -from 2 -to 9 -ra`). |

## Example

`validation-suite/test-2026/post_node_range1.dat`:

```
post_node 0 -node_rhside -sum -ra -from 2 -to 2 -ra
post_node 1 -node_rhside -average -ra 1 2 -ra
```

## Differences with the Professional version

- `-node_rhside -sum` on a model with `materi_strain_total`: the
  velocity and stress components equal the Professional 02-08-2026, the
  total (and plastic) strain components do not: about 0 in the GNU,
  small non-zero residuals in the Professional (BACKLOG C182, pending).

- None known. The node range form stopped the GNU with "Length too small
  of : post_node" until 2026-12-08 (BACKLOG C175); `-sum` / `-average`
  over a range, `-all`, a node number and a geometry point are equal to
  the Professional 02-08-2026.
