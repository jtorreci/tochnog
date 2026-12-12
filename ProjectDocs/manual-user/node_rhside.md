# node_rhside

## Description

`node_rhside` is the nodal right-hand side of the last element loop of a
step, printed in the database (`.dbs`) per node and per principal unknown,
and summed or averaged with `post_node ... -node_rhside`.

- Velocity (and the other solved) components: the residual of the
  equations, so at a prescribed node the reaction force.
- Recovered material components (stress, total / elastic / plastic
  strain, the per-model plastic strains, `materi_plasti_kappa`,
  `materi_plasti_f`, `materi_work`): the recovery numerator, the sum over
  the adjacent elements of their nodal values. With the usual element
  rules this is the nodal value times the number of adjacent elements
  (a node shared by 4 quad4 elements reports 4 times its strain).

## Why it is useful

The reaction forces of prescribed nodes (`post_node -node_rhside -sum`
over an edge) and the recovered nodal fields are read from the same
record; the recovered components match the Professional's report.

## Example

```
materi_strain_total
...
post_node 1 -node_rhside -sum -object
```

`post_node_result 1` holds the reaction force on `object` (velocity
components) and the summed recovery numerators of the strain and stress
components over its nodes.

## Differences with the Professional version

None known for the recovered components since C182 (2026-12-11): before,
the GNU reported about 0 in the strain, f and work components (the
residual of its incremental nodal update). The matching denominator is
printed as [node_lhside](node_lhside.md) since C184 (2026-12-12).
