# mpc_node_number

Constrains one degree of freedom of a node to a linear combination of degrees of freedom of other nodes.

**Status:** complete

## Description

`mpc_node_number` defines a multi point constraint between nodal degrees of freedom. The degree of freedom `dof_0` of node `node_0` is the slave; it must equal a weighted sum of the degrees of freedom of the master nodes:

```
dof_0(node_0) = factor_1 * dof_1(node_1) + factor_2 * dof_2(node_1) + factor_3 * dof_3(node_2) + ...
```

The factors come from the record `mpc_node_factor`, which has the same index and lists one factor per master degree of freedom in the order in which the masters are written. Factors that are not given are 1.

Use it to tie two parts of a model whose meshes do not match, to impose a periodic or a rigid relation between nodes, or to prescribe a degree of freedom from another one. The program itself writes records of this pair when it generates ties in `mpc_linear_quadratic`, `mpc_element_group`, `mpc_geometry` or `bounda_dof ... -veln`.

## Syntax

```
mpc_node_number <index> <node_0> <dof_0> [<node_1> <dof_1> ...] [<node_2> <dof_2> ...]
mpc_node_factor <index> <factor_1> [<factor_2> ...]
```

Both records have a variable length and the same index. The index is a free tie number. In `mpc_node_number` the first value after the index is the slave node and the second its degree of freedom; then each master node number is followed by all the degrees of freedom of that node that take part in the tie. In `mpc_node_factor` the factors follow in the same, flattened order.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Number of the tie. The records `mpc_node_number` and `mpc_node_factor` of one tie carry the same index. |
| `node_0` | Slave node. |
| `dof_0` | Constrained degree of freedom of the slave, a dof keyword such as `-velx`, `-vely` or `-temp`. |
| `node_1`, `node_2`, ... | Master nodes. A master node number must be positive. |
| `dof_1`, ... | Degree of freedom of the master node that precedes it, one dof keyword per value. All masters of a node follow its number. |
| `factor_1`, ... | Multiplication factor of the master degree of freedom at the same position in the flattened master list. Default 1. More factors than master degrees of freedom are ignored. |

A record with the slave only, `mpc_node_number <index> <node_0> <dof_0>`, is accepted: the slave is then held at zero.

## Example

A bar of two `-bar2` elements. `velx` of node 1 is prescribed to 1 and `velx` of node 3 to 0; node 2 is tied to node 1 with factor 2:

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_stress
end_initia
node 1  0
node 2  1
node 3  2
element 1  -bar2 1 2
element 2  -bar2 2 3
group_type 0  -materi
group_materi_elasti_young 0  1.
group_materi_memory 0  -total_linear
bounda_dof 0  1 -velx
bounda_time 0  1.
bounda_dof 1  3 -velx
bounda_time 1  0.
mpc_node_number 10  2 -velx 1 -velx
mpc_node_factor 10  2.
control_timestep 0  1. 1.
end_data
```

The database shows `node_dof 2` with `velx` 2, which is twice `velx` of node 1, while node 3 stays at 0.

## Output

The records are input only. The constraint is applied in `mpc_node_apply()` in `mpc.cc`, which reads `mpc_node_number` and `mpc_node_factor` at every equilibrium iteration.

The slave degree of freedom is marked as bounded, as a prescribed degree of freedom, and its value is recomputed as the weighted sum of the current master values. When the slave degree of freedom and all its masters are free unknowns the tie is eliminated inside the solve: the slave row and column are condensed into the master equations with the tie factors, so the slave constraint is part of the same solve that produces the masters. A tie whose slave degree of freedom is directly prescribed by a `bounda` record is inert; the prescribed value wins.

## Notes

- A tied velocity also carries its integrated displacement: when a displacement unknown is active (`materi_displacement` or `materi_displacement_relative`), the displacement of the slave follows its tied velocity.
- `mpc_apply -no`, or `control_mpc_apply -no` in the current control index, switches all multi point constraints off: no tie is applied and no tie is generated.
- The dof keywords of the records are the labels of the dof list (`dof_label`). A keyword that is not in that list stops the run with a data error on the record.
- The generated ties of `bounda_dof ... -veln` use this same record pair; on an axis-aligned wall such a tie has no master term and holds the normal velocity at zero.
- See [mpc_element_group_options](mpc_element_group_options.md) for the options of the automatic ties.

## Differences with the Professional version

No known differences.

## See also

- [mpc_linear_quadratic](mpc_linear_quadratic.md)
- [mpc_element_group](mpc_element_group.md)
- [mpc_element_group_options](mpc_element_group_options.md)
- [bounda_dof](bounda_dof.md)

## History

The base semantics were compared with the Professional database on the corpus input `mpc1`. Two later changes follow the Professional as well: a tie whose slave degree of freedom is directly prescribed stays inert, and a tie with free slave and masters is condensed into the master equations of the same solve.
