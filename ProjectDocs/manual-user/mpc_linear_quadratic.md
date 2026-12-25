# mpc_linear_quadratic

Ties the dangling nodes of the quadratic elements to the linear element that contains them, so that a quadratic element and a linear element meet with one common solution field.

**Status:** complete

## Description

A quadratic element and a linear element do not match at the interface where they meet. The linear element has no mid-edge nodes, and in 3D no mid-face nodes, while the quadratic element has nodes there. Those nodes belong to no linear element: they are attached to nothing on the linear side and their values are free, so the field of the quadratic element does not follow the field of the linear element on the interface.

With `mpc_linear_quadratic -yes` Tochnog finds every node of a quadratic element that lies inside a linear element and writes multi point constraints that tie it to the nodes of that linear element. The weights are the shape functions of the linear element evaluated at the position of the node: a node in the middle of a linear edge gets two masters with factor 0.5, and a node on a linear face gets four masters with factor 0.25 each.

This is useful when stiff structural parts (beams, sheet piles, tunnel linings) are modelled with quadratic elements inside a soil that is modelled with linear elements.

## Syntax

```
mpc_linear_quadratic -yes
```

The record has no index and one value, the switch.

## Parameters

| Parameter | Meaning |
|---|---|
| `-yes` | Generate the ties. |
| `-no` | Generate nothing. This is the default when the record is absent. |

## Example

A linear `-quad4` element on the left and a quadratic `-quad9` element on the right, sharing the nodes 2 and 4 on their common edge. Node 8 is the mid-edge node of the quadratic element on that edge and lies inside the linear element:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1  0. 0.
node 2  1. 0.
node 3  0. 1.
node 4  1. 1.
node 6  1.5 0.
node 7  2. 0.
node 8  1. 0.5
node 9  1.5 0.5
node 10 2. 0.5
node 12 1.5 1.
node 13 2. 1.
element 1  -quad4 1 2 3 4
element 2  -quad9 2 6 7 8 9 10 4 12 13
group_type 0  -materi
group_materi_elasti_young 0  1.
group_materi_elasti_poisson 0  0.
group_materi_memory 0  -total_linear
bounda_dof 0  1 -velx
bounda_dof 1  3 -velx
bounda_dof 2  1 -vely
bounda_dof 3  3 -vely
bounda_time 0  0. 0. 100. 0.
bounda_time 1  0. 0. 100. 0.
bounda_time 2  0. 0. 100. 0.
bounda_time 3  0. 0. 100. 0.
bounda_dof 4  7 -velx
bounda_dof 5  10 -velx
bounda_dof 6  13 -velx
bounda_time 4  0. 1. 100. 1.
bounda_time 5  0. 1. 100. 1.
bounda_time 6  0. 1. 100. 1.
mpc_linear_quadratic -yes
control_timestep 0  1. 1.
end_data
```

Look at the tie of the mid-edge node 8 in the database: `mpc_node_number 0 8 -velx 2 -velx 4 -velx` and `mpc_node_factor 0 0.5 0.5`, so `velx` of node 8 equals 0.5 times `velx` of node 2 plus 0.5 times `velx` of node 4.

## Output

The program adds one `mpc_node_number` record and one `mpc_node_factor` record per dangling node and principal dof. Like the records of [mpc_node_number](mpc_node_number.md) they are visible in the database, with the same layout.

The index of the generated records starts after the highest active user index of `mpc_node_number`, so user records are never overwritten. A master whose weight is smaller than 1.e-6 is left out of the record.

## Notes

- Quadratic elements are `-bar3`, `-tria6`, `-quad9`, `-tet10` and `-hex27`. Linear elements are `-bar2`, `-tria3`, `-quad4`, `-tet4` and `-hex8`.
- A node counts as lying inside a linear element when its isoparametric coordinates deviate less than 1.e-4, the tolerance `MPC_EPS_ISO` in `mpc.cc`. The node position is taken from the mesh before deformation (`node_start_refined`).
- The generated records follow the mesh. The program keeps a hash of the element connectivity together with the index range of the generated records; when the hash changes (refinement, deletion, splitting) it deletes the old records and creates new ones.
- `mpc_apply -no`, or `control_mpc_apply -no` in the current control index, switches all multi point constraints off, including the generation. Both records are read in `mpc_node_apply()` in `mpc.cc`.
- The generated records use the same index range for `mpc_node_number` and `mpc_node_factor`. A node shared by several quadratic elements on a non-conforming interface may get one identical record per element.

## Differences with the Professional version

No known differences.

## See also

- [mpc_node_number](mpc_node_number.md)
- [mpc_element_group](mpc_element_group.md)
- [mpc_element_group_options](mpc_element_group_options.md)

## History

The generated records were compared with the Professional database on the corpus inputs `mpc3`, `mpc4` and `mpc5`: same indices, same master lists and same factors. The ties of the generated range are eliminated inside the solve, which was verified on `mpc3` and `mpc4`.
