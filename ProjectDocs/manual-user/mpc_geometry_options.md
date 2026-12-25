# mpc_geometry_options

The method, coordinate switches, tolerance and dofs that control how `mpc_geometry` ties nodes together.

**Status:** complete

## Description

`mpc_geometry` generates multi-point constraints between nodes that lie in two geometries, or between coincident nodes of one geometry: it makes the dofs of a slave node equal to those of a master node. It is used for a periodic boundary, for example the right edge of a soil column that must do the same as the left edge, and for two edges that should move together.

These four records refine that generation: the method, the coordinates that are compared, the tolerance and the dofs that are made equal. They use the index of the `mpc_geometry` record and can only be used together with it; `mpc_geometry_dof` is required in every case and `mpc_geometry_switch` is required with the default method.

The records are read in `mpc_geometry_generate()` in `mpc.cc`; their definitions are `MPC_GEOMETRY_METHOD`, `MPC_GEOMETRY_SWITCH`, `MPC_GEOMETRY_TOLERANCE` and `MPC_GEOMETRY_DOF` in `db_records.cc`.

## Syntax

```
mpc_geometry          <index> <geometry_entity_0> <index_0> [<geometry_entity_1> <index_1>]
mpc_geometry_method   <index> -method0 | -method1 | -method2
mpc_geometry_switch   <index> <switch_x> <switch_y> [<switch_z>]
mpc_geometry_tolerance <index> <tolerance>
mpc_geometry_dof      <index> <dof_0> <dof_1> ...
```

The `mpc_geometry` record holds one or two geometry entities with their indices. `-method0` uses two geometries: the second geometry gives the slave nodes and the first gives the masters. `-method1` and `-method2` use only the first geometry.

## Parameters

| Record | Meaning | Default |
|---|---|---|
| `mpc_geometry_method` | `-method0`: every node of the second geometry is tied to the first node of the first geometry whose compared coordinates agree within the tolerance. `-method1`: the first node of the first geometry is the master and every other node of that geometry is tied to it. `-method2`: nodes of the first geometry with equal coordinates within the tolerance are tied to the highest-numbered node of the group. | `-method0` |
| `mpc_geometry_switch` | One `-yes` or `-no` per space direction, at least as many values as there are space dimensions. With `-method0` only the coordinates with `-yes` are compared. | Required with `-method0`; not read otherwise |
| `mpc_geometry_tolerance` | Coordinates that differ by less than `tolerance` count as equal. A negative value stops the run with an error. | `1.e-4` |
| `mpc_geometry_dof` | The dofs that are made equal, in the order given, for example `-velx -vely`. Each value must be an unknown of the model; any other value stops the run with an error on this record. | Required, no default |

## Example

One `-quad4` element with the left edge in `geometry_line 10` and the right edge in `geometry_line 20`. The left nodes 1 and 3 are prescribed a displacement of 1 in x; with `mpc_geometry` the right nodes 2 and 4 get the records `2 -velx 1 -velx`, `2 -vely 1 -vely`, `4 -velx 3 -velx` and `4 -vely 3 -vely`, so they move with the left nodes.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
geometry_line 10 0. 0. 0. 1. 1.e-6
geometry_line 20 1. 0. 1. 1. 1.e-6
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1.0
bounda_dof 10 -geometry_line 10 -vely
bounda_time 10 0. 0. 100. 0.
bounda_dof 20 -geometry_line 10 -velx
bounda_time 20 1.
mpc_geometry 10 -geometry_line 10 -geometry_line 20
mpc_geometry_dof 10 -velx -vely
mpc_geometry_switch 10 -no -yes
control_timestep 0 1. 1.
target_item 0 -node_dof 2 -disx
target_value 0 1.0 1.e-4
target_item 1 -node_dof 4 -disx
target_value 1 1.0 1.e-4
end_data
```

The `.dbs` file shows the generated records and the displacement of all four nodes in x:

```
mpc_from_geometry  0  -yes
mpc_from_geometry  1  -yes
mpc_from_geometry  2  -yes
mpc_from_geometry  3  -yes
mpc_node_number  0  2 -velx 1 -velx
mpc_node_number  1  2 -vely 1 -vely
mpc_node_number  2  4 -velx 3 -velx
mpc_node_number  3  4 -vely 3 -vely
node_dof  2  1 0 1 0 0 -1.0159245772e-17 0 0 0 0
node_dof  4  1 0 1 0 0 -1.0159245772e-17 0 0 0 0
```

## Output

The generated `mpc_node_number` records are written to the `.dbs` file, each with an `mpc_from_geometry -yes` marker, and no `mpc_node_factor` record. Their indices start after the highest existing `mpc_node_number` record. When the mesh changes, the records of the previous generation are deleted and created again.

## Notes

- The nodes of a geometry are the nodes that lie inside it (tested at the coordinates of the mesh before deformation, `node_start_refined`), in node order.
- `-method0`: the master is the first node of the first geometry, in node order, that agrees with the slave in the compared coordinates within the tolerance. A node that lies in both geometries is not tied to itself.
- `-method1`: the nodes of the first geometry are tied to its first node in node order; the first node itself is the master.
- `-method2`: all coordinates are compared, whatever `mpc_geometry_switch` says. A node is tied to the highest-numbered node with the same coordinates; for a pair of coincident nodes the lower node is the slave.
- One master with factor 1 is written per slave dof and no `mpc_node_factor` record. The dofs are written in the order of `mpc_geometry_dof`.
- The `mpc_geometry` record has an even number of values and at least two; with `-method0` it needs at least four (both geometries).
- The ties generated by `mpc_geometry` are applied like the records of [mpc_node_number](mpc_node_number.md): the slave dof is set to the dof of the master node every equilibrium iteration, and a slave dof that a `bounda` record prescribes keeps the prescribed value.
- The generation is remembered with an internal mesh fingerprint (`mpc_geometry_mesh_fingerprint`); a mesh change deletes the previously generated range and generates the ties again.

## Differences with the Professional version

- `-method2` with three or more coincident nodes: this program ties all of them to the highest-numbered one. The Professional ties a node to every higher coincident node and stops with `nodal dofs cannot be slave in more than one multi point constraint` (row `MPC-GEOMETRY-METHOD2-GROUP` in [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md)). For a pair of coincident nodes both programs make the lower node the slave.
- No other difference is known. `mpc_geometry_dof` and, with `-method0`, `mpc_geometry_switch` have no default in either program.

## See also

- [mpc_node_number](mpc_node_number.md)
- [mpc_element_group](mpc_element_group.md)
- [mpc_element_group_options](mpc_element_group_options.md)
- [mpc_linear_quadratic](mpc_linear_quadratic.md)
- [bounda_dof](bounda_dof.md)
