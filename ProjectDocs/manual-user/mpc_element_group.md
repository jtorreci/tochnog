# mpc_element_group

Ties the nodes of one element group to the elements of another element group with multi-point constraints.

**Status:** complete

## Description

`mpc_element_group` ties the nodes of the elements of one element group to the elements of one or more other element groups. A node of a slave element that lies inside a master element becomes a slave: each of its dofs is set equal to the shape-function weighted sum of the dofs of the nodes of that master element. A node that sits on a corner of the master element is tied to that node with factor 1; a node on the middle of an edge is tied to the two end nodes with factors 0.5 and 0.5; a node inside a `-quad4` is tied to its four nodes with the bilinear shape functions.

The record joins meshes that were made separately and meet at a surface without sharing nodes, for example a pile beside the soil or a sheet-pile wall between two soil meshes. The program generates `mpc_node_number` and `mpc_node_factor` records (see [mpc_node_number](mpc_node_number.md)) for every tied node and dof; they are generated again when the mesh changes. The record is read in `mpc_element_group_index()` in `mpc.cc`; its definition is `MPC_ELEMENT_GROUP` in `db_records.cc`.

## Syntax

```
mpc_element_group          <index> <group_0> <group_1> [<group_2> ...]
mpc_element_group_dof      <index> <dof_0> <dof_1> ...
mpc_element_group_geometry <index> <geometry_entity> <geometry_index> [<geometry_entity> <geometry_index> ...]
mpc_apply                  <switch>
control_mpc_apply          <control_index> <switch>
```

The main record needs at least two values: the slave group `group_0` and one master group. `-all` can be given for a master group: every element group except `group_0` is then a master.

The `index` of the main record is a number of your choice. The records `mpc_element_group_dof` and `mpc_element_group_geometry` use the same index; they are optional and each can only be used together with the main record.

`mpc_apply` has no index; `control_mpc_apply` takes the index of a `control_timestep` record.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Number of the `mpc_element_group` record; the companions of the same index belong to it. |
| `group_0` | Element group whose nodes may become slaves. |
| `group_1`, `group_2`, ... | Element groups whose elements are masters, or `-all` for every group except `group_0`. |
| `dof_j` | Dof keyword such as `-velx`, `-vely` or `-temp` that is tied. Without `mpc_element_group_dof` every principal unknown of the model is tied. |
| `geometry_entity`, `geometry_index` | A geometry entity and its index; a slave node must lie in one of the listed geometry entities. |
| `switch` | `-yes` or `-no`. Default `-yes`. For `mpc_apply` and `control_mpc_apply` at `-no` no multi-point constraint is generated or applied. |

## Example

One large `-quad4` element of group 1 and two small `-quad4` elements of group 2 that lie against it without sharing nodes. `mpc_element_group 10 2 1` ties the three left-hand nodes of the small elements to the large element. The x displacements are held on both outer edges and the initial stress is set to `sigxx = 1`; the patch test keeps `sigxx = 1` at the post point.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_stress
end_initia
node  1  0.0 0.0
node  2  0.0 1.0
node  3  1.0 0.0
node  4  1.0 1.0
element 1  -quad4 1 2 3 4
node  5  1.0 0.0
node  6  1.0 0.5
node  7  1.0 1.0
node  8  2.0 0.0
node  9  2.0 0.5
node 10  2.0 1.0
element 2  -quad4 5 6 8 9
element 3  -quad4 6 7 9 10
element_group 1 1
element_group 2 2
element_group 3 2
group_type 1 -materi
group_materi_elasti_young 1 1.0
group_type 2 -materi
group_materi_elasti_young 2 1.0
mpc_element_group 10 2 1
mpc_element_group_dof 10 -velx -vely
bounda_dof 10 -ra 1 2 -ra -velx -vely
bounda_dof 20 -ra 8 9 10 -ra -velx -vely
post_point 10 0.5 0.5
control_reset_dof 10 -sigxx
control_reset_value_constant 10 1.
control_timestep 20 1. 1.0
target_item 0 -post_point_dof 10 -sigxx
target_value 0 1.0 1.e-8
end_data
```

Look at the generated records in the `.dbs` file. Node 5 sits on the corner of the large element at node 3, node 6 on the edge between nodes 3 and 4, and node 7 on node 4.

```
mpc_node_factor  0  1
mpc_node_factor  1  1
mpc_node_factor  2  0.5 0.5
mpc_node_factor  3  0.5 0.5
mpc_node_factor  4  1
mpc_node_factor  5  1
mpc_node_number  0  5 -velx 3 -velx
mpc_node_number  1  5 -vely 3 -vely
mpc_node_number  2  6 -velx 3 -velx 4 -velx
mpc_node_number  3  6 -vely 3 -vely 4 -vely
mpc_node_number  4  7 -velx 4 -velx
mpc_node_number  5  7 -vely 4 -vely
post_point_dof  10  0 0 1 0 0 0 0 0
```

## Output

The generated `mpc_node_number` records and their `mpc_node_factor` records are written to the `.dbs` file. Their indices start after the highest existing `mpc_node_number` record. When the mesh changes, the records of the previous generation are deleted and the ties are generated again.

## Notes

### Which nodes get a tie

- The nodes are tested at the coordinates of the mesh before deformation (`node_start_refined`). A node of an element of `group_0` is tied when it lies inside an element of a master group; a node that lies in no master element gets no tie.
- Each node is tied at most once per record. The master elements are searched in ascending element number and the first one that accepts the node is used.
- A master element that already contains the node in its node list is skipped and the search goes on with the other master elements: the tie would reduce to the node itself there.
- A tie is written per dof of `mpc_element_group_dof`: the slave node and dof, then the master nodes with their shape-function weights. Masters with a weight below 1.e-6 are left out.

### The dofs and the geometry restriction

- Without `mpc_element_group_dof` every principal unknown of the model is tied. A dof given in that record that is not a principal unknown is not tied.
- `mpc_element_group_geometry` holds pairs of a geometry entity and its index, for example `-geometry_line 1`. A node is a slave only when it lies in one of the listed geometries (at `node_start_refined`, projection `PROJECT_EXACT`). It is used to tie only the nodes on a wall or an interface.

### How the tie is applied

- A generated tie is a `mpc_node_number` record with the same meaning as a user record: the slave dof is not an independent unknown. After every solve the slave dof is set to the weighted sum of the current master values. When the slave dof is free and at least one master dof is free, and the solve has at most 1000 equations, the equilibrium equation of the slave is added to the equations of the masters, so the masters carry the slave forces; in a larger system the tie is only a value constraint refreshed after every solve.
- When the slave dof is prescribed by a `bounda` record, the prescribed value wins and the tie is not applied to that dof.
- A tied velocity also carries its integrated displacement when `materi_displacement` is initialized.
- `mpc_apply -no` switches all multi-point constraints off: no ties are generated or applied. `control_mpc_apply <control_index> -no` does the same for the timesteps of that control index. Both default to `-yes`.
- The options `mpc_element_group_always`, `mpc_element_group_closest`, `mpc_element_group_coord_geometry`, `mpc_element_group_eps_iso`, `mpc_element_group_keep` and `control_mpc_element_group` are described in [mpc_element_group_options](mpc_element_group_options.md).

## Differences with the Professional version

- With a quadratic master element (`-tria6`) this program ties with the quadratic shape functions of the master, so a node on a midside node is tied to it; the Professional interpolates linearly between the corner nodes and fails the quadratic patch test (row `C147-MPC-QUADRATIC-MASTER` in [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md)).
- The differences of the option records are listed in [mpc_element_group_options](mpc_element_group_options.md), including the window for nodes outside the master element (row `C149-TET4-UNSIGNED-VOLUME`).

## See also

- [mpc_element_group_options](mpc_element_group_options.md)
- [mpc_node_number](mpc_node_number.md)
- [mpc_geometry_options](mpc_geometry_options.md)
- [mpc_linear_quadratic](mpc_linear_quadratic.md)
- [post_point](post_point.md)
