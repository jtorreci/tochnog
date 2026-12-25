# control_mesh_truss_distribute_mpc

Ties the nodes of truss elements with multi-point constraints to the continuum elements the trusses run through.

**Status:** complete

## Description

`control_mesh_truss_distribute_mpc index -yes` models reinforcement bars in a continuum, for example bars in concrete, without a mesh that shares their nodes. Each `-truss` element (and each `-truss_beam`) is replaced by truss elements whose ends are tied to the nodes of the continuum elements that contain them, with the shape function values of those elements as the factors. The trusses follow the displacements (and the other tied dofs) of the continuum.

The tie records are the ordinary multi-point constraints of [mpc_node_number](mpc_node_number.md). The command writes them into the database with the marker `mpc_from_truss_distribute_mpc -yes`: one `mpc_node_number` and one `mpc_node_factor` record per tied node and per tied dof. Masters with a zero factor are left out.

The command runs once, at the first processed control index that carries the record (it also runs at an index without `control_timestep`). Only one record may be given; a second active index stops the run with `Error, only one record allowed for CONTROL_MESH_TRUSS_DISTRIBUTE_MPC`. The options below are read at the same index as the record.

Which nodes are tied:

- a truss node that is a node of a selected continuum element is not tied, because the meshes are connected there;
- a node inside a selected continuum element is tied to the first selected element (in element order) that contains it, within an isoparametric tolerance of `1.e-4`;
- a node outside every selected element is not tied. With `_air -no` a truss piece whose centre is outside the selected elements is not generated; with `_air -yes` (the default) it is generated with its air ends untied;
- with `_exact -yes` a truss is split where it enters a next continuum element, so every piece lies in one element. The air end of such a piece is tied at the point where the truss leaves the element when the piece centre lies inside it.

The continuum (isoparametric) elements are the full-dimension elements of the model: `-bar2` and `-bar3` in one dimension; `-tria3`, `-tria6`, `-quad4` and `-quad9` in two dimensions; `-tet4`, `-tet10`, `-hex8`, `-hex27` and `-prism6` in three dimensions. An element of a group with `group_interface -yes` is skipped. The element geometry is taken through its corners, so a curved quadratic side is treated as a straight side. The node coordinates are the start coordinates (`node_start_refined`).

Geometry of the result: every kept piece becomes a new element numbered after the highest element, with the type of the old element and the element data of the old element; the old truss is deleted. Split nodes are new and numbered after the highest node; their coordinates are interpolated along the truss between the two end nodes (of the start coordinates) and their node values between the end values. Old truss nodes that no element uses any more are deleted. The mesh is flagged as changed.

## Syntax

```
control_mesh_truss_distribute_mpc                              index -yes
control_mesh_truss_distribute_mpc_exact                        index -yes
control_mesh_truss_distribute_mpc_exact_minimal_length         index length
control_mesh_truss_distribute_mpc_exact_minimal_length_connect index switch
control_mesh_truss_distribute_mpc_air                          index switch
control_mesh_truss_distribute_mpc_dof                          index dof_0 [dof_1 ...]
control_mesh_truss_distribute_mpc_element_group_truss          index group_0 [group_1 ...]
control_mesh_truss_distribute_mpc_element_group_isoparametric  index group_0 [group_1 ...]
control_mesh_truss_distribute_mpc_geometry_truss               index name_0 index_0 [name_1 index_1 ...]
control_mesh_truss_distribute_mpc_geometry_isoparametric       index name_0 index_0 [name_1 index_1 ...]
```

## Parameters

| Record | Parameter | Meaning | Default |
|---|---|---|---|
| `control_mesh_truss_distribute_mpc` | `switch` | `-yes` distributes the trusses at control index `index`; any other value does nothing. | none |
| `_exact` | `switch` | `-yes` splits the trusses at the continuum element entries. | `-no` |
| `_exact_minimal_length` | `length` | Real length; pieces shorter than this are not generated. A negative value is an input error. | `1.e-11` times the truss length |
| `_exact_minimal_length_connect` | `switch` | `-yes`: when a short piece between two generated pieces is dropped, the next piece starts at the node where the dropped piece started. `-no`: it starts at a new node. Only pieces of one old truss are connected. | `-yes` |
| `_air` | `switch` | `-yes`: pieces whose centre is in no selected continuum element are generated. `-no`: they are dropped. | `-yes` |
| `_dof` | `dof_n` | Dofs that are tied, for example `-velx -vely -temp`. An unknown dof name is an input error. | all principal dofs |
| `_element_group_truss` | `group_n` | Only the trusses of these element groups are distributed. | all trusses |
| `_geometry_truss` | `name_n index_n` | Only the trusses whose nodes lie in one of these geometries; a `geometry_set` is allowed. The values are geometry name and geometry index pairs. | all trusses |
| `_element_group_isoparametric` | `group_n` | Only the continuum elements of these groups are used. | all elements |
| `_geometry_isoparametric` | `name_n index_n` | Only the continuum elements whose nodes all lie in one of these geometries are used. Geometry name and index pairs. | all elements |

- The switch records hold one integer keyword value after the index; `_exact_minimal_length` holds one real value; `_dof`, the element group lists and the geometry lists are variable-length integer records (`db_records.cc`). Every option is accepted only at an index that also carries `control_mesh_truss_distribute_mpc`.
- Only one of `_element_group_truss` and `_geometry_truss` may be given, and only one of `_element_group_isoparametric` and `_geometry_isoparametric`. Both on one side stops the run with `Error, only one of CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_ELEMENT_GROUP_TRUSS and CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_GEOMETRY_TRUSS can be specified.` (the isoparametric records are reported in the same way).
- An odd number of values in a geometry list stops the run with `Error: a control_mesh_truss_distribute_mpc_geometry_* record needs geometry name and index pairs.`
- When a truss selector and an isoparametric selector are both given they need the same number of values: the first truss group (or geometry) is distributed over the first isoparametric group (or geometry), the second over the second, and so on. A different count stops the run with `Error, the specified number of values for trusses and isoparametric elements should be equal for CONTROL_MESH_TRUSS_DISTRIBUTE_MPC_*`. Without a truss selector one pass over all selected continuum elements is made.
- A truss selector by geometry tests the nodes of the truss with the geometry method of that geometry; an isoparametric selector by geometry tests the element with `element_in_geometry()` and the `geometry_method` of the geometry.

## Example

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0
node 2 10
node 3 20
node 4 2
node 5 18
element 1 -bar2 1 2
element 2 -bar2 2 3
element 3 -truss 4 5
element_group 3 1
group_type 1 -truss
group_truss_area 1 0.1
group_truss_elasti_young 1 1.
control_mesh_truss_distribute_mpc       10 -yes
control_mesh_truss_distribute_mpc_exact 10 -yes
end_data
```

The truss from x = 2 to x = 18 is split where it enters the second `-bar2`: the database holds `-truss` element 4 (nodes 4 and 6) and element 5 (nodes 6 and 5) with a new node 6 at x = 10. Node 4 is tied to nodes 1 and 2 with factors 0.8 and 0.2, node 5 to nodes 2 and 3 with factors 0.2 and 0.8, and node 6 to node 2 with factor 1.

## Output

The database holds the new `element` and `node` records and the tie records `mpc_node_number`, `mpc_node_factor` and the marker `mpc_from_truss_distribute_mpc` per tie and dof. The layout of a tie record is the constrained node, a dof, and for every master node the master number and the same dof; the factor record holds the factors in the same master order.

## Notes

- `mesh_truss_distribute_mpc()` in `mpc.cc` does the work; `step_start()` in `top.cc` calls it. The node locations use `point_el()` in `point_el.cc` with the isoparametric tolerance `MPC_EPS_ISO` (`1.e-4`), and the factors are refined to machine precision by `mpc_weights_polish()`.
- The clipping of a truss against an element uses straight corner sides. A truss that only touches an element does not enter it.
- The run-once guard is a flag in the run state: a restart from a database that still carries the record distributes the trusses again.
- The element group of an element is `element_group`; an element without that record counts as group 0.
- The selection of dofs is validated against the dof names of the model, so a misspelled dof name stops the run instead of being ignored.

## Differences with the Professional version

- Without `_air` the GNU uses `-yes`; the Professional behaves as `-no`: [TRUSS-DISTRIBUTE-AIR-DEFAULT](../DIVERGENCES-PROFESSIONAL.md#truss-distribute-air-default).
- With `_air -no` and without `_exact` the GNU drops a truss only when its centre is outside the continuum elements; the Professional deletes a truss as soon as one of its nodes is outside: [TRUSS-DISTRIBUTE-AIR-NO](../DIVERGENCES-PROFESSIONAL.md#truss-distribute-air-no).
- With `_air -yes` and `_exact` the GNU splits only at element entries and ties an air end at the exit point; the Professional also splits where the truss leaves into the air and leaves that node untied: [TRUSS-DISTRIBUTE-AIR-EXIT](../DIVERGENCES-PROFESSIONAL.md#truss-distribute-air-exit).
- The GNU applies `_element_group_isoparametric` and `_geometry_isoparametric`; the Professional ignores the restriction: [TRUSS-DISTRIBUTE-ISO-SELECTION](../DIVERGENCES-PROFESSIONAL.md#truss-distribute-iso-selection).
- The GNU numbers the new nodes, elements and tie records compactly and leaves zero-factor masters out; the Professional leaves gaps and lists the zero factors: [TRUSS-DISTRIBUTE-NUMBERING](../DIVERGENCES-PROFESSIONAL.md#truss-distribute-numbering).
- A `-truss_beam` is split into `-truss_beam` elements and every principal dof, rotations included, is tied in the GNU. The Professional splits and ties the same dofs plus its own out-of-plane beam rotations, but its default solver stops on that tie set while the GNU solves it: [`C170-TRUSSBEAM-PARDISO`](../DIVERGENCES-PROFESSIONAL.md#c170-trussbeam-pardiso).

## See also

- [mpc_node_number](mpc_node_number.md)
- [mpc_element_group](mpc_element_group.md)
- [control_mesh_once_per_control](control_mesh_once_per_control.md)

## History

The truss distribute family was implemented on 2026-11-08 (F5 T4 U7) against the Professional manual sections 6.245 to 6.254; `-truss_beam` support followed on 2026-12-09 (C170).
