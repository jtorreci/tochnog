# node_mesh

Mesh switch of one node, per space dimension, overruling the global `mesh` record.

**Status:** complete

## Description

`node_mesh` is the node-level form of the [mesh](mesh.md) record. It overrules the global mesh switch for one node and one dimension at a time. The switch decides two things for the node:

- whether the node moves with the material (`-follow_material`) or stays at its place (`-fixed_in_space`);
- in a model with `materi_velocity` and without `materi_displacement`, whether the material convection term is kept in the equations of the node.

The record is useful to keep single nodes in space, or to let single nodes follow the material, in a model whose mesh switch is the opposite. An example is a fixed mesh in which one node of a loaded boundary should move with the material.

The global default, when neither `mesh` nor `node_mesh` is given, is `-fixed_in_space` in every dimension. A dimension that `node_mesh` does not override keeps the value of `mesh`.

## Syntax

```
node_mesh  index  switch_0  [switch_1  [switch_2]]
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Node number. |
| `switch_i` | `-follow_material` or `-fixed_in_space`, one per space dimension, starting with x. Any other value stops the run with `Error detected for data item : node_mesh` and the node index. |

The record holds one integer value per space dimension (`data_length` `ini.ndim` in `db_records.cc`), so two words in a two-dimensional model and three in a three-dimensional one. A record with fewer words stops at input with `Problem reading : node_mesh` and the number of values expected. The record is read per node in `node_options_mesh()` in `general.cc`.

## Example

A `-quad4` element moving with velocity (1, 1) during 1 s on a mesh that is fixed in space. Node 4 follows the material in x, so it ends at (2, 1); the other nodes stay.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_stress
end_initia
mesh -fixed_in_space -fixed_in_space
node_mesh 4 -follow_material -fixed_in_space
node 1 0. 0.
node 2 1. 0.
node 3 0. 1.
node 4 1. 1.
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_density 0 1.
group_materi_viscosity 0 1.
group_materi_elasti_compressibility 0 1.
group_materi_memory 0 -updated_linear
bounda_dof 0 -ra -from 1 -to 4 -ra -velx -vely
bounda_time 0 0. 1. 100. 1.
control_timestep 0 1. 1.
end_data
```

The database shows node 4 at (2, 1) and nodes 1, 2 and 3 at their input coordinates, and `node_start_refined` keeps the input positions.

## Output

No output of its own; the switch changes the node coordinates in `node` and the solved `node_dof` of the steps.

## Notes

- `node_options_mesh()` in `general.cc` starts from the global `mesh` value and overrides it per dimension; `locate()` in `locate.cc` moves a node in the dimensions marked `-follow_material` by its velocity times the time step, and `general.cc` drops the material convection term in the rows of a node that follows the material.
- `convect_intpnt_state()` in `map.cc`, the convection of the integration-point state, also uses the per-node switch.
- Only the continuum element equations and the node motion read `node_mesh`: `beam`, `truss`, `spring`, `conspr` and `contact` read the global `mesh` record only.
- A `mesh` record in the input needs `materi_velocity` in the initialization part; without it the run stops with `Error: materi_velocity should be initialized.`
- In a model with `materi_displacement` the node coordinates are kept fixed, because `top()` forces the global mesh to `-fixed_in_space`; the node motion of `locate()` runs in a `materi_velocity` model without displacement.

## Differences with the Professional version

- Node motion is equal; for the convection in an element whose nodes mix `-follow_material` and `-fixed_in_space` with `convection_apply -yes` the GNU version switches the material convection off in the rows of a following node, which gives results close to but not equal to the Professional version: [NODE-MESH-MIXED](../DIVERGENCES-PROFESSIONAL.md#c163-node-mesh-mixed).

## See also

- [mesh](mesh.md)
- [convection_apply](convection_apply.md)
- [control_mesh_map](control_mesh_map.md)

## History

The record was accepted with a single value until it was given one value per dimension, and from then on it acts on the node motion and on the material convection per row (`C163`, 2026-12-08); the mixed-element convection rule was decided as a deliberate divergence on 2026-12-20.
