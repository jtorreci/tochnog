# contact_target_element_group

Names the element groups whose elements act as contact targets.

**Status:** complete

## Description

`contact_target_element_group` gives the list of element groups that the contact calculation uses as targets. A node that enters a target element is pushed back through the nearest side of that element by the contact penalty, and the reaction is distributed over the nodes of that side. The contact force is `contact_penalty_velocity * penetration` in the normal direction, with friction from `contact_friction` or `contact_plasti_friction`; with a flow or temperature model the pressure and temperature penalties act in the same way.

The record is read in `parallel_contact()` in `contact.cc`; its definition is `CONTACT_TARGET_ELEMENT_GROUP` in `db_records.cc`. It has no index: the values are the element group numbers. Without the record every element can act as a target.

## Syntax

```
contact_target_element_group <group_0> <group_1> ...
```

An element takes its group from the `element_group` record of the element. An element without an `element_group` record counts as group 0, so `contact_target_element_group 0` selects all elements that have no group record. The record takes as many groups as needed; there is no index and no switch.

## Parameters

| Parameter | Meaning |
|---|---|
| `group_i` | Number of an element group whose elements are contact targets. |

## Example

Two `-bar2` elements of group 2 form the target; a node of the element of group 1 flies into them with the initial velocity 0.03. The contact slows the node and pushes the target node.

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
end_initia
mesh -follow_material
timestep_predict_velocity -yes
node 1 0.
node 2 0.99
node 3 1.
node 4 2.
node 5 3.
element 1 -bar2 1 2
element 2 -bar2 3 4
element 3 -bar2 4 5
element_group 1 1
element_group 2 2
element_group 3 2
node_dof 2 +0.03
group_type 1 -materi
group_materi_density 1 1.e6
group_type 2 -materi
group_materi_density 2 1.e6
contact_target_element_group 2
contact_penalty_velocity 1.e10
control_timestep 10 1. 1.
end_data
```

The `.dbs` file shows how the momentum is shared: `node_dof  2  0.02` and `node_dof  3  0.01`, where node 2 started at 0.03 and node 3 at rest. The generated mesh boundary is printed as well: `node_boundary  1  -yes`, `node_boundary  2  -yes`, `node_boundary  3  -yes`, `node_boundary  5  -yes`.

## Output

The record is written to the `.dbs` database as given. When the input has no `node_boundary` record, the program generates `node_boundary` for the nodes of the mesh boundary and writes those records too.

## Notes

### Target elements and the mesh boundary

- The target element types are `-bar2`, `-tria3`, `-quad4`, `-tet4` and `-hex8`. Any other element type stops the run with `Error: <name> is not available for contact analysis.`
- A side of a target element is used only when all its nodes are on the boundary of the mesh (`node_boundary`). When the input has no `node_boundary` record, `mesh_boundary_set()` in `area.cc` generates it for the element-target contact: a node is on the boundary when it belongs to an element side that no other element shares. The generation runs once per mesh state; a mesh change deletes the records and the next iteration generates them again. A `node_boundary` record written in the input is used as it is.
- When a node enters a target element whose nodes are all on the boundary of the mesh, the run stops with `Error, a target element has all nodes on the boundary of the mesh.` A target needs more than one layer of elements in the direction of the contact.
- The targets are tested in element index order. The contacter position is the node plus its displacement when `materi_displacement` is initialized; the velocity times the time step is added in the first iteration and in every iteration along a direction of a `-fixed_in_space` mesh without `materi_displacement`.
- A node that lies inside several targets receives a force from each of them: the geometry targets of [contact_target_geometry](contact_target_geometry.md) are tested first, then the elements, and the loop does not stop at the first hit.

### Related records

- [contact_apply](contact_apply.md) switches the contact on and off, and [control_contact_apply](control_contact_apply.md) does so for one control index.
- `contact_penalty_velocity` is the normal penalty; without it the contact has no stiffness in the normal direction. `contact_penalty_pressure` and `contact_penalty_temperature` couple the pore pressure and the temperature of the two sides.
- For a target surface defined by a geometry entity use [contact_target_geometry](contact_target_geometry.md).

## Differences with the Professional version

- Without `contact_target_element_group` and without a target geometry this program runs with every element as a target; the Professional stops with `Error, either CONTACT_TARGET_GEOMETRY or CONTACT_TARGET_ELEMENT_GROUP should be specified.` This is a GNU extension for the inputs of the GNU 2014 suite (row `CONTACT-TARGET-REQUIRED` in [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md)). Give a target record for an input that must also run in the Professional.
- The Professional fills `node_boundary` and `element_boundary` in every run; this program generates `node_boundary` only, and only for element-target contact or with `mesh_boundary -yes` (rows `MESH-BOUNDARY-DEFAULT` and `ELEMENT-BOUNDARY-ALL`).
- On the two x faces of a `-hex8` target the Professional finds no contact; this program treats all six faces alike (row `HEX8-TARGET-X-FACE`).

## See also

- [contact_apply](contact_apply.md)
- [contact_target_geometry](contact_target_geometry.md)
- [contact_heat_generation](contact_heat_generation.md)
- [mesh_boundary](mesh_boundary.md)
