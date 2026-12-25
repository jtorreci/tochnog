# control_mesh_remove_really

Lets `control_mesh_remove` deactivate the removed elements instead of deleting them, and defines the state they get when they return.

**Status:** complete

## Description

`control_mesh_remove index -method1 ...` normally deletes the selected elements. With `control_mesh_remove_really index -no` they become inactive instead: they take no part in the calculation while they are inactive, and they become active again on a later step whose `control_mesh_remove` no longer selects them. The records of this page complete that behaviour:

- `control_mesh_remove_really index -no` makes the elements selected by the `control_mesh_remove` of this index inactive. `-yes`, which is also the value without the record, deletes them.
- `control_mesh_remove_keep_geometry index geometry_entity geometry_index` keeps an inactive element removed at this index when all its nodes lie in the geometry, also when the `control_mesh_remove` no longer selects it. Only the record of the current index acts. The `control_mesh_remove_really` of the index then applies to the kept element: with the default `-yes` it is deleted.
- `control_mesh_remove_really_activate_factor index factor` scales the stresses and the pore pressure that a reactivated element gives to its nodes. The factor lies between 0 and 1; the default is 1.
- `control_mesh_remove_really_activate_all index switch` with `-yes` gives also the already active nodes of a reactivated element the factor times the mean stresses and pore pressure. The default is `-no`.

An inactive element is tested again in every pass of a control index with `control_mesh_remove`: selected again, it stays inactive, or is deleted when the `control_mesh_remove_really` of that index is `-yes`; not selected, it becomes active. A step of an index without `control_mesh_remove` leaves inactive elements as they are.

## Syntax

```
control_mesh_remove                        index -method1 element_group_0 element_group_1 ...
control_mesh_remove_really                 index switch
control_mesh_remove_keep_geometry          index geometry_entity geometry_index
control_mesh_remove_really_activate_factor index factor
control_mesh_remove_really_activate_all    index switch
```

## Parameters

| Record | Values |
|---|---|
| `control_mesh_remove_really` | `-yes` deletes the selected elements; `-no` makes them inactive. Another word stops the run with an input error for `control_mesh_remove_really`. |
| `control_mesh_remove_keep_geometry` | A geometry record name with a leading hyphen and its integer index. Inactive elements with every node in the geometry stay removed at this index. |
| `control_mesh_remove_really_activate_factor` | Real factor for the mean stresses and pore pressure, from 0 to 1, default 1. Outside the range the run stops with `Error, CONTROL_MESH_REMOVE_REALLY_ACTIVATE_FACTOR factor should be between 0 and 1.` |
| `control_mesh_remove_really_activate_all` | `-yes` or `-no` (default `-no`). Another word stops the run with an input error for `control_mesh_remove_really_activate_all`. |

All four records can only be given at a control index that also carries a `control_mesh_remove` record; the input check reports an error otherwise, unless `check_combination -no` is given.

### State of a reactivated element

The nodes of the element that are active at the start of the pass give the mean of their node dofs. Without any active node in the element the mean is zero. Then:

- a node of the element that is not active gets the mean of the other dofs (velocity, displacement, temperature, ...) as they are, and the mean stresses and pore pressure multiplied by the factor. A node that no longer exists is created again with its stored coordinates;
- a node that is active keeps its dofs; with `-activate_all -yes` its stresses and pore pressure become the factor times the mean as well;
- when several elements are reactivated in one pass they are handled in element order, and a node takes its values from the first of them;
- the element is created again with its group, and its integration point dofs (the stresses included) start from the nodal values, interpolated with the shape functions, as for a remeshed element. The factor and `-activate_all` therefore act on the calculated result.

## Example

```tochnog
echo -no
number_of_space_dimensions 2
end_initia
node 1 -1. -1.
node 2 3. -1.
node 3 -1. 3.
node 4 3. 3.
element 3 -quad4 1 2 3 4
element_group 3 1
node 6 0. -1.
node 7 0. 0.
node 8 -1. 0.
element 2 -quad4 1 6 7 8
element_group 2 2
control_mesh_remove 10 -method1 2 1
control_mesh_remove_really 10 -no
control_mesh_remove 20 -method1 2 9
control_mesh_remove_really_activate_factor 20 0.5
end_data
```

The candidate element 2 of group 2 lies inside element 3 of group 1, so at index 10 it becomes inactive and its free nodes 6, 7 and 8 are deleted; node 1 stays because element 3 uses it. At index 20 the reference group 9 has no element, so element 2 is not selected and becomes active again with nodes 6, 7 and 8 created from the stored coordinates and dofs taken from the active node 1.

## Output

For an inactive element the database holds the GNU records `element_remove_inactive` (element name and nodes), `element_remove_inactive_group` (its element group) and `element_remove_inactive_node` (the coordinates of its nodes, current and start-refined). The element itself and the nodes that no active element uses are not in the mesh while it is inactive.

## Notes

- `mesh_remove()` in `mesh_remove.cc` implements all records of this page; `step_start()` in `top.cc` calls it on every step of the index that carries `control_mesh_remove`.
- The `element_remove_inactive_group` record is written only when the inactive element had an `element_group` record.
- The stresses and the pore pressure are the dofs that the factor scales; a velocity, displacement or temperature dof is never scaled.
- The Professional starts a reactivated element from zero stresses whatever the factor. To obtain that start here, use factor 0 with `-activate_all -yes`: all nodes of the element then get zero stresses and pore pressure before the element starts from them.
- A geometry member test on an inactive element uses the stored start-refined coordinates of the nodes that no longer exist.

## Differences with the Professional version

- A reactivated element starts from its nodal values here, so the factor and `-activate_all` change the results; the Professional starts it from zero stresses, where the factor and `-activate_all` do not change the results: [REMOVE-REACTIVATION-START](../DIVERGENCES-PROFESSIONAL.md#remove-reactivation-start). Factor 0 with `-activate_all -yes` gives the Professional default results.
- The GNU deletes an inactive element from the mesh and keeps it in the `element_remove_inactive*` records; the Professional keeps it in the mesh with `element_remove_active -yes` and keeps its unused nodes fully bounded: [REMOVE-INACTIVE-RECORDS](../DIVERGENCES-PROFESSIONAL.md#remove-inactive-records).
- At an index without `control_timestep` the GNU removes and reactivates as at a timestep; the Professional stops with `Program error detected for data item: element_remove_active` when it removes an element there and leaves a reactivated element inactive: [REMOVE-NO-TIMESTEP](../DIVERGENCES-PROFESSIONAL.md#remove-no-timestep).
- With `-activate_all -yes` the Professional also gives the already active nodes the mean velocity and displacement, so the displacement of a shared node jumps; the GNU changes only their stresses and pore pressure: [REMOVE-ACTIVATE-ALL](../DIVERGENCES-PROFESSIONAL.md#remove-activate-all).
- Under gravity the Professional converts the mean pore pressure with the element middle and the node height, so factor 0 gives `rho g . x_node` and not 0; the GNU gives `factor * mean`, as the Professional manual states: [REMOVE-PRESSURE-GRAVITY](../DIVERGENCES-PROFESSIONAL.md#remove-pressure-gravity).
- A word other than `-yes` or `-no` in `control_mesh_remove_really` is an input error here; the Professional takes it as `-no`: [REMOVE-REALLY-WORD](../DIVERGENCES-PROFESSIONAL.md#remove-really-word).

## See also

- [control_mesh_remove](control_mesh_remove.md)
- [control_mesh_delete_element](control_mesh_delete_element.md)

## History

Implemented in F5 T4 U9e (2026-11-12) against the Professional manual sections 6.231 to 6.234. The start of a reactivated element from its nodal values was confirmed by owner decision on 2026-11-11.
