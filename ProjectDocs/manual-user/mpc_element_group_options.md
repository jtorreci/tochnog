# mpc_element_group_options

The option records that control which nodes `mpc_element_group` ties and when the ties are generated.

**Status:** complete

## Description

[mpc_element_group](mpc_element_group.md) ties the nodes of the elements of one element group to the elements of one or more master groups. Six option records change which nodes get a tie and when the ties are made: `mpc_element_group_always`, `mpc_element_group_closest`, `mpc_element_group_coord_geometry`, `mpc_element_group_eps_iso`, `mpc_element_group_keep` and `control_mpc_element_group`.

They are useful when two meshes were made apart and only part of the interface should be tied: for example the soil nodes beside a pile shaft and above its toe, or nodes that lie slightly outside the master mesh. None of them is needed for an ordinary `mpc_element_group` input.

The records are read in `mpc_element_group_index()` and `mpc_element_group_generate()` in `mpc.cc`; their definitions are `MPC_ELEMENT_GROUP_ALWAYS`, `MPC_ELEMENT_GROUP_CLOSEST`, `MPC_ELEMENT_GROUP_COORD_GEOMETRY`, `MPC_ELEMENT_GROUP_EPS_ISO`, `MPC_ELEMENT_GROUP_KEEP` and `CONTROL_MPC_ELEMENT_GROUP` in `db_records.cc`. The first five use the index of the `mpc_element_group` record they belong to and can only be used together with it.

## Syntax

```
mpc_element_group_always         <index> <switch>
mpc_element_group_closest        <index> <switch>
mpc_element_group_coord_geometry <index> <switch>
mpc_element_group_eps_iso        <index> <eps>
mpc_element_group_keep           <index> <switch>
control_mpc_element_group        <control_index> <switch>
```

Every record holds one value, the switch `-yes` or `-no`, except `mpc_element_group_eps_iso`, which holds the tolerance `eps`. For the first five records `index` is the index of the `mpc_element_group` record; for `control_mpc_element_group` it is the index of a `control_timestep` record.

## Parameters

| Record | Meaning | Default |
|---|---|---|
| `mpc_element_group_always` | `-no`: a node that is a member of the node list of any element of a master group gets no tie. `-yes`: such a node is still tied to another master element that contains it. A master element never ties a node to itself. | `-yes` |
| `mpc_element_group_closest` | `-yes`: a node that lies in no master element is tied to the closest master element, with the shape functions at the closest point of that element. | `-no` |
| `mpc_element_group_coord_geometry` | `-yes`: only nodes whose last coordinate (y in 2D, z in 3D) is not below the lowest node of the master groups are tied. | `-no` |
| `mpc_element_group_eps_iso` | Tolerance on the position of a node relative to a master element; see the notes. A negative value stops the run with an error. | `1.e-4` |
| `mpc_element_group_keep` | `-yes`: the ties generated for this index stay for the rest of the calculation; they are not generated again after a mesh change or by `control_mpc_element_group`. Ties whose nodes no longer exist are dropped. | `-no` |
| `control_mpc_element_group` | `-yes`: the ties of all `mpc_element_group` records are generated again at every timestep of this control index. `-no`: only when the mesh has changed. | `-no` |

## Example

A large `-quad4` element of group 1 on the left, from `y = 0.25` to `y = 1`, and two small `-quad4` elements of group 2 on the right from `y = 0` to `y = 1`. The ties are limited to the line `x = 1`, the closest master element is used and nodes below the lowest node of group 1 are skipped.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_stress
end_initia
node 1 0.0 0.25
node 2 0.0 1.0
node 3 1.0 0.25
node 4 1.0 1.0
element 1 -quad4 1 2 3 4
node 5 1.0 0.0
node 6 1.0 0.5
node 7 1.0 1.0
node 8 2.0 0.0
node 9 2.0 0.5
node 10 2.0 1.0
element 2 -quad4 5 6 8 9
element 3 -quad4 6 7 9 10
element_group 1 1
element_group 2 2
element_group 3 2
group_type 1 -materi
group_materi_elasti_young 1 1.0
group_type 2 -materi
group_materi_elasti_young 2 1.0
mpc_element_group 10 2 1
mpc_element_group_dof 10 -velx -vely
mpc_element_group_closest 10 -yes
mpc_element_group_coord_geometry 10 -yes
geometry_line 1 1.0 -1.0 1.0 2.0 1.e-6
mpc_element_group_geometry 10 -geometry_line 1
bounda_dof 10 -ra 1 2 -ra -velx -vely
bounda_dof 20 -ra 8 9 10 -ra -velx -vely
control_reset_dof 10 -sigxx
control_reset_value_constant 10 1.
control_timestep 20 1. 1.0
end_data
```

Node 5 at `y = 0` lies below the lowest node of group 1 (`y = 0.25`) and gets no tie. Node 6 at `y = 0.5` lies on the edge between nodes 3 and 4 and gets the factors 2/3 and 1/3; node 7 gets the factor 1 on node 4. The `.dbs` file shows the generated records:

```
mpc_node_factor  0  0.666666666667 0.333333333333
mpc_node_factor  1  0.666666666667 0.333333333333
mpc_node_factor  2  1
mpc_node_factor  3  1
mpc_node_number  0  6 -velx 3 -velx 4 -velx
mpc_node_number  1  6 -vely 3 -vely 4 -vely
mpc_node_number  2  7 -velx 4 -velx
mpc_node_number  3  7 -vely 4 -vely
```

## Notes

### The default tie and `mpc_element_group_always`

- Without options, a node of a slave element is tied to the first master element that contains it, in ascending element number, at the coordinates of the mesh before deformation (`node_start_refined`). Each node is tied at most once per record.
- A master element that has the node in its own node list never ties it to itself: the tie would reduce to identity and freeze the equation. With `mpc_element_group_always -yes` (the default) the search continues with the other master elements; with `-no` such a node gets no tie at all.

### How a node is located in a master element (`mpc_element_group_eps_iso`)

- A node inside a master element (isoparametric coordinates within 1 with a tolerance of 1.e-12) is tied with the shape functions of its isoparametric location.
- A node outside a tensor-product master (`-quad4`, `-quad9`, `-hex8`, ...) is accepted when its distance to the element is below `eps_iso` times the shortest distance between two neighbouring nodes of the element (the shortest edge of a `-quad4`, half of it on a `-quad9`). It is tied with the shape functions at its closest point.
- A node outside a `-tria3` or a `-tet4` master: the negative barycentric coordinates are set to zero and the others are renormalized; the node is accepted when that point is closer to the node than `eps_iso` times the shortest edge. The factors are the renormalized barycentric coordinates.
- A `-tria6` or `-tet10` master is tested with `point_el()`; its factors are the quadratic shape functions of the master, built from the corner barycentric coordinates clamped to zero and renormalized. A node outside a `-tet10` gets no tie.
- Any other master (bars, prisms, ...) is tested with `point_el()`; a node outside it gets no tie.
- With `mpc_element_group_closest -yes`, a node that lies in no master element, or outside the window of every master, is still tied to the closest master element, with the shape functions at the closest point of that element.
- A master element with a weight below 1.e-6 in a shape function value leaves that node out of the `mpc_node_number` record.

### The lowest node of `mpc_element_group_coord_geometry`

- The lowest node is taken over all nodes of all elements of the master groups, at the coordinates of the mesh before deformation (`node_start_refined`). A node of a slave element exactly at the lowest coordinate is tied.
- `mpc_element_group_geometry` restricts the slave nodes to a geometry (see [mpc_element_group](mpc_element_group.md)); the lowest node does not depend on that geometry.

### Keeping the ties and regenerating them

- The generated ties are deleted and created again whenever the mesh changes; the program remembers the mesh with an internal fingerprint (`mpc_element_group_mesh_fingerprint`) and the index range of the records.
- With `mpc_element_group_keep -yes` the records generated for that index are kept for the rest of the calculation: they are not generated again after a mesh change or by `control_mpc_element_group`. Ties of nodes that no longer exist are dropped. The kept index range is stored in the internal record `mpc_element_group_kept`.
- `control_mpc_element_group` at a control index `-yes` regenerates the ties of all `mpc_element_group` records at every timestep of that control index, for example after a `change_dataitem` of the geometry of `mpc_element_group_geometry`. At `-no` (the default) they are generated only when the mesh has changed.

## Differences with the Professional version

All differences are rows of [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md):

- `mpc_element_group_always -no`: the Professional ignores it and also ties nodes that are members of a master element; this program follows the manual (row `MPC-ELEMENT-GROUP-ALWAYS`).
- `mpc_element_group_coord_geometry -yes`: the Professional takes the lowest node only among the master-group nodes on `mpc_element_group_geometry` and ignores the switch without that record; this program takes the lowest node of the master groups (row `MPC-ELEMENT-GROUP-COORD-GEOMETRY`).
- `mpc_element_group_eps_iso`: without the record the Professional accepts nodes up to about 1.e-3 outside a unit element, while this program uses the default 1.e-4; with a tolerance of 1.e-2 or more the Professional ties no node outside at all (row `MPC-ELEMENT-GROUP-EPS-ISO`). The window for nodes outside a tensor-product master and the renormalized `-tria3` window agree with the Professional.
- A node outside a `-tet4` master: this program applies the `-tria3` rule to every face; the Professional takes the first three barycentric coordinates from unsigned volumes, so outside a face opposite node 1, 2 or 3 it mirrors the node inside and its window is about half (row `C149-TET4-UNSIGNED-VOLUME`).
- `mpc_element_group_closest -yes`: equal on rectangular `-quad4`, `-hex8` and `-tria3` masters; on a distorted `-quad4` the Professional approximates the closest point, and on a `-tet4` master it ignores the fourth corner (row `MPC-ELEMENT-GROUP-CLOSEST`).
- `mpc_element_group_keep -yes` is ignored by the Professional (row `MPC-ELEMENT-GROUP-KEEP`).
- `control_mpc_element_group -no`: the Professional generates the ties again at every timestep anyway; this program follows the manual (row `CONTROL-MPC-ELEMENT-GROUP`).
- The tie of a quadratic master element is a difference of the main record; see [mpc_element_group](mpc_element_group.md) (row `C147-MPC-QUADRATIC-MASTER`).

## See also

- [mpc_element_group](mpc_element_group.md)
- [mpc_node_number](mpc_node_number.md)
- [mpc_geometry_options](mpc_geometry_options.md)
- [mpc_linear_quadratic](mpc_linear_quadratic.md)
