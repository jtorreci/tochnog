# element_normal

Holds, for every element, the inward unit normal of the mesh boundary, for the direct cut-off laws that take their plane from the mesh.

**Status:** complete

## Description

Several material laws cut or project the stress on a fixed plane: the direct tension cut-off, the direct Mohr-Coulomb cut-off and the zero-stress projection. The plane is either given explicitly by the user, or taken from the mesh: an element that lies on the mesh boundary has a natural inward normal, and a layer of elements along a boundary, a soil interface layer or a crack band, can use that normal as its cut-off plane. Such a layer then carries only a limited traction normal to the boundary.

`element_normal` is the record that holds this inward normal. The program generates it; you do not give it in the input file. A group switches the automatic normal on with one of three records:

| Record | Meaning of the normal for the law |
|---|---|
| `group_materi_plasti_tension_direct_normal_automatic` | Normal of the plane of the direct tension cut-off. |
| `group_materi_plasti_mohr_coul_direct_normal_automatic` | Normal of the plane of the direct Mohr-Coulomb cut-off. |
| `group_materi_stress_null_direction_automatic` | Local x axis of the frame in which `group_materi_stress_null` projects the stress. |

Each law has its own explicit and automatic records: the tension law and the Mohr-Coulomb law may use different planes, for example one explicit and one automatic. An explicit normal of a law takes precedence over the automatic record of that law. A memory switch of `-no` leaves the group with the full principal-stress cut-off.

## Syntax

```
element_normal <element> <n_x> <n_y> <n_z>
node_normal <node> <n_x> <n_y> <n_z>
```

Both records are generated. In 1D they hold one value, in 2D two values and in 3D three values. `node_normal` holds the node normals from which the element normal is built, and it is written together with `element_normal` for every node of the mesh.

A value given in the input file is deleted at the end of the input phase together with the mesh-dependent records, and the program computes the record again.

## Parameters

| Parameter | Meaning |
|---|---|
| `element` | Element number; the index of `element_normal`. |
| `node` | Node number; the index of `node_normal`. |
| `n_x`, `n_y`, `n_z` | Components of the inward unit normal of the element or of the node. A node without a boundary side has a zero node normal, and an element whose node normals cancel has a zero element normal. |

## Example

Two `-quad4` elements in a column, one above the other, with the bottom edge held and the top edge lifted by 1.0 in 1 second. The upper element has a zero tension cut-off on the plane of its element normal. Its normal is `(0, -1)`, the plane is horizontal, and the element opens freely: the middle nodes do not move and every stress stays zero.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_strain_total
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
node 5 0 2
node 6 1 2
element 1 -quad4 1 2 3 4
element 2 -quad4 3 4 5 6
element_group 1 1
element_group 2 2
group_type 1 -materi
group_materi_elasti_young 1 1.
group_type 2 -materi
group_materi_elasti_young 2 1.
group_materi_plasti_tension_direct 2 0.
group_materi_plasti_tension_direct_normal_automatic 2 -yes
bounda_dof 0 -ra 1 2 -ra -velx -vely
bounda_dof 1 -ra 5 6 -ra -vely
bounda_time 1 1.
control_timestep 0 1. 1.
control_timestep_iterations 0 5
target_item 0 -element_normal 2 1
target_value 0 -1. 1.e-10
target_item 1 -node_dof 3 -disy
target_value 1 0. 1.e-8
target_item 2 -node_dof 5 -disy
target_value 2 1. 1.e-8
end_data
```

Look at the two `element_normal` lines of the `.dbs` file, `(0, 1)` for the lower element and `(0, -1)` for the upper one, and at `disy` of the middle nodes: 0 at nodes 3 and 4 and 1 at nodes 5 and 6.

```
element_normal  1  0 1
element_normal  2  0 -1
node_normal  3  1 0
node_normal  4  -1 0
```

## Output

Both records are printed in the `.dbs` database whenever they are generated. A target can read them, for example value 1 of `element_normal` of element 2:

```
target_item  0  -element_normal 2 1
target_value 0  -1. 1.e-10
```

## Notes

### How the normal is built

1. A side of an isoparametric element is a boundary side when no other isoparametric element of the same dimension holds all nodes of that side. Element groups do not matter: two elements of different groups that share a side are connected. Trusses, beams and springs do not close a side.
2. The node normal is the normalized sum, over the boundary sides of the node, of the side normal weighted by the side shape function of that node, oriented towards the centre of the element. For a straight side this is the side normal times the side length in 2D or the side area in 3D, divided by the number of nodes of the side. A node without a boundary side has a zero normal.
3. The element normal is the normalized sum of the node normals of the nodes of the element. It is zero when that sum vanishes: an interior element, or an element whose boundary sides cancel, such as the middle element of a single row.

| Mesh | Element | `element_normal` |
|---|---|---|
| Column of two `-quad4`, 1 by 1 | lower / upper | `(0, 1)` / `(0, -1)` |
| Single row of three `-quad4` | middle | `(0, 0)` |
| Column of two `-hex8` | lower / upper | `(0, 0, 1)` / `(0, 0, -1)` |

### When the normal is generated

- The routine is `element_normal_set()` in `area.cc`, called from `iteration_start()` in `top.cc` before every element loop. It runs when `element_normal_needed()` in the same file finds one of the three `_automatic` records; the switches are tested by `element_normal_automatic()`. `ELEMENT_NORMAL` and `NODE_NORMAL` are defined in `db_records.cc` with the length of the number of space dimensions.
- The record is generated when a group needs it: one of the three `_automatic` records exists in the input, whatever its value. With the switch `-no` the record is still generated and printed, but the law ignores it and keeps the principal-stress cut-off.
- It is computed from the node coordinates of the current mesh. A mesh change deletes it (`mesh_has_changed()` in `mesh.cc`), so it is rebuilt after a mesh change such as element deletion. Deformation of the mesh does not change it: a body that is rotated during the run keeps the normal of its original mesh.
- The supported element types are `-bar2`; `-tria3`, `-tria6`, `-quad4`, `-quad6`, `-quad9`, `-quad16`; `-tet4`, `-hex8`, `-hex27`, `-prism12`, `-prism15` and `-prism18`. Other types, for example `-tet10`, `-hex20` and `-prism6`, contribute no boundary side.

### A zero element normal is an input error

An element of a group with an `_normal_automatic` switch at `-yes`, and without the explicit normal of the same law, cannot work with a zero element normal. The run stops with an input error, for example for the middle element of a single row of three `-quad4`:

```
Error: element_normal is zero for element : 2
Error: element_group of that element is : 0
The element is not on the mesh boundary (interior element,
or its opposite boundary sides cancel), so its normal cannot
define the direct cut-off plane of : group_materi_plasti_tension_direct_normal_automatic
Restrict the element group to the boundary interface layer,
or give the normal explicitly with : group_materi_plasti_tension_direct_normal
If the element rests on a supported face (e.g. a single row
of elements on a support), give that face normal with : group_materi_plasti_tension_direct_normal
```

The message names the explicit record that matches the automatic record that triggered it: `group_materi_plasti_tension_direct_normal`, `group_materi_plasti_mohr_coul_direct_normal` or `group_materi_stress_null_direction`. The check is made per law, so an explicit normal of another law does not suppress it. It runs whenever the record is generated, also after a mesh change. Groups with the switch `-no`, elements of other groups and elements without sides are not checked.

Two remedies: restrict the `_normal_automatic` group to the elements on the boundary, or give the plane explicitly with the matching `_direct_normal` record.

### Other notes

- The local tangential directions of an interface element, the `n`, `t1` and `t2` of `element_interface_intpnt_direction`, are a different notion and are computed per interface element; `element_normal` is the normal of a continuum element.
- The Professional manual also names a `global_normal` record to generate normals without an `_automatic` group; this program has no such record.

## Differences with the Professional version

- Quadratic elements with curved sides: this program keeps the consistent rule, the normalized sum of the side integrals of the shape function times the normal, which is the same integral as the `force_edge_normal` load. The Professional gives other values on a curved side (row `C14-CURVED-NORMAL`).
- Continuum `-quad6`: its 3-node and 2-node sides follow the same consistent rule here. The Professional weights the two kinds of side differently even on a straight rectangular mesh (row `C131-QUAD6-NORMAL`).
- Quadratic prisms: the element normals agree with the Professional, the node normals do not, because the Professional weights the nodes differently (row `C133-PRISM-NODE-NORMAL`).
- Zero element normal with a `_normal_automatic` switch at `-yes`: both programs stop, but this program gives the readable input error shown above, also when the explicit normal of the other law is present, while the Professional aborts on an internal assertion (row `C14-ZERO`).

## See also

- [group_interface](group_interface.md)
- [element_interface_intpnt_direction](element_interface_intpnt_direction.md)
- [group_materi_plasti_mohr_coul_direct](group_materi_plasti_mohr_coul_direct.md)
- [group_materi_stress_null](group_materi_stress_null.md)
