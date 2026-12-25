# hex18

The quadratic 3D interface element: two faces of nine nodes each, facing each other.

**Status:** complete

## Description

`-hex18` is the quadratic interface element in 3D. Side 1 and side 2 are each a `-quad9` face of nine nodes, and node `i` of side 1 faces node `i` of side 2. The element is an interface element: it belongs to a group marked with [group_interface](group_interface.md), its strain is the displacement difference between the facing nodes, and its behaviour is set by the records of that group (stiffness, gap, friction, memory, and the rest).

It is the 3D counterpart of the quadratic 2D `-quad6` interface and it is meant for quadratic solids, whose faces carry mid-edge and centre nodes: two `-hex27` solids, or two `-hex20` solids, which the program converts to `-hex27` first ([hex20](hex20.md)). Its nine facing pairs carry a quadratic jump field, which the linear `-hex8` interface cannot: the `-hex8` interface leaves the mid-edge and centre nodes of a quadratic face unconnected.

An element can be written in the input directly, as in the example, or it is created by [control_mesh_convert](control_mesh_convert.md) from a `-quad8` facial interface element. In that conversion:

- the ninth node of side 1 is the centre of the face, looked up among the nodes of the mesh by coordinates and created if the mesh has none (a `-hex20` mesh has it, because the conversion of the solids creates the centre of each shared face);
- the nine nodes of side 1 are rewritten into the `-quad9` tensor order `[BL, BM, BR, LM, C, RM, TL, TM, TR]`;
- the nine nodes of side 2 are new nodes at the same coordinates as side 1, and the volumes on the other side of the interface are reconnected to them.

## Syntax

```
element <element> -hex18 <s1> <s2> <s3> <s4> <s5> <s6> <s7> <s8> <s9> <t1> <t2> <t3> <t4> <t5> <t6> <t7> <t8> <t9>
```

The first nine nodes are side 1, in `-quad9` tensor order; the last nine are side 2, in the same order. Node `t1` faces node `s1`, `t2` faces `s2`, and so on.

## Parameters

| Parameter | Meaning |
|---|---|
| `element` | Element number; this is the index of the record. |
| `-hex18` | Element name. |
| `s1` ... `s9` | Nodes of side 1, in `-quad9` tensor order: corner BL, mid-edge BM, corner BR, mid-edge LM, centre, mid-edge RM, corner TL, mid-edge TM, corner TR. |
| `t1` ... `t9` | Nodes of side 2, in the same order as side 1; each faces the node at the same position of side 1. |

The nine positions of a side, in the order of the record:

| Position | Node of side 1 | Place on the face |
|---|---|---|
| 1 | `s1` | corner BL |
| 2 | `s2` | mid-edge of the BL-BR edge |
| 3 | `s3` | corner BR |
| 4 | `s4` | mid-edge of the BL-TL edge |
| 5 | `s5` | centre of the face |
| 6 | `s6` | mid-edge of the BR-TR edge |
| 7 | `s7` | corner TL |
| 8 | `s8` | mid-edge of the TL-TR edge |
| 9 | `s9` | corner TR |

## Example

One `-hex18` interface on the unit square in the plane `z = 0`, with the 18 nodes of the two sides at the same coordinates. Side 1 is held and side 2 is compressed by 0.001 in the z direction, with a normal stiffness of 1000. Every one of the nine points carries the normal strain -0.001 and the normal stress -1.

```tochnog
echo -no
number_of_space_dimensions 3
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0 0
node 2 0.5 0 0
node 3 1 0 0
node 4 0 0.5 0
node 5 0.5 0.5 0
node 6 1 0.5 0
node 7 0 1 0
node 8 0.5 1 0
node 9 1 1 0
node 10 0 0 0
node 11 0.5 0 0
node 12 1 0 0
node 13 0 0.5 0
node 14 0.5 0.5 0
node 15 1 0.5 0
node 16 0 1 0
node 17 0.5 1 0
node 18 1 1 0
element 1 -hex18 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18
group_type 0 -materi
group_interface 0 -yes
group_interface_materi_elasti_stiffness 0 1000. 1000. 1000.
group_interface_materi_memory 0 -total_linear
bounda_dof 10 -ra 1 2 3 4 5 6 7 8 9 -ra -velx -vely -velz
bounda_time 10 0. 0. 100. 0.
bounda_dof 20 -ra 10 11 12 13 14 15 16 17 18 -ra -velx -vely
bounda_time 20 0. 0. 100. 0.
bounda_dof 21 -ra 10 11 12 13 14 15 16 17 18 -ra -velz
bounda_time 21 0. 0. 1. -1.e-3
control_timestep 10 1. 1.
end_data
```

In the `.dbs` file the nine points of the element carry the same stress, and the nodal forces of side 1 show the Lobatto weights of the nine pairs: 1/36 of the load on the corners, 4/36 on the mid-edge nodes and 16/36 on the centre node 5. The dofs of a node are the velocities, the displacements and the six stress components, so the third value of a `node_rhside` line is the z component.

```
element_interface_intpnt_stress  1  -1 0 0 -1 0 0 -1 0 0 -1 0 0 -1 0 0 -1 0 0 -1 0 0 -1 0 0 -1 0 0
element_interface_force_norm  1  -1 -1 -1 -1 -1 -1 -1 -1 -1
node_rhside  1  0 0 -0.0277777777778 0 0 0 0 0 0 0 0 0
node_rhside  5  0 0 -0.444444444444 0 0 0 0 0 0 0 0 0
element_intpnt_npoint  1  9
element_intpnt_method  1  -lobatto
```

## Output

A `-hex18` interface writes the output records of every interface element: `element_interface_intpnt_stress` and `element_interface_intpnt_strain` with three values per point, `element_interface_stress_average` and `element_interface_strain_average`, `element_interface_intpnt_direction` with nine values per point, `element_interface_intpnt_gap_status`, `element_interface_intpnt_materi_tension_status`, and the histories `element_interface_strain_normal`, `element_interface_force_norm`, `element_interface_force_tang` and `element_interface_force_tang2`. See [element_interface_intpnt_direction](element_interface_intpnt_direction.md) and [group_interface](group_interface.md).

The integration point records describe the nine points:

| Record | Content for a `-hex18` |
|---|---|
| `element_intpnt_npoint` | 9 |
| `element_intpnt_method` | `-lobatto` |
| `element_intpnt_iso_coord` | The nine points of the 3 by 3 Lobatto rule in the plane of the face, `xi` fastest, with the third coordinate 0 |
| `element_intpnt_h` | One half on the two nodes of each facing pair and 0 on the others |
| `element_intpnt_dof` | The state of each point: the principal dofs as the mean of the two sides, the stress and strain of the point in global axes |

## Notes

- `interface_element()` in `interface.cc` treats a `-hex18` as nine facing pairs of one node each (`nnol` 18, nine nodes per side).
- The normal is perpendicular to the face of side 1, and the two tangential directions are in its plane. Side 1 is the first nine nodes of the record and side 2 the last nine; the normal is oriented from side 1 towards side 2 from the offset of the two sides and the volume elements attached to them, so compression gives a negative normal strain. The last Notes bullet below gives the exception that the current implementation makes for the memory model.
- Each facing pair is one integration point with its own weight: the two-dimensional product of the one-dimensional Lobatto rule, 1, 4 and 1 per direction, divided by 36. The corner pairs carry 1/36, the mid-edge pairs 4/36 and the centre pair 16/36 of the measure of the element. The measure is the area of the face, computed from the four corner nodes of side 1 as a fan of two triangles.
- The integration points are the points of the 3 by 3 Lobatto rule at the nodes of the face, so the point values coincide with the pairs: `element_intpnt_method` is `-lobatto`, `element_intpnt_iso_coord` runs through the nine points `(-1,-1)`, `(0,-1)`, `(1,-1)`, `(-1,0)` and so on with `xi` fastest, and `element_intpnt_h` is 0.5 on both nodes of the pair of the point.
- The nodal values `element_dof` of the state dofs are the value of the point of the pair of the node, on both nodes of the pair. The stress and strain records of the interface keep the local frame of the element.
- The element works in 3D only. In 2D the interface elements are the `-quad4` and the `-quad6`.
- An interface `-quad8` face is converted to `-hex18` only when its element group has `group_interface -yes`; a `-quad8` of a material group is a volume element and is converted to a `-quad9` instead ([quad8](quad8.md)). The conversion of an interface face needs the volume elements to be quadratic already, which is why the `-hex20` to `-hex27` conversion of the solids runs before it ([hex20](hex20.md)).
- With the default memory model `group_interface_materi_memory -updated_linear` a native `-hex18` element has no normal direction in the current program: the frame is built from the second and the third node of side 1, which for a `-quad9` face are a mid-edge node and a corner on the same straight edge, so their cross product vanishes and the interface carries no stress. Set `group_interface_materi_memory -total_linear` on the group, as the example does. The frame of a converted `-hex18` follows the same rule.
- `point_el()` in `point_el.cc`, which [post_point](post_point.md) and `force_point` use to find the element that contains a point, has no branch for a `-hex18`; a point search over a `-hex18` element stops the run on an assertion. Use `post_point_element_group` on a group whose elements are solid elements instead.

## Differences with the Professional version

- The memory model `-updated_linear`, the default of this program for an interface group, gives a native `-hex18` element a zero normal direction, as the Notes explain, so the element needs `group_interface_materi_memory -total_linear`. No row of `DIVERGENCES-PROFESSIONAL.md` covers this; it is a defect of this program, not a difference of behaviour decided on purpose.
- The conversion of a `-quad8` interface face makes the nodes of side 2 coincident with the nodes of side 1; the Professional copies them displaced along the interface normal. No row of `DIVERGENCES-PROFESSIONAL.md` covers this either.

## See also

- [group_interface](group_interface.md)
- [hex20](hex20.md)
- [quad8](quad8.md)
- [interface_prism12](interface_prism12.md)
- [control_mesh_convert](control_mesh_convert.md)
- [group_interface_tangential_reference_point](group_interface_tangential_reference_point.md)

## History

The `-hex18` element and the conversion of a `-quad8` interface face were added on 2026-09-04. The nodes of side 2 of a converted face were made coincident with side 1 on 2026-09-07, and the weights of the facing pairs were set to the two-dimensional Lobatto product on the same day.
