# interface_prism12

The quadratic 3D interface element with a triangular face: two `-tria6` sides facing each other, integrated over the seven points of the triangle rule.

**Status:** complete

## Description

A `-prism12` element of an interface group is the quadratic triangular interface element. Side 1 and side 2 are each a six-node quadratic triangle (`-tria6`), for example the top face of one `-prism15` or `-prism18` solid and the bottom face of the next. Its strain is the displacement difference of the facing node pairs, as for every interface element ([group_interface](group_interface.md)), and the jump is interpolated with the `-tria6` shape functions, so a jump that varies quadratically over the face is carried exactly.

The linear `-prism6` interface uses only the three corner nodes of each face and leaves the mid-edge nodes of quadratic solids unconnected. The `-prism12` interface uses all six nodes of each face, which is what a quadratic solid mesh needs.

An interface `-prism12` element is created by [control_mesh_convert](control_mesh_convert.md) from a `-tria6` facial interface element or from a `-prism15` interface element, and by [control_mesh_generate_interface](control_mesh_generate_interface.md) between two `-tet10` solids on shared nodes. It can also be written in the input directly.

## Syntax

```
element <element> -prism12 <s1> <s2> <s3> <s4> <s5> <s6> <t1> <t2> <t3> <t4> <t5> <t6>
```

The first six nodes are side 1, the last six are side 2, both in the node order of a `-tria6` face. The group of the element needs `group_type` and `group_interface -yes`, and the mechanical behaviour comes from the records of that group such as `group_interface_materi_elasti_stiffness`.

## Parameters

| Parameter | Meaning |
|---|---|
| `element` | Element number; this is the index of the record. |
| `-prism12` | Element name; in an interface group it is the 12-node interface element, in a material group the 12-node solid element of [prism12](prism12.md). |
| `s1` ... `s6` | Nodes of side 1 in `-tria6` order: corner 1, mid-edge of the 1-2 edge, corner 2, mid-edge of the 3-1 edge, mid-edge of the 2-3 edge, corner 3. |
| `t1` ... `t6` | Nodes of side 2 in the same order; `t1` faces `s1`, `t2` faces `s2`, and so on. |

## Example

One `-prism12` interface on a flat triangular face, with the 12 nodes of the two sides at the same coordinates. Side 1 is held, side 2 is compressed by 0.001 along the normal, and the normal stiffness is 1000. The seven points carry the normal stress -1.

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
node 6 0 1 0
node 7 0 0 0
node 8 0.5 0 0
node 9 1 0 0
node 10 0 0.5 0
node 11 0.5 0.5 0
node 12 0 1 0
element 1 -prism12 1 2 3 4 5 6 7 8 9 10 11 12
group_type 0 -materi
group_interface 0 -yes
group_interface_materi_elasti_stiffness 0 1000. 300. 700.
bounda_dof 10 -ra 1 2 3 4 5 6 -ra -velx -vely -velz
bounda_time 10 0. 0. 100. 0.
bounda_dof 20 -ra 7 8 9 10 11 12 -ra -velx -vely
bounda_time 20 0. 0. 100. 0.
bounda_dof 21 -ra 7 8 9 10 11 12 -ra -velz
bounda_time 21 0. 0. 1. -1.e-3
control_timestep 10 1. 1.
end_data
```

The seven points and the mean stress in the `.dbs` file:

```
element_interface_intpnt_stress  1  -1 0 0 -1 0 0 -1 0 0 -1 0 0 -1 0 0 -1 0 0 -1 0 0
element_interface_stress_average  1  -1 0 0
element_intpnt_npoint  1  7
element_intpnt_method  1  0
```

## Output

The interface output records of every interface element, here with seven points: `element_interface_intpnt_stress` and `element_interface_intpnt_strain` (three values per point), `element_interface_stress_average`, `element_interface_strain_average`, `element_interface_intpnt_direction` (nine values per point), `element_interface_intpnt_gap_status`, `element_interface_intpnt_materi_tension_status`, and the histories `element_interface_strain_normal`, `element_interface_force_norm`, `element_interface_force_tang` and `element_interface_force_tang2`. The records of the integration points are:

| Record | Content for an interface `-prism12` |
|---|---|
| `element_intpnt_npoint` | 7 |
| `element_intpnt_method` | 0 |
| `element_intpnt_iso_coord` | The seven points of the triangle rule as two area coordinates and 0: the centroid first, then three points near the middle of each edge and three points near the corners |
| `element_intpnt_h` | Half of the `-tria6` shape function of the point on the nodes of each side: the mean of the two sides |
| `element_intpnt_dof` | The state of each of the seven points |
| `element_dof` | The nodal values: the least-squares `-tria6` field through the seven point values, the same on both nodes of a pair |

## Notes

- `interface_element()` in `interface.cc` treats a `-prism12` in an interface group as two `-tria6` sides of six nodes. The normal is the cross product of the two edges from corner 1 to corner 2 and from corner 1 to corner 3 of side 1 (nodes `s1`, `s3` and `s6`), oriented from side 1 towards side 2. The first tangential direction runs from corner 3 towards corner 1, as on the triangular face of a `-prism6` interface, and the second tangential direction is the cross product of the normal and the first. The normal and the first tangent of the example are therefore `(0,0,1)` and `(0,-1,0)`, and the second tangent is `(1,0,0)`.
- Integration: the seven points of the degree five triangle rule, the same rule that a `-tria6` element uses. The weights sum to 1 and the measure of the element is the area of the triangle of the three corners of side 1. The displacement jump at a point is the interpolation of the six pair jumps with the `-tria6` shape functions, and the point force is distributed back to the pairs with the same shape functions, which gives consistent nodal forces.
- The seven points are not the six facing pairs, so the nodal values `element_dof` of the state dofs are not a copy of the point values: they are the least-squares `-tria6` field through the seven point values, with the same value on both nodes of a pair (see `element_dof_interface_set()` in `miscel.cc`). This is exact for a quadratic jump field over the face.
- The element works in 3D only.
- All the options of an interface group apply unchanged: the elastic stiffness, the gap, the tension limit, the Mohr-Coulomb record, the damping, the memory model and the tangential reference point ([group_interface](group_interface.md), [group_interface_tangential_reference_point](group_interface_tangential_reference_point.md)).
- The ground flow and temperature couplings also work on this element: [group_interface_groundflow_permeability](group_interface_groundflow_permeability.md), [group_interface_groundflow_capacity](group_interface_groundflow_capacity.md) and [group_interface_condif_conductivity](group_interface_condif_conductivity.md) couple the two sides consistently through the seven points, with the `-tria6` shape functions and the measure of the face.
- A `-prism15` element in an interface group is not an interface element. Convert it with `control_mesh_convert -yes` into a `-prism12` interface, or an input error stops the run.
- The same element name in a material group is the 12-node solid prism with 14 integration points, described in [prism12](prism12.md).

## Differences with the Professional version

- Nodal values: for the same point values the Professional prints nodal values of `element_dof` that do not reproduce the field, while this program prints the least-squares `-tria6` field (row `PRISM12-INTERFACE-NODAL` in `DIVERGENCES-PROFESSIONAL.md`). The point values of stress, strain and direction, the averages and the nodal forces agree.
- Capacity: this program applies `group_interface_groundflow_capacity` as a consistent storage over the seven points; the Professional accepts the record and assembles no storage on a `-prism12` interface (row `PRISM12-INTERFACE-CAPACITY`).
- Point interpolation: `post_point` and the other users of `point_el()` in `point_el.cc` interpolate a `-prism12` with the 12 shape functions here, while the Professional gives wrong values at some points (row `PRISM12-POST-POINT`).

## See also

- [group_interface](group_interface.md)
- [prism12](prism12.md)
- [prism15](prism15.md)
- [control_mesh_convert](control_mesh_convert.md)
- [control_mesh_generate_interface](control_mesh_generate_interface.md)
- [hex18](hex18.md)
- [element_interface_intpnt_direction](element_interface_intpnt_direction.md)
- [element_interface_intpnt_stress_average](element_interface_intpnt_stress_average.md)
- [element_dof](element_dof.md)

## History

The interface `-prism12` was added on 2026-12-06 with the mechanical part, equal to the Professional at the seven points. The ground flow and temperature couplings followed on 2026-12-09, and the generation from `-tria6` and `-prism15` faces on the same day; the generation between two `-tet10` solids on shared nodes was added on 2026-12-10.
