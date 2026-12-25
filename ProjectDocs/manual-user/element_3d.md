# element_3d

The three-dimensional solid elements `-tet4`, `-tet10`, `-hex8` and `-prism6`, with their node order and default integration.

**Status:** complete

## Description

A three-dimensional calculation (`number_of_space_dimensions 3`) uses one of four solid continuum elements. The element type fixes how many nodes an element record holds, in which order they are given, and which integration rule the calculation applies unless the group asks for another one.

| Element | Nodes | Geometry | Default integration |
|---|---|---|---|
| `-tet4` | 4 | Linear tetrahedron. | 1 point; 5 points with `group_integration_points -maximal`. |
| `-tet10` | 10 | Quadratic tetrahedron: a base triangle of 6 nodes, three edge nodes and the apex. | 5-point Keast rule. |
| `-hex8` | 8 | Linear hexahedron (brick). | 2 x 2 x 2 Gauss (8 points); 1 point with `-minimal`. |
| `-prism6` | 6 | Linear prism (wedge): a triangular base and a triangular top. | 6 points (3 triangle points x 2 z levels); 2 points with `-minimal`. |

The quadratic hexahedra `-hex20` and `-hex27`, and the quadratic prisms `-prism12`, `-prism15` and `-prism18`, have a page of their own.

### Node order

- `-hex8` uses the tensor order: nodes 1 to 4 are the face at the lower z, in the order (x0,y0), (x1,y0), (x0,y1), (x1,y1), so x varies fastest and y next, and nodes 5 to 8 repeat those four positions on the upper z face:

  ```
  node 1 0 0 0
  node 2 1 0 0
  node 3 0 1 0
  node 4 1 1 0
  node 5 0 0 1
  node 6 1 0 1
  node 7 0 1 1
  node 8 1 1 1
  element 1 -hex8 1 2 3 4 5 6 7 8
  ```

  Node 3 is at (0,1,0) and not at (1,1,0): this is not the counter-clockwise face order. The shape functions of the isoparametric family in `polynom.cc` build the node number with the xi index running fastest, then eta, then zeta, which is this order.

- `-prism6`: nodes 1 to 3 are the base triangle, in the `-tria3` order, and nodes 4 to 6 the top triangle, with node 4 above node 1, node 5 above node 2 and node 6 above node 3. The shape functions of the prism branch in `polynom.cc` give the base nodes the factor (1 - z) and the top nodes the factor z.
- `-tet4`: the four corner nodes, in any order.
- `-tet10`: nodes 1 to 6 are the base triangle in the `-tria6` order (corner, mid-edge of the first side, corner, mid-edge, mid-edge, corner), nodes 7, 8 and 9 are the mid-edge nodes of the edges from the three corners to the apex, and node 10 is the apex. The four corners are therefore the nodes 1, 3, 6 and 10.

## Syntax

The `node` and `element` records of the data part, after `end_initia`:

```
node <inod> x y z
element <ielem> -tet4|-tet10|-hex8|-prism6 <node_1> ... <node_n>
```

## Parameters

| Parameter | Meaning |
|---|---|
| `inod` | Node number, from 1 on. |
| `x y z` | Node coordinates in the three space dimensions. |
| `ielem` | Element number, from 1 on. |
| `-tet4`, `-tet10`, `-hex8`, `-prism6` | Element type. |
| `node_1 ... node_n` | Connectivity: 4, 10, 8 or 6 node numbers, in the order described above. |

## Example

A unit cube of one `-hex8` element, stretched along x by a prescribed velocity on the face x = 1:

```tochnog
echo -no
number_of_space_dimensions 3
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0 0
node 2 1 0 0
node 3 0 1 0
node 4 1 1 0
node 5 0 0 1
node 6 1 0 1
node 7 0 1 1
node 8 1 1 1
element 1 -hex8 1 2 3 4 5 6 7 8
group_type 0 -materi
group_materi_elasti_young 0 1
group_materi_elasti_poisson 0 0
group_materi_memory 0 -total_linear
bounda_dof 0 -ra 1 3 5 7 -ra -velx
bounda_dof 1 -ra 1 2 5 6 -ra -vely
bounda_dof 2 -ra 1 2 3 4 -ra -velz
bounda_dof 3 -ra 2 4 6 8 -ra -velx
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0
bounda_time 2 0 0 1 0
bounda_time 3 0 0 1 1
control_timestep 0 1 1
target_item 0 -node_dof 2 -disx
target_value 0 1.0 1.e-6
end_data
```

The four faces are selected with `-ra ... -ra` node lists (the left face 1 3 5 7, the face y = 0 with the nodes 1 2 5 6, the face z = 0 with the nodes 1 2 3 4, and the right face 2 4 6 8). The target checks that node 2 reaches the displacement `-disx` = 1; the run ends with the line `CPU time` and no error.

## Notes

- The integration rule of a group is set with `group_integration_points` (`-minimal`, `-normal`, `-maximal`) and `group_integration_method` (`-gauss`, `-lobatto`, `-reduced`); see [integration_quadrature_and_stress_recovery](integration_quadrature_and_stress_recovery.md). The `pol()` function in `polynom.cc` reads both records for every element.
- The per-element integration-point storage holds 27 points by default; the initialization keyword `number_of_integration_points` changes that maximum. A rule with more points than the maximum stops the run and asks for a larger value.
- With `group_materi_memory -total_linear`, the initialization part must declare `materi_velocity`, `materi_displacement` and `materi_stress` together, as in the example.

## Differences with the Professional version

- The `-prism6` integration differs: the GNU integrates the triangle with three interior points times two Gauss levels in z, the Professional with the triangle corners times two Gauss levels in z. The row `C75` of `ProjectDocs/DIVERGENCES-PROFESSIONAL.md` records this difference.
- `number_of_integration_points` is a GNU initialization keyword; the Professional does not know it.

## See also

- [integration_quadrature_and_stress_recovery](integration_quadrature_and_stress_recovery.md)
- [hex20](hex20.md), [prism15](prism15.md), [prism18](prism18.md)
- [control_mesh_extrude](control_mesh_extrude.md), [control_mesh_map](control_mesh_map.md)
