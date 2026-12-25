# quad8

The 8-node serendipity quadrilateral `-quad8`: accepted as input and converted automatically to the 9-node Lagrange `-quad9`.

**Status:** complete

## Description

`-quad8` is the conventional eight-node serendipity quadrilateral of two-dimensional meshes: four corner nodes and four mid-edge nodes. This program has no element routine for `-quad8`. At the start of every time step `mesh_convert_quad8()` in `mesh.cc` replaces each `-quad8` volume element by a `-quad9` element and adds the centre node, at the average of the four corner coordinates.

This is useful because most mesh generators write the serendipity format, while the complete quadratic quadrilateral is the nine-node Lagrange element. The converted element keeps the eight boundary nodes of the input and adds the centre node, so its quadratic polynomial space is complete and includes the bubble term; the results are those of a `-quad9` element with the same boundary nodes. The 3D counterpart `-hex20` is converted in the same way to `-hex27` (see [hex20](hex20.md)).

## Syntax

```
element <ielem> -quad8 <node_1> ... <node_8>
```

The record is the `ELEMENT` record of `db_records.cc`: an integer record of variable length whose first value is the element type keyword and whose remaining values are the node numbers. The eight nodes are given in the conventional serendipity order:

- `node_1` to `node_4`: the corner nodes, bottom-left, bottom-right, top-left and top-right (`x` varying fastest).
- `node_5` to `node_8`: the mid-edge nodes of the bottom, left, right and top edges.

The conversion in `mesh_convert_quad8()` adds a node with the next free node number at the mean of the four corners, copies the node records of `node_1` to it, and rewrites the connectivity to the `-quad9` tensor order (`xi` fastest, then `eta`). For the input nodes 1 to 8 the element becomes `-quad9 1 5 2 6 <centre> 7 3 8 4`.

A unit square with one `-quad8` element and the centre node 9 added by the conversion:

```
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
node 5 0.5 0
node 6 0 0.5
node 7 1 0.5
node 8 0.5 1
element 1 -quad8 1 2 3 4 5 6 7 8
```

## Parameters

| Parameter | Meaning |
|---|---|
| `ielem` | Element number, from 1 on. |
| `-quad8` | Element type keyword. |
| `node_1 ... node_8` | The 8 node numbers: 4 corners, then 4 mid-edge nodes, in the order above. |

## Example

A unit square with one `-quad8` element, stretched in x to a displacement of 1.e-3 on the right edge in one step:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
node 5 0.5 0
node 6 0 0.5
node 7 1 0.5
node 8 0.5 1
element 1 -quad8 1 2 3 4 5 6 7 8
group_type 0 -materi
group_materi_elasti_young 0 1.
group_materi_elasti_poisson 0 0.
group_materi_memory 0 -total_linear
bounda_dof 1 -ra 1 3 6 -ra -velx
bounda_dof 2 -ra 1 2 5 -ra -vely
bounda_time 1 0.
bounda_time 2 0.
bounda_dof 3 -ra 2 4 7 -ra -velx
bounda_time 3 0. 0. 1. 1.e-3
control_timestep 1 1. 1.
target_item 0 -node_dof 9 -disx
target_value 0 5.e-4 1.e-9
end_data
```

The output database `<input>.dbs` shows the converted element `element 1 -quad9 1 5 2 6 9 7 3 8 4` and the new `node 9` at (0.5, 0.5). The target checks the x displacement of the centre node 9: the linear field gives 5.e-4 at x = 0.5.

## Notes

- The conversion runs at every step start, in `step_start()` of `top.cc`, before the mesh extrusion and the interface conversion, so a `-quad8` mesh is already a `-quad9` mesh when the elements are assembled. It is idempotent: a converted element is `-quad9` and is skipped.
- After the conversion the element is a `-quad9` element: the tensor branch of `pol()` in `polynom.cc` integrates it with 3 x 3 Gauss points by default (2 x 2 with `group_integration_points -minimal`, 3 x 3 with `-maximal`), and its nodal stresses follow the `-quad9` recovery (per element a least-squares plane `1, x, y` in physical coordinates, averaged arithmetically over the elements that share the node); see [integration_quadrature_and_stress_recovery](integration_quadrature_and_stress_recovery.md) and [nodal_stress_recovery](nodal_stress_recovery.md).
- A `-quad8` of a group with `group_interface -yes` is not converted to `-quad9`: in a three-dimensional calculation it is the facial quadratic interface element of the `interface_quad8_hex20` family, which `interface_convert()` lifts to a `-hex18` interface element (see [hex18](hex18.md)).
- `control_print_vtk` writes a converted element as a four-node linear quad of type 9, made from its four corner nodes (`print_vtk()` in `print_vt.cc`); see [control_print_vtk](control_print_vtk.md).
- `control_mesh_extrude` extrudes a `-quad8` mesh as a quadratic mesh: the extrusion sees the converted `-quad9` elements and makes `-hex27` elements (see [control_mesh_extrude](control_mesh_extrude.md)).

## Differences with the Professional version

No known differences.

## See also

- [hex20](hex20.md) — the 3D serendipity element converted to `-hex27`.
- [hex18](hex18.md) — the quadratic 3D interface element.
- [control_mesh_convert](control_mesh_convert.md), [control_mesh_extrude](control_mesh_extrude.md)
- [control_print_vtk](control_print_vtk.md)
- [integration_quadrature_and_stress_recovery](integration_quadrature_and_stress_recovery.md), [nodal_stress_recovery](nodal_stress_recovery.md)

## History

- The automatic conversion to `-quad9` replaces a native serendipity element; the nodal results of the patch tests agree with the Professional `.dbs`.
