# print_frd_prepomax

Sets the default that extrudes a 2D mesh for prepomax in the frd files.

**Status:** complete

## Description

`print_frd_prepomax` is the global default of the record
`control_print_frd_prepomax <index> <switch>`; a control record for the index
of a `control_print_frd` print overrules it for that print. The switch is
read by `print_frd()` in `print_fr.cc`.

prepomax cannot plot 2D elements. With `-yes` in a 2D model the writer
extrudes the mesh to a thickness of 1 in the frd file: every node `n` gets a
second node at `z = 1` with the number `n + (highest node number + 1)`, which
carries the same result values. The node count in the `2C` header covers both
layers. Each 2D element is written as the solid on its corner nodes: a
`-tria3` or `-tria6` becomes a penta6 (frd type 2), a `-quad4` or `-quad9` a
hex8 (frd type 1), with the corner nodes of the original element and then
the same nodes of the upper layer.

In a 3D model, and with `-no` (the default), the mesh is written without
extrusion. The extrusion changes only the frd file; the model itself keeps
its 2D mesh.

## Syntax

```
print_frd_prepomax -yes
print_frd_prepomax -no
```

The global record takes no index. With a control record:

```
control_print_frd_prepomax <index> -yes
```

The index is the one of the `control_print_frd` record whose prints are
steered. The record is accepted at input even without a `control_print_frd`
record, but it only acts on an frd print.

## Parameters

| Parameter | Meaning |
| --- | --- |
| `-yes` | Extrude a 2D mesh to a thickness of 1 in the frd file. |
| `-no` | Write the mesh as it is (default). |

## Example

The same elastic model, which is a 2D quad4 mesh, with the extrusion on:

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
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 1
group_materi_elasti_poisson 0 0
group_materi_memory 0 -total_linear
bounda_dof 0 1 -velx
bounda_dof 1 3 -velx
bounda_dof 2 1 -vely
bounda_dof 3 2 -vely
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0
bounda_time 2 0 0 1 0
bounda_time 3 0 0 1 0
control_timestep 0 1 1
control_print_frd 0 -yes
print_frd_prepomax -yes
end_data
```

Look at `example1.frd`: the `2C` header counts 8 nodes, the four original
nodes and their copies 6 to 9 (the shift is `4 + 1 = 5`). The element line
holds the element number, the frd type 1 (hex8), the element group 0 and a
constant 1, and the node line below it reads `1 2 4 3 6 7 9 8`: the corners
of the original quad4 and then their copies.

## Notes

- The two layers hold the same values; the result blocks list both layers one
  after the other.
- Only the frd file is extruded. A 3D model is written unchanged even with
  `-yes`.

## Differences with the Professional version

- **Element count of the `3C` header** (row `C27-FRD`): the Professional
  leaves the quad9 elements (and prism18) out of the element count, so a
  mesh of quad9 elements reports 0 written elements; the GNU writes the real
  number of written elements. Index:
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- The extrusion itself matches the Professional: the same node numbering,
  the same hex8 and penta6 element node lists and the same result values on
  both layers. The rest of the file follows
  [control_print_frd](control_print_frd.md).

## See also

- [control_print_frd](control_print_frd.md)
- [print_frd_freecad](print_frd_freecad.md)

## History

The global record and the control record were added with the global print
defaults of the frd writer; the extrusion was measured equal to the
Professional for quad4 and tria3 meshes.
