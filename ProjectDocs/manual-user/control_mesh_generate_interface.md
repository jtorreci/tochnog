# control_mesh_generate_interface

Generates two-sided interface elements between selected parts of a mesh.

**Status:** complete

## Description

The record searches for faces shared by elements on two sides of an interface. It duplicates the shared nodes for the first side and creates an interface element between the duplicate and original nodes. The generated interface group must be marked by `group_interface`.

Selection and output normally use `element_group`. They can instead use `element_geometry`, and generation can be restricted to a geometry. Already coincident but separately numbered faces are also supported as a GNU extension.

## Syntax

```
control_mesh_generate_interface index interface_group side_a side_b [interface_group side_a side_b ...]
control_mesh_generate_interface_geometry index geometry_entity geometry_index
control_mesh_generate_interface_method index selection_method generation_method
```

The two companion records are optional.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer control index at which generation occurs. |
| `interface_group` | Integer group or geometry-set number assigned to the generated interface elements. |
| `side_a` | Integer group or geometry set on the side whose nodes are duplicated. |
| `side_b` | Integer group or geometry set on the opposite side. |
| `geometry_entity` | Geometry record name with a leading hyphen. All shared nodes must lie inside it. |
| `geometry_index` | Integer index of the restricting geometry. |
| `selection_method` | `-element_group` by default, or `-element_geometry` to select by `element_geometry`. |
| `generation_method` | `-element_group` by default, or `-element_geometry` to write `element_geometry` for generated elements. |

The main record contains one or more complete triples; there is no default triple.

## Example

Generate a four-node interface between two quadrilaterals that share an edge.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
end_initia
node 1 0. 0.
node 2 1. 0.
node 3 0. 1.
node 4 1. 1.
node 5 0. 2.
node 6 1. 2.
element 1 -quad4 1 2 3 4
element 2 -quad4 3 4 5 6
element_group 1 0
element_group 2 2
group_type 10 -materi
group_interface 10 -yes
control_mesh_generate_interface 0 10 0 2
end_data
```

The generated element belongs to group 10. Group 0 receives the duplicated nodes on the shared edge.

## Notes

`control_mesh_convert` cannot appear at the same control index. The records are defined in `db_records.cc`; `generate_interface()` in `generate.cc` performs the generation.

## Differences with the Professional version

- The GNU version also generates interfaces between separately numbered coincident faces; quadratic coincident faces are subdivided into linear interfaces: [GENERATE-INTERFACE-COINCIDENT](../DIVERGENCES-PROFESSIONAL.md#generate-interface-coincident).

## See also

- [control_mesh_convert](control_mesh_convert.md)
- [group_interface](group_interface.md)
