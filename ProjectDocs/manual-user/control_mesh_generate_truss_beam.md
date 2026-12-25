# control_mesh_generate_truss_beam

Generates truss-beam elements along existing element edges selected by a geometry.

**Status:** complete

## Description

This spelling is an alias of the canonical input record `control_mesh_generate_trussbeam`. The generated elements use the specified group and follow the same geometry selection as the truss generator. Truss-beam generation is available in two and three dimensions.

## Syntax

```
control_mesh_generate_truss_beam index element_group geometry_entity geometry_index
control_mesh_generate_truss_beam_loose index switch
control_mesh_generate_truss_beam_separate index switch
control_mesh_generate_truss_beam_macro index control_0 [control_1 ...]
```

The three companion records are optional.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer control index at which generation occurs. |
| `element_group` | Integer group assigned to the generated truss-beam elements. |
| `geometry_entity` | Geometry record name with a leading hyphen. |
| `geometry_index` | Integer index of the geometry selecting the nodes. |
| `switch` | For `_loose`, `-yes` creates separate nodes instead of using existing nodes; the default is `-no`. For `_separate`, `-yes` connects every pair of selected nodes; the default is `-no`. |
| `control_n` | Restricts generation to nodes produced by the listed `control_mesh_macro` control indexes. By default, all eligible nodes are considered. |

Node 0 is not allowed in a mesh that uses this generator.

## Example

Generate a truss-beam along the lower edge of a quadrilateral.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
beam_rotation
end_initia
node 1 0. 0.
node 2 1. 0.
node 3 0. 1.
node 4 1. 1.
element 1 -quad4 1 2 3 4
geometry_line 1 0. 0. 1. 0. 1.e-6
control_mesh_generate_truss_beam 0 5 -geometry_line 1
end_data
```

A new `-truss_beam` element connects nodes 1 and 2 and belongs to group 5.

## Notes

The underscore spelling is translated to `control_mesh_generate_trussbeam` during input. The records are defined in `db_records.cc` and `database.cc`; `generate_beam_truss()` in `generate.cc` performs the generation.

## Differences with the Professional version

None known.

## See also

- [control_mesh_generate_truss](control_mesh_generate_truss.md)
