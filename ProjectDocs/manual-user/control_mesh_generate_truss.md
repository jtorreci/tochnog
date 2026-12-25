# control_mesh_generate_truss

Generates truss elements along existing element edges selected by a geometry.

**Status:** complete

## Description

Only nodes inside the specified geometry are considered. By default, a truss is generated where those nodes are joined by an isoparametric element edge. The new trusses receive the specified element group so that truss properties can be assigned to them.

## Syntax

```
control_mesh_generate_truss index element_group geometry_entity geometry_index
control_mesh_generate_truss_beam_separate index switch
```

The second record is optional and also controls truss-beam generation.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer control index at which generation occurs. |
| `element_group` | Integer group assigned to the generated trusses. |
| `geometry_entity` | Geometry record name with a leading hyphen, such as `-geometry_line`. |
| `geometry_index` | Integer index of the geometry selecting the nodes. |
| `switch` | `-yes` connects every pair of selected nodes, each pair once; the default `-no` generates only along existing element edges. |

Node 0 is not allowed in a mesh that uses this generator.

## Example

Generate one truss between the nodes of a bar element.

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
end_initia
node 1 0.
node 2 1.
element 1 -bar2 1 2
geometry_line 1 0. 1. 1.e-6
control_mesh_generate_truss 0 5 -geometry_line 1
end_data
```

A new `-truss` element connects nodes 1 and 2 and belongs to group 5.

## Notes

The generation requires velocity unknowns. The records are defined in `db_records.cc`; `generate_beam_truss()` in `generate.cc` implements the generator.

## Differences with the Professional version

None known.
