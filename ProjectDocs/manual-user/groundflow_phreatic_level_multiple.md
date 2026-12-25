# groundflow_phreatic_level_multiple

Defines independent phreatic levels in separate parts of the model.

**Status:** complete

## Description
Defines independent phreatic levels in separate parts of the model. Each record has its own index and its own domain selector records.

## Syntax
```
groundflow_phreatic_level_multiple <index> <level-or-table>
groundflow_phreatic_level_multiple_n <index> <nx> <ny>
groundflow_phreatic_level_multiple_static <index> <switch>
groundflow_phreatic_level_multiple_element <index> <element ...>
groundflow_phreatic_level_multiple_element_group <index> <group ...>
groundflow_phreatic_level_multiple_element_geometry <index> <geometry-selection>
groundflow_phreatic_level_multiple_node <index> <node ...>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Arbitrary nonnegative index linking one level to its selector and optional `_n` or `_static` record. |
| `level-or-table` | One double for a horizontal level, `x y` pairs in two dimensions, or an `nx*ny` table of `x y z` triples with `_n <nx> <ny>` in three dimensions. |
| `nx`, `ny` | Integer grid dimensions on `groundflow_phreatic_level_multiple_n` for a three-dimensional level table; the level record must hold `nx*ny` `x y z` triples. |
| `switch` | Integer switch on `groundflow_phreatic_level_multiple_static`. The default is `-no`. The code consults `-yes` only in the mechanics-only branch described in Notes. |
| `selector values` | Integer element, group, geometry, or node identifiers. Several selector records at one index are accepted; see Notes for lookup precedence. |

## Example
```tochnog
echo -no
number_of_space_dimensions 2
groundflow_pressure
groundflow_velocity
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
node 5 0 2
node 6 1 2
node 7 0 3
node 8 1 3
element 1 -quad4 1 2 3 4
element 2 -quad4 3 4 5 6
element 3 -quad4 5 6 7 8
element_group 1 1
element_group 2 2
element_group 3 2
group_type 1 -groundflow
group_type 2 -groundflow
group_groundflow_permeability 1 0.1 0.1
group_groundflow_permeability 2 0.1 0.1
force_gravity 0 -10
groundflow_density 2
groundflow_phreatic_level_multiple 0 0.5
groundflow_phreatic_level_multiple_element_group 0 1
groundflow_phreatic_level_multiple 1 2.5
groundflow_phreatic_level_multiple_element_group 1 2
post_calcul -groundflow_pressure -total_pressure
control_timestep 0 1 1
options_processors 1
options_stabilization -static
end_data
```
The lower element group uses a level at `y = 0.5`; the upper group uses a level at `y = 2.5`. Inspect the two static-pressure regions.

## Notes
With `groundflow_pressure`, a level supplies static pressure but does not replace the total pressure calculated from `pres`. In element lookup, a level record uses the first active selector among `_element`, `_element_group`, `_element_geometry`, and `_node` in that order; a node-only selection matches no element and is skipped. In node lookup, `_node` is checked directly first and then, when none matches, membership through the node's elements is checked. Normal input checking in `check.cc` requires `groundflow_pressure`; therefore the mechanics-only `_static -yes` branch in `groundfl.cc` `groundflow_phreatic_coord()`, which runs only when no pressure unknown is present, is not reachable through a normal multiple-level input. The single-level record `groundflow_phreatic_level_static` supports mechanics-only static pressure. `groundflow_phreatic_project` applies only to the single-level record. Registration is in `db_records.cc`; `groundfl.cc` `groundflow_phreatic_level_multiple_find()` and `groundflow_phreatic_coord()` evaluate the selection and level.

## Differences with the Professional version
None known.
