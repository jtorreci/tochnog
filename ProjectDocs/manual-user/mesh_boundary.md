# mesh_boundary

Marks the nodes and the elements on the boundary of the mesh in the records `node_boundary` and `element_boundary`.

**Status:** complete

## Description

`mesh_boundary -yes` makes the program determine the boundary of the mesh and record it: `node_boundary` gets an entry for every node on the boundary and `element_boundary` an entry for every element that owns a boundary side. The records can be printed or used by the other records that read `node_boundary`.

The boundary is the set of element sides that no other element shares: single nodes at the ends of a one-dimensional element, edges of a two-dimensional element, faces of a three-dimensional element. A node is marked when it belongs to such a side, and an element is marked when one of its sides is such a side. Interior nodes and interior elements get no record.

Only element types with a side table are examined. In a one-dimensional model these are `-bar2` and `-bar3`; in a two-dimensional model `-tria3`, `-tria6`, `-quad4`, `-quad6`, `-quad9` and `-quad16`; in a three-dimensional model `-tet4`, `-tet10`, `-hex8`, `-hex27`, `-prism6`, `-prism12`, `-prism15` and `-prism18`. Other element types, such as trusses, beams, springs, contact springs and interfaces, give no boundary and do not hide one.

The default is `-no`: without the record neither `node_boundary` nor `element_boundary` is filled by this switch. Two other situations also fill `node_boundary` alone: the element-target contact (`contact_target_element_group`) and a geometry with a `geometry_boundary` option need it, and the program computes it when no `node_boundary` record exists yet.

## Syntax

```
mesh_boundary -yes
```

The program then fills two indexed records of its own:

```
node_boundary    <node>    -yes
element_boundary <element> -yes
```

`mesh_boundary` takes the single keyword value `-yes` or `-no` and has no index. `node_boundary` is indexed by node number and `element_boundary` by element number; both hold one keyword value.

## Parameters

| Parameter | Value | Meaning |
|---|---|---|
| switch | `-yes` | Fill `node_boundary` and `element_boundary` for the current mesh. |
| switch | `-no` | Do nothing; the default when the record is absent. |

The boundary is recomputed at the start of a step and at the start of an iteration (`mesh_boundary_set()` in `area.cc`). A mesh change deletes the previous records (`mesh_has_changed()` in `mesh.cc`), and the next call fills them for the new mesh. When the input already contains an `element_boundary` record, `mesh_boundary -yes` keeps it and does not fill the records again; `node_boundary` is then only filled for the contact or geometry cases listed above and only when absent.

## Example

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0. 0.
node 2 1. 0.
node 3 2. 0.
node 4 3. 0.
node 5 0. 1.
node 6 1. 1.
node 7 2. 1.
node 8 3. 1.
node 9 0. 2.
node 10 1. 2.
node 11 2. 2.
node 12 3. 2.
node 13 0. 3.
node 14 1. 3.
node 15 2. 3.
node 16 3. 3.
element 1 -quad4 1 2 5 6
element 2 -quad4 2 3 6 7
element 3 -quad4 3 4 7 8
element 4 -quad4 5 6 9 10
element 5 -quad4 6 7 10 11
element 6 -quad4 7 8 11 12
element 7 -quad4 9 10 13 14
element 8 -quad4 10 11 14 15
element 9 -quad4 11 12 15 16
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
mesh_boundary -yes
control_timestep 0 1. 1.
end_data
```

The three-by-three mesh has sixteen nodes and nine elements. The database file gets twelve `node_boundary` records, for the outer ring of nodes (1 to 5, 8, 9, 12 and 13 to 16), and eight `element_boundary` records, for the elements with a free side; the four interior nodes (6, 7, 10, 11) and the interior element 5 get no record.

## Output

- `node_boundary <node> -yes` for every node on the boundary of the mesh.
- `element_boundary <element> -yes` for every element that owns a boundary side.

Both records appear in the database file of the run.

## Notes

- `mesh_boundary_set()` and `mesh_boundary_nodes()` in `area.cc` compute the records; `mesh_boundary_sides()` and `element_normal_sides()` in the same file hold the side tables per element type and model dimension.
- Two elements share a side when all nodes of the side appear among the nodes of the other element. A side that no other examined element shares marks its nodes and the element that owns it.
- `mesh_boundary_set()` is called from `step_start()` and `iteration_start()` in `top.cc`. The mesh change routine `mesh_has_changed()` in `mesh.cc` deletes `element_boundary` and the node-class records, `node_boundary` included, so the marks follow the mesh.
- `node_boundary` is read by the calculation: `geometry_boundary`, element-target contact (`contact.cc`), `distri.cc`, `remesh.cc`, `new_mesh.cc` and the gmsh print of the boundary. `element_boundary` is not read by any calculation routine.
- The nodes of an element type without a side table are not marked, but such an element also does not make a side of another element interior.
- Validation inputs in `validation-suite/test-2026/`: `mesh_boundary1` and `mesh_boundary_default1`.

## Differences with the Professional version

- Default: the GNU follows the manual and fills the records only with `mesh_boundary -yes`; the Professional fills them in every run and stops only with `mesh_boundary -no`: [MESH-BOUNDARY-DEFAULT](../DIVERGENCES-PROFESSIONAL.md#mesh-boundary-default).
- `element_boundary`: the GNU marks only the elements that own a free side; the Professional writes `element_boundary -yes` for every element, interior elements included: [ELEMENT-BOUNDARY-ALL](../DIVERGENCES-PROFESSIONAL.md#element-boundary-all). `node_boundary` agrees in both programs.

## See also

- [geometry_options_2026](geometry_options_2026.md)

## History

The switch came with F5 T2 V3 (2026-11-02). The `-bar3`, `-tet10` and `-prism6` side tables followed with C168 (2026-12-09) and the quadratic prism faces with C133 (2026-12-09).
